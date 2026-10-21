"""Testy pętli pretrainingu (TECHNICAL §9.2–9.5, §17; spec `lm-pretraining`).

Wszystko na CPU, mini-modelu i sztucznym losowym genomie — kilka sekund, bez `data/`.
"""

from __future__ import annotations

import copy
import csv
import math
from pathlib import Path

import numpy as np
import pytest
import torch

from wyrocznia.data_lm import val_set_from_config
from wyrocznia.model import count_params
from wyrocznia.train_lm import (
    build_model,
    evaluate,
    lr_at,
    make_optimizer,
    summarize_log,
    train,
)

LOG_COLUMNS = ["step", "train_loss", "val_loss", "lr", "tokens_seen", "sec_per_step"]


@pytest.fixture
def tiny_cfg(cfg) -> dict:
    """Prawdziwy config z mini-modelem i krótkim treningiem."""
    c = copy.deepcopy(cfg)
    c["model"].update(ctx_len=64, n_layer=2, n_head=4, d_model=64, d_ff=256)
    c["data"]["window"] = 64
    c["train"].update(
        batch_size=8, micro_batch=4, steps=20, warmup=5,
        eval_every=5, ckpt_every=10, val_windows=16,
    )
    return c


@pytest.fixture
def genome() -> dict[str, np.ndarray]:
    """Losowe litery ACGT; chromosomy z `data.chroms`."""
    rng = np.random.default_rng(0)
    return {c: rng.integers(0, 4, size=n).astype(np.uint8) for c, n in (("1", 5000), ("X", 3000))}


def load_weights(path: Path) -> dict[str, torch.Tensor]:
    return torch.load(path, map_location="cpu", weights_only=False)["model"]


def read_log(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def assert_same_weights(a: dict[str, torch.Tensor], b: dict[str, torch.Tensor], atol: float | None = None):
    assert a.keys() == b.keys()
    for k in a:
        if atol is None:
            assert torch.equal(a[k], b[k]), k
        else:
            assert torch.allclose(a[k], b[k], atol=atol, rtol=0), k


# --- akumulacja gradientu -----------------------------------------------------


def test_accumulation_equivalent_to_full_batch(tiny_cfg, genome, tmp_path):
    """Krok 4 mikropartie × 2 okna ≡ krok 1 × 8 okien (te same okna, ta sama średnia straty)."""
    results = {}
    for micro in (2, 8):
        c = copy.deepcopy(tiny_cfg)
        c["train"]["micro_batch"] = micro
        ckpt = train(c, genome, tmp_path / f"m{micro}", seed=0, steps=1, device="cpu")
        results[micro] = load_weights(ckpt)
    assert_same_weights(results[2], results[8], atol=1e-6)


def test_batch_not_divisible_raises(tiny_cfg, genome, tmp_path):
    tiny_cfg["train"]["micro_batch"] = 3
    with pytest.raises(ValueError, match="micro_batch"):
        train(tiny_cfg, genome, tmp_path, seed=0, steps=1, device="cpu")
    assert not list(tmp_path.glob("*.pt"))


# --- optymalizator ---------------------------------------------------------------


def test_decay_groups(cfg):
    model = build_model(cfg, seed=0)
    opt = make_optimizer(model, cfg)
    decay, no_decay = opt.param_groups
    assert decay["weight_decay"] == cfg["train"]["weight_decay"]
    assert no_decay["weight_decay"] == 0.0

    ids_decay = {id(p) for p in decay["params"]}
    ids_no = {id(p) for p in no_decay["params"]}
    assert not ids_decay & ids_no
    assert sum(p.numel() for g in opt.param_groups for p in g["params"]) == count_params(model)

    # osadzenia (także związana z `tok` głowa), LayerNorm i biasy — bez decay
    for name, p in model.named_parameters():
        if name.startswith(("tok.", "pos.")) or ".ln" in name or name.startswith("ln_f") or name.endswith("bias"):
            assert id(p) in ids_no, name
    assert id(model.head.weight) in ids_no
    assert id(model.blocks[0].mlp[0].weight) in ids_decay
    assert opt.defaults["betas"] == tuple(cfg["train"]["betas"])


# --- harmonogram lr ---------------------------------------------------------------


def test_lr_schedule_points(cfg):
    t = cfg["train"]
    total = 16_000
    assert lr_at(0, cfg, total) == pytest.approx(t["lr"] / t["warmup"])
    assert lr_at(t["warmup"] - 1, cfg, total) == pytest.approx(t["lr"])
    assert lr_at(total - 1, cfg, total) == pytest.approx(t["min_lr"], rel=1e-3)
    lrs = [lr_at(s, cfg, total) for s in range(t["warmup"] - 1, total)]
    assert all(a >= b for a, b in zip(lrs, lrs[1:]))


def test_lr_schedule_short_run(cfg):
    for s in range(10):
        lr = lr_at(s, cfg, total_steps=10)
        assert 0 < lr <= cfg["train"]["lr"]


# --- model losowy i seed -------------------------------------------------------------


def test_random_model_equals_initialisation(tiny_cfg, genome, tmp_path):
    ckpt = train(tiny_cfg, genome, tmp_path, seed=3, steps=0, device="cpu")
    assert ckpt.name == "step_0.pt"
    assert_same_weights(load_weights(ckpt), build_model(tiny_cfg, seed=3).state_dict())


def test_different_seeds_different_init(tiny_cfg):
    a, b = build_model(tiny_cfg, 0).state_dict(), build_model(tiny_cfg, 1).state_dict()
    assert not torch.equal(a["tok.weight"], b["tok.weight"])


# --- checkpointy i wznowienie ------------------------------------------------------


def test_checkpoint_contents_and_schedule(tiny_cfg, genome, tmp_path):
    tiny_cfg["train"]["ckpt_every"] = 8
    train(tiny_cfg, genome, tmp_path, seed=0, steps=20, device="cpu")
    assert sorted(p.name for p in tmp_path.glob("*.pt")) == ["step_16.pt", "step_20.pt", "step_8.pt"]
    assert not list(tmp_path.glob("*.tmp"))
    ck = torch.load(tmp_path / "step_20.pt", map_location="cpu", weights_only=False)
    for key in ("model", "optimizer", "scheduler", "step", "config", "git_commit",
                "rng", "sampler", "seed", "total_steps"):
        assert key in ck, key
    assert set(ck["rng"]) == {"python", "numpy", "torch"}
    assert ck["step"] == 20 and ck["seed"] == 0 and ck["total_steps"] == 20
    assert ck["config"] == tiny_cfg


def test_resume_is_exact(tiny_cfg, genome, tmp_path):
    """§17: 20 kroków ciągiem == 10 + wznowienie + 10 (CPU, bit w bit).

    Przebieg B najpierw idzie do końca, potem wznawiamy go z `step_10.pt` w tym samym
    katalogu — jak po awarii, po której log ma już wiersze 11–20. Log musi zostać przycięty.
    """
    full = train(tiny_cfg, genome, tmp_path / "a", seed=0, steps=20, device="cpu")
    train(tiny_cfg, genome, tmp_path / "b", seed=0, steps=20, device="cpu")
    resumed = train(tiny_cfg, genome, tmp_path / "b", seed=0, steps=20, device="cpu",
                    resume=tmp_path / "b" / "step_10.pt")
    assert_same_weights(load_weights(full), load_weights(resumed))

    def strip(rows):
        return [{k: v for k, v in r.items() if k != "sec_per_step"} for r in rows]

    log_a, log_b = read_log(tmp_path / "a" / "log.csv"), read_log(tmp_path / "b" / "log.csv")
    assert [int(r["step"]) for r in log_b] == list(range(1, 21))
    assert strip(log_a) == strip(log_b)


@pytest.mark.parametrize(
    "change",
    [
        lambda c, kw: c["train"].update(lr=1e-3),
        lambda c, kw: kw.update(seed=1),
        lambda c, kw: kw.update(steps=30),
    ],
    ids=["config", "seed", "steps"],
)
def test_resume_rejects_mismatch(tiny_cfg, genome, tmp_path, change):
    train(tiny_cfg, genome, tmp_path, seed=0, steps=20, device="cpu")
    c, kw = copy.deepcopy(tiny_cfg), {"seed": 0, "steps": 20}
    change(c, kw)
    before = read_log(tmp_path / "log.csv")
    with pytest.raises(ValueError):
        train(c, genome, tmp_path, device="cpu", resume=tmp_path / "step_10.pt", **kw)
    assert read_log(tmp_path / "log.csv") == before


def test_resume_ignores_paths(tiny_cfg, genome, tmp_path):
    train(tiny_cfg, genome, tmp_path, seed=0, steps=20, device="cpu")
    c = copy.deepcopy(tiny_cfg)
    c["paths"]["checkpoints"] = "/elsewhere"
    train(c, genome, tmp_path, seed=0, steps=20, device="cpu", resume=tmp_path / "step_10.pt")


# --- log -------------------------------------------------------------------------------


def test_log_format(tiny_cfg, genome, tmp_path):
    tiny_cfg["train"]["eval_every"] = 6
    train(tiny_cfg, genome, tmp_path, seed=0, steps=20, device="cpu")
    with open(tmp_path / "log.csv", newline="") as f:
        assert next(csv.reader(f)) == LOG_COLUMNS
    rows = read_log(tmp_path / "log.csv")
    assert [int(r["step"]) for r in rows] == list(range(1, 21))
    with_val = [int(r["step"]) for r in rows if r["val_loss"] != ""]
    assert with_val == [1, 6, 12, 18, 20]
    t = tiny_cfg["train"]
    assert int(rows[-1]["tokens_seen"]) == 20 * t["batch_size"] * tiny_cfg["data"]["window"]
    first = float(rows[0]["val_loss"])
    assert abs(first - math.log(5)) < 0.15  # §9.5: start ≈ losowe zgadywanie z 5 liter


# --- walidacja -------------------------------------------------------------------------


def test_evaluate_independent_of_micro_batch(tiny_cfg, genome):
    model = build_model(tiny_cfg, seed=0).train()
    x, y = val_set_from_config(tiny_cfg, genome)
    a = evaluate(model, x, y, micro_batch=4, device="cpu")
    b = evaluate(model, x, y, micro_batch=16, device="cpu")
    c = evaluate(model, x, y, micro_batch=5, device="cpu")  # ostatnia mikropartia niepełna
    assert a == pytest.approx(b, abs=1e-5) and a == pytest.approx(c, abs=1e-5)
    assert model.training  # evaluate przywraca tryb treningu


# --- podsumowanie (§9.5) ----------------------------------------------------------------


def test_summarize_log(tiny_cfg, genome, tmp_path):
    train(tiny_cfg, genome, tmp_path, seed=0, steps=20, device="cpu")
    rows = read_log(tmp_path / "log.csv")
    s = summarize_log(tmp_path / "log.csv", full_steps=16_000)
    assert s["steps"] == 20
    assert s["first_val"] == float(rows[0]["val_loss"])
    assert s["final_val"] == float(rows[-1]["val_loss"])
    assert s["final_train"] == float(rows[-1]["train_loss"])
    assert s["median_sec"] == pytest.approx(np.median([float(r["sec_per_step"]) for r in rows]))
    assert s["est_hours"] == pytest.approx(s["median_sec"] * 16_000 / 3600)


def test_start_loss_warning(tiny_cfg, genome, tmp_path, monkeypatch):
    """Strata na starcie daleko od ln 5 → ostrzeżenie w logu, ale trening idzie dalej (D9)."""
    import wyrocznia.train_lm as tl

    monkeypatch.setattr(tl, "START_TOL", -1.0)  # każda strata „podejrzana”
    messages: list[str] = []
    train(tiny_cfg, genome, tmp_path, seed=0, steps=3, device="cpu", log=messages.append)
    assert any(m.startswith("UWAGA") for m in messages)
    assert (tmp_path / "step_3.pt").exists()
