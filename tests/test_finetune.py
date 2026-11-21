"""Testy dostrajania (OpenSpec `e5-finetune`, capability `variant-finetuning`)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import torch

from wyrocznia import finetune as FT
from wyrocznia.extract import extract_pairs
from wyrocznia.model import DNAGPT, GPTConfig
from wyrocznia.utils import REPO_ROOT, load_config

TINY = {"vocab_size": 5, "ctx_len": 64, "n_layer": 4, "n_head": 2, "d_model": 16, "d_ff": 32, "dropout": 0.0}
VAR = 32
P = {"models": ["pre_s0", "rand_s0"], "n_blocks": 3, "max_epochs": 2, "pairs_per_batch": 16, "micro_pairs": 8,
     "eval_pairs": 32, "lr_backbone": 1e-3, "lr_head": 1e-2, "warmup_frac": 0.05, "weight_decay": 0.01,
     "betas": [0.9, 0.95], "grad_clip": 1.0, "seed": 0, "budget_hours": 8, "fallback_epochs": [3, 2, 1],
     "measure_steps": 5, "out_dir": "x"}


def tiny_base(seed=0):
    torch.manual_seed(seed)
    return DNAGPT(GPTConfig(**TINY))


def synth(n=600, n_genes=120, seed=0):
    """Okna 64 nt, wariant na 32; etykieta zależy od litery ALT (T → częściej P)."""
    rng = np.random.default_rng(seed)
    w = rng.integers(0, 4, size=(n, 64)).astype(np.uint8)
    alt = (w[:, VAR] + rng.integers(1, 4, n)) % 4
    y = ((alt == 3) & (rng.random(n) < 0.8) | (rng.random(n) < 0.1)).astype(int)
    genes = np.array([f"G{i % n_genes}" for i in range(n)])
    folds = np.array([i % n_genes % 5 for i in range(n)])
    s = pd.DataFrame({"variation_id": np.arange(n), "gene": genes, "label": y, "fold": folds})
    return w, alt.astype(np.uint8), s


# --- konfiguracja ---------------------------------------------------------------------------


def test_default_config_params():
    p = FT.finetune_params(load_config(REPO_ROOT / "configs" / "default.yaml"))
    assert p["n_blocks"] == 3 and p["models"] == ["pre_s0", "rand_s0"]


def test_missing_key_raises():
    bad = {k: v for k, v in P.items() if k != "lr_head"}
    with pytest.raises(KeyError, match="lr_head"):
        FT.finetune_params({"finetune": bad})


# --- model -------------------------------------------------------------------------------------


def test_delta_matches_extraction():
    base = tiny_base()
    w, alt, _ = synth(n=20)
    ref_down = extract_pairs(base, w, alt, VAR, batch_pairs=8).down[:, 3, :]
    m = FT.FTModel(base, 3, VAR)
    ref = torch.from_numpy(w.astype(np.int64))
    a = ref.clone()
    a[:, VAR] = torch.from_numpy(alt.astype(np.int64))
    with torch.no_grad():
        d = m.delta(ref, a).numpy()
    np.testing.assert_allclose(d, ref_down, atol=1e-5)


def test_causality_and_structure():
    base = tiny_base()
    m = FT.FTModel(base, 3, VAR)
    assert len(m.blocks) == 3 and not hasattr(m, "ln_f")
    w, alt, _ = synth(n=4)
    ref = torch.from_numpy(w.astype(np.int64))
    a = ref.clone()
    a[:, VAR] = torch.from_numpy(alt.astype(np.int64))
    with torch.no_grad():
        assert torch.equal(m.hidden(ref)[:, :VAR], m.hidden(a)[:, :VAR])
    with pytest.raises(ValueError):
        FT.FTModel(base, 5, VAR)


def test_build_from_checkpoint(tmp_path):
    cfg = {"model": TINY}
    base = tiny_base()
    torch.save({"model": base.state_dict(), "config": cfg, "step": 0, "total_steps": 10}, tmp_path / "step_0.pt")
    m, info = FT.build_ft_model(tmp_path / "step_0.pt", cfg, "rand_s0", 3, VAR, seed=0)
    assert info["step"] == 0
    for a, b in zip(m.blocks, list(base.blocks)[:3]):
        for pa, pb in zip(a.parameters(), b.parameters()):
            assert torch.equal(pa, pb)


def test_optimizer_groups():
    m = FT.FTModel(tiny_base(), 3, VAR)
    opt = FT.make_ft_optimizer(m, P)
    head = {id(t) for t in list(m.norm.parameters()) + list(m.out.parameters())}
    for g in opt.param_groups:
        is_head = {id(t) in head for t in g["params"]}
        assert len(is_head) == 1
        assert g["lr"] == (P["lr_head"] if is_head.pop() else P["lr_backbone"])
    assert sum(len(g["params"]) for g in opt.param_groups) == len(list(m.parameters()))


def test_lr_factor_warmup_and_decay():
    assert FT.lr_factor(0, 100, 0.05) == pytest.approx(0.2)
    assert FT.lr_factor(4, 100, 0.05) == pytest.approx(1.0)
    assert FT.lr_factor(100, 100, 0.05) == 0.0


# --- protokół ------------------------------------------------------------------------------------


def test_fold_split_disjoint():
    _, _, s = synth()
    for k in range(5):
        tr, va, te = FT.fold_split(s["fold"], k)
        sets = [set(tr), set(va), set(te)]
        assert all(not (a & b) for i, a in enumerate(sets) for b in sets[i + 1:])
        g = [set(s["gene"].to_numpy()[i]) for i in (tr, va, te)]
        assert not (g[0] & g[1]) and not (g[0] & g[2]) and not (g[1] & g[2])
        assert (s["fold"].to_numpy()[va] == (k + 1) % 5).all()


def test_select_epoch_tie_earlier():
    assert FT.select_epoch([0.60, 0.62, 0.62]) == 2


def test_choose_epochs_fallback():
    fc = {3: 9.5, 2: 6.4, 1: 3.2}
    assert FT.choose_epochs(lambda e: fc[e], 8, [3, 2, 1]) == 2
    assert FT.choose_epochs(lambda e: fc[e], 2, [3, 2, 1]) is None


@pytest.fixture(scope="module")
def cv_runs():
    w, alt, s = synth()
    make = lambda: (torch.manual_seed(0), FT.FTModel(tiny_base(), 3, VAR))[1]
    r1 = FT.run_model_cv(make, w, alt, s, P, 2, "cpu", log=lambda x: None)
    r2 = FT.run_model_cv(make, w, alt, s, P, 2, "cpu", log=lambda x: None)
    return s, r1, r2


def test_cv_learns_signal(cv_runs):
    from wyrocznia.metrics import auc
    s, (oof, info), _ = cv_runs
    assert len(oof) == len(s) and not oof["score"].isna().any()
    assert auc(oof["label"], oof["score"]) > 0.7
    assert all(1 <= f["best_epoch"] <= 2 for f in info["folds"])


def test_cv_reproducible_on_cpu(cv_runs):
    _, (o1, _), (o2, _) = cv_runs
    np.testing.assert_array_equal(o1["score"].to_numpy(), o2["score"].to_numpy())


# --- analiza i zapis -------------------------------------------------------------------------------


def test_analyze_and_save(tmp_path, cv_runs):
    s, (oof, info), _ = cv_runs
    rng = np.random.default_rng(1)
    scores = {"ft_pre": oof["score"].to_numpy(), "ft_rand": rng.normal(size=len(s)),
              "trinuc": rng.normal(size=len(s))}
    tri = rng.integers(0, 12, len(s))
    an = FT.analyze(s["label"], s["gene"], s["fold"], scores, tri, n_boot=50, seed=0)
    assert an["F2"]["ci_low"] > 0 and "label" in an["F2"]
    assert "F1" not in an and set(an["F3"]) == {"trinuc"}
    assert set(an["within_gene"]) == {"ft_pre", "ft_rand"}
    runs = {t: {**info, "source": f"{t}_s0", "n_blocks": 3} for t in ("pre", "rand")}
    t4 = FT.t4_rows(runs, an)
    FT.save_results(tmp_path / "ft", tmp_path / "tables", {"pre": oof, "rand": oof}, {"analysis": an}, t4)
    assert (tmp_path / "ft" / "oof_ft_pre.parquet").exists() and (tmp_path / "ft" / "finetune.json").exists()
    assert len(pd.read_csv(tmp_path / "tables" / "T4_finetune.csv")) == 2
