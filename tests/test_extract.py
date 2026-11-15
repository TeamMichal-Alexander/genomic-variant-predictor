"""Testy ekstrakcji reprezentacji i zero-shot LLR (TECHNICAL §10, §11.3, §17; OpenSpec `e4-extract`).

Wszystko na CPU z mini-modelem (okno 64, wariant na indeksie 32).
"""

from __future__ import annotations

import copy
import json

import numpy as np
import pytest
import torch
import torch.nn.functional as F

from wyrocznia import extract as E
from wyrocznia import probe as P
from wyrocznia.train_lm import build_model, train


@pytest.fixture
def tiny_cfg(cfg) -> dict:
    c = copy.deepcopy(cfg)
    c["model"].update(ctx_len=64, n_layer=2, n_head=4, d_model=64, d_ff=256)
    c["data"].update(window=64, var_index=32)
    c["train"].update(batch_size=8, micro_batch=4, steps=3, warmup=1, eval_every=1, ckpt_every=3, val_windows=8)
    return c


@pytest.fixture
def model(tiny_cfg):
    torch.manual_seed(0)
    m = build_model(tiny_cfg, seed=0)
    # trochę „wytrenowane” wagi zamiast inicjalizacji: większe, mniej symetryczne aktywacje
    with torch.no_grad():
        for p in m.parameters():
            p.add_(0.05 * torch.randn_like(p))
    return m.eval()


def pairs(n: int, seed: int = 0, window: int = 64, var: int = 32):
    rng = np.random.default_rng(seed)
    w = rng.integers(0, 4, size=(n, window), dtype=np.uint8)
    alt = ((w[:, var] + rng.integers(1, 4, size=n)) % 4).astype(np.uint8)
    return w, alt


def manual(model, w, alt, var):
    """Δ, LLR wprost z definicji: osobne przebiegi REF i ALT, pełne stany."""
    ref = torch.tensor(w, dtype=torch.long)
    alt_w = ref.clone()
    alt_w[:, var] = torch.tensor(alt.astype(np.int64))
    with torch.no_grad():
        lr, _, hr = model(ref, return_hidden=True)
        la, _, ha = model(alt_w, return_hidden=True)
    delta = torch.stack([a - r for a, r in zip(ha, hr)], dim=1)  # (N, L, T, d)
    lpr, lpa = F.log_softmax(lr, -1), F.log_softmax(la, -1)
    idx = torch.arange(len(w))
    llr_site = lpr[idx, var - 1, alt_w[:, var]] - lpr[idx, var - 1, ref[:, var]]
    seq_r = lpr[:, :-1].gather(-1, ref[:, 1:, None]).squeeze(-1).sum(1)
    seq_a = lpa[:, :-1].gather(-1, alt_w[:, 1:, None]).squeeze(-1).sum(1)
    return delta.numpy(), llr_site.numpy(), (seq_a - seq_r).numpy()


# --- 2.1 kształt, definicja, kolejność ------------------------------------------------


def test_shapes_and_definition(model):
    w, alt = pairs(10)
    r = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)
    assert r.down.shape == (10, 3, 64) and r.site.shape == (10, 3, 64)  # 2 bloki + osadzenie = 3 warstwy
    delta, _, _ = manual(model, w, alt, 32)
    np.testing.assert_allclose(r.down, delta[:, :, 32:, :].mean(axis=2), atol=1e-5)
    np.testing.assert_allclose(r.site, delta[:, :, 32, :], atol=1e-5)


def test_order_preserved(model):
    w, alt = pairs(9, seed=1)
    full = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)
    one = E.extract_pairs(model, w[5:6], alt[5:6], var_index=32, batch_pairs=4)
    np.testing.assert_allclose(full.down[5], one.down[0], atol=1e-5)


def test_alt_equal_ref_raises(model):
    w, alt = pairs(4)
    alt[2] = w[2, 32]
    with pytest.raises(ValueError):
        E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)


# --- 2.2 przyczynowość -------------------------------------------------------------------


def test_causal_max_is_zero(model):
    w, alt = pairs(12)
    r = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)
    assert r.causal_max <= E.CAUSAL_TOL


def test_non_causal_model_fails(model, monkeypatch):
    orig = F.scaled_dot_product_attention

    def leaky(q, k, v, is_causal=False, dropout_p=0.0):
        return orig(q, k, v, is_causal=False, dropout_p=dropout_p)  # model „widzi przyszłość”

    monkeypatch.setattr(torch.nn.functional, "scaled_dot_product_attention", leaky)
    w, alt = pairs(4)
    with pytest.raises(RuntimeError, match="przyczynow"):
        E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)


# --- 2.3 LLR -----------------------------------------------------------------------------------


def test_llr_matches_manual(model):
    w, alt = pairs(8, seed=2)
    r = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=3)
    _, site, seq = manual(model, w, alt, 32)
    np.testing.assert_allclose(r.llr[:, 0], site, atol=1e-4)
    np.testing.assert_allclose(r.llr[:, 1], seq, atol=1e-4)


# --- 2.4 niezależność od partii ------------------------------------------------------------


def test_batch_size_invariance(model):
    w, alt = pairs(40, seed=3)
    a = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=3)
    b = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=32)
    for x, y in [(a.down, b.down), (a.site, b.site), (a.llr, b.llr)]:
        np.testing.assert_allclose(x, y, atol=1e-5)


# --- 2.5 checkpoint ---------------------------------------------------------------------------


def test_load_random_checkpoint(tiny_cfg, tmp_path):
    genome = {"1": np.random.default_rng(0).integers(0, 4, 5000).astype(np.uint8)}
    tiny_cfg["data"]["chroms"] = ["1"]
    path = train(tiny_cfg, genome, tmp_path / "rand_s0", seed=0, steps=0, device="cpu")
    m, info = E.load_model(path, tiny_cfg, tag="rand_s0")
    ref = build_model(tiny_cfg, seed=0).state_dict()
    for k, v in m.state_dict().items():
        assert torch.equal(v.cpu(), ref[k]), k
    assert info["step"] == 0 and len(info["sha256"]) == 64


def test_checkpoint_checks(tiny_cfg, tmp_path):
    genome = {"1": np.random.default_rng(0).integers(0, 4, 5000).astype(np.uint8)}
    tiny_cfg["data"]["chroms"] = ["1"]
    path = train(tiny_cfg, genome, tmp_path / "pre_s0", seed=0, steps=3, device="cpu")
    E.load_model(path, tiny_cfg, tag="pre_s0")  # kompletny trening: OK
    with pytest.raises(ValueError, match="niepełny"):
        E.load_model(tmp_path / "pre_s0" / "step_3.pt", {**tiny_cfg}, tag="pre_s0", total_steps_override=10)
    other = copy.deepcopy(tiny_cfg)
    other["model"]["d_model"] = 32
    with pytest.raises(ValueError, match="config"):
        E.load_model(path, other, tag="pre_s0")


# --- 2.6 zapis ---------------------------------------------------------------------------------


def test_save_and_probe_can_read(model, tmp_path):
    w, alt = pairs(6)
    r = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)
    ids = np.arange(500, 506)
    E.save_extraction(tmp_path, "S_main", r, ids)
    down = np.load(tmp_path / "S_main_down.npy")
    assert down.dtype == np.float16 and down.shape == (6, 3, 64)
    assert np.load(tmp_path / "S_main_llr.npy").shape == (6, 2)
    np.testing.assert_array_equal(np.load(tmp_path / "S_main_ids.npy"), ids)
    X = P.load_features(tmp_path, "S_main", ids, pool="site", layer=2)
    np.testing.assert_allclose(X, r.site[:, 2, :], atol=1e-2)  # float16


def test_save_rejects_float16_overflow(model, tmp_path):
    w, alt = pairs(3)
    r = E.extract_pairs(model, w, alt, var_index=32, batch_pairs=4)
    r.down[0, 0, 0] = 1e6
    with pytest.raises(ValueError, match="float16"):
        E.save_extraction(tmp_path, "S_main", r, np.arange(3))


def test_meta_written(tmp_path, tiny_cfg):
    E.write_extraction_meta(tmp_path, tiny_cfg, {"step": 0}, {"S_main": {"causal_max": 0.0}})
    meta = json.loads((tmp_path / "meta.json").read_text())
    assert meta["checkpoint"]["step"] == 0 and meta["sets"]["S_main"]["causal_max"] == 0.0
