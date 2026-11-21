"""Testy etapu 0 (OpenSpec `e6-stage0-probes`, capability `bidirectional-variant-features`)."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest
import torch

from wyrocznia import stage0 as S
from wyrocznia.baselines import trinuc_features
from wyrocznia.combined import trinuc_class
from wyrocznia.extract import extract_pairs, save_extraction
from wyrocznia.genome import reverse_complement
from wyrocznia.model import DNAGPT, GPTConfig
from wyrocznia.probe import ProbeResult
from wyrocznia.utils import REPO_ROOT, load_config

TINY = {"vocab_size": 5, "ctx_len": 64, "n_layer": 3, "n_head": 2, "d_model": 16, "d_ff": 32, "dropout": 0.0}
VAR = 32
P = {"layer_rule": "x", "seeds": [0], "near_offsets": [1, 2, 3],
     "attempts": {"Z1": ["site", "down"], "Z4": ["site", "near", "down", "rc_site", "rc_down"]},
     "min_gain": 0.01, "alpha": 0.05, "out_dir": "x"}


def tiny_model():
    torch.manual_seed(0)
    return DNAGPT(GPTConfig(**TINY)).eval()


def windows(n=12, seed=0):
    rng = np.random.default_rng(seed)
    w = rng.integers(0, 4, size=(n, 64)).astype(np.uint8)
    alt = ((w[:, VAR] + rng.integers(1, 4, n)) % 4).astype(np.uint8)
    return w, alt


# --- konfiguracja -----------------------------------------------------------------------------------


def test_default_config():
    p = S.stage0_params(load_config(REPO_ROOT / "configs" / "default.yaml"))
    assert list(p["attempts"]) == ["Z1", "Z2", "Z3", "Z4"]


def test_missing_key_and_bad_block():
    with pytest.raises(KeyError, match="alpha"):
        S.stage0_params({"stage0": {k: v for k, v in P.items() if k != "alpha"}})
    with pytest.raises(ValueError, match="nieznane"):
        S.stage0_params({"stage0": {**P, "attempts": {"Z9": ["site", "foo"]}}})


def test_attempt_outside_registry():
    with pytest.raises(KeyError, match="Z7"):
        S.attempt_blocks(P, "Z7")


def test_model_layers(tmp_path):
    f = tmp_path / "rule.json"
    f.write_text(json.dumps({"pre": {"layer": 2, "pool": "down"}, "rand_own_best": {"layer": 1, "pool": "down"}}))
    assert S.model_layers(f, [0, 1]) == {"pre_s0": 2, "pre_s1": 2, "rand_s0": 1, "rand_s1": 1}


# --- przebiegi --------------------------------------------------------------------------------------


def test_rc_windows_involution():
    w, alt = windows()
    rw, ra, rv = S.rc_windows(w, alt, VAR)
    assert rv == 64 - 1 - VAR == 31
    np.testing.assert_array_equal(rw[0], reverse_complement(w[0]))
    np.testing.assert_array_equal(rw[:, rv], S.COMPLEMENT[w[:, VAR]])
    back, _, bv = S.rc_windows(rw, ra, rv)
    np.testing.assert_array_equal(back, w)
    assert bv == VAR


def test_extended_matches_extraction_and_llr():
    m = tiny_model()
    w, alt = windows()
    ext = S.extract_extended(m, w, alt, VAR, layer=2, offsets=[1, 2, 3], batch_pairs=5)
    old = extract_pairs(m, w, alt, VAR, batch_pairs=5)
    np.testing.assert_allclose(ext["site_fwd"], old.site[:, 2], atol=1e-5)
    assert ext["near"].shape == (12, 3, 16) and ext["rc_site"].shape == (12, 16)
    # RC: ta sama ekstrakcja na oknach RC daje site i down w pozycji 31
    rw, ra, rv = S.rc_windows(w, alt, VAR)
    old_rc = extract_pairs(m, rw, ra, rv, batch_pairs=5)
    np.testing.assert_allclose(ext["rc_site"], old_rc.site[:, 2], atol=1e-5)
    np.testing.assert_allclose(ext["rc_down"], old_rc.down[:, 2], atol=1e-5)
    np.testing.assert_allclose(ext["rc_llr"], old_rc.llr[:, 0], atol=1e-5)
    # near: ręcznie z pełnego przebiegu
    with torch.no_grad():
        r = torch.from_numpy(w.astype(np.int64))
        a = r.clone()
        a[:, VAR] = torch.from_numpy(alt.astype(np.int64))
        h = m(torch.cat([r, a]), return_hidden=True)[2][2]
        d = (h[12:] - h[:12])[:, VAR + 1:VAR + 4].numpy()
    np.testing.assert_allclose(ext["near"], d, atol=1e-5)
    assert ext["causal_max"] <= 1e-4


def test_rc_causality():
    m = tiny_model()
    w, alt = windows(n=4)
    rw, ra, rv = S.rc_windows(w, alt, VAR)
    r = torch.from_numpy(rw.astype(np.int64))
    a = r.clone()
    a[:, rv] = torch.from_numpy(ra.astype(np.int64))
    with torch.no_grad():
        hr, ha = m(r, return_hidden=True)[2], m(a, return_hidden=True)[2]
    for x, z in zip(hr, ha):
        assert torch.equal(x[:, :rv], z[:, :rv])


def test_site_check():
    a = np.random.default_rng(0).normal(size=(5, 8)).astype(np.float32)
    assert S.site_check(a, a.astype(np.float16)) < 1e-2
    with pytest.raises(ValueError):
        S.site_check(a, a + 1)


# --- macierze prób i sondy ----------------------------------------------------------------------------


@pytest.fixture()
def feat_setup(tmp_path):
    m = tiny_model()
    w, alt = windows(n=30)
    ids = np.arange(100, 130)
    root = tmp_path / "features"
    for tag in ("pre_s0", "rand_s0"):
        save_extraction(root / tag, "S_main", extract_pairs(m, w, alt, VAR, batch_pairs=8), ids)
        ext = S.extract_extended(m, w, alt, VAR, layer=1, offsets=[1, 2, 3], batch_pairs=8)
        S.save_extended(root / tag, ext, ids, {"layer": 1})
        assert S.ext_done(root / tag)
    return root, ids


def test_build_attempt_dims_and_order(feat_setup):
    root, ids = feat_setup
    X = S.build_attempt(root / "pre_s0", P["attempts"]["Z4"], 1, ids)
    assert X.shape == (30, 7 * 16) and X.dtype == np.float32
    with pytest.raises(ValueError, match="kolejność"):
        S.load_new(root / "pre_s0", "near", ids[::-1])


def test_run_attempts_skips_done(feat_setup, tmp_path):
    root, ids = feat_setup
    rng = np.random.default_rng(0)
    s = pd.DataFrame({"variation_id": ids, "gene": [f"G{i}" for i in range(30)],
                      "label": rng.integers(0, 2, 30), "fold": np.arange(30) % 5})
    calls = []

    def fake_probe(X, y, genes, folds, ids, cfg):
        calls.append(X.shape[1])
        oof = pd.DataFrame({"variation_id": ids, "gene": genes, "label": y, "fold": folds,
                            "score": X[:, 0].astype(float), "pred": 0})
        return ProbeResult(oof=oof, summary={"auc": 0.5, "ci_low": 0.4, "ci_high": 0.6})

    cfg = {"probe": {"C_grid": [1.0], "inner_folds": 3, "max_iter": 10},
           "stats": {"n_boot": 10, "n_perm": 10, "boot_seed": 0}}
    layers = {"pre_s0": 1, "rand_s0": 1}
    sc = S.run_attempts(P, layers, root, s, tmp_path / "out", cfg, probe_fn=fake_probe, log=lambda x: None)
    assert sorted(calls) == [32, 32, 112, 112] and set(sc) == {"Z1|pre_s0", "Z1|rand_s0", "Z4|pre_s0", "Z4|rand_s0"}
    S.run_attempts(P, layers, root, s, tmp_path / "out", cfg, probe_fn=fake_probe, log=lambda x: None)
    assert len(calls) == 4


# --- analiza i diagnostyka ----------------------------------------------------------------------------


def test_decode_and_groupings():
    rng = np.random.default_rng(0)
    w = rng.integers(0, 4, size=(200, 5)).astype(np.uint8)
    alt = ((w[:, 2] + rng.integers(1, 4, 200)) % 4).astype(np.uint8)
    cls = trinuc_class(trinuc_features(w, alt, var_index=2))
    t = S.decode_trinuc(cls)
    np.testing.assert_array_equal(t["before"], w[:, 1])
    np.testing.assert_array_equal(t["ref"], w[:, 2])
    np.testing.assert_array_equal(t["alt"], alt)
    np.testing.assert_array_equal(t["after"], w[:, 3])
    g = S.trinuc_groupings(cls)
    cpg = ((w[:, 2] == 1) & (w[:, 3] == 2)) | ((w[:, 2] == 2) & (w[:, 1] == 1))
    np.testing.assert_array_equal(g["cpg"], cpg.astype(int))
    ts = {(0, 2), (2, 0), (1, 3), (3, 1)}
    np.testing.assert_array_equal(g["transition"], [int((r, a) in ts) for r, a in zip(w[:, 2], alt)])
    assert len(np.unique(g["substitution_12"])) == 12


def test_class_rate_no_leak():
    classes = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    folds = np.array([0, 1, 0, 1, 0, 1, 0, 1])
    y = np.array([1, 0, 1, 0, 0, 0, 0, 0])
    s = S.class_rate_oof(classes, y, folds)
    # klasa 0, fold 0: tylko fold 1 → 0 P z 2 → 1/4; fold 1: z foldu 0 → 2 P z 2 → 3/4
    assert s[0] == pytest.approx(0.25) and s[1] == pytest.approx(0.75)
    y2 = y.copy()
    y2[0] = 0  # zmiana etykiety w foldzie 0 nie zmienia ocen foldu 0
    np.testing.assert_array_equal(S.class_rate_oof(classes, y2, folds)[folds == 0], s[folds == 0])


def test_go_rule():
    g1 = {"delta": 0.012, "p_holm": 0.01}
    assert S.go_rule(g1, {"ci_low": 0.001}, 0.01, 0.05)["go"]
    assert not S.go_rule({**g1, "delta": 0.009}, {"ci_low": 0.001}, 0.01, 0.05)["go"]
    assert not S.go_rule({**g1, "p_holm": 0.06}, {"ci_low": 0.001}, 0.01, 0.05)["go"]
    assert not S.go_rule(g1, {"ci_low": -0.001}, 0.01, 0.05)["go"]


def test_analyze_and_save(tmp_path):
    rng = np.random.default_rng(0)
    n = 1500
    y = (rng.random(n) < 0.2).astype(int)
    genes = np.array([f"G{i % 300}" for i in range(n)])
    folds = np.array([i % 300 % 5 for i in range(n)])
    tri = rng.integers(0, 192, n)
    sig = y + rng.normal(size=n)
    scores = {}
    for z, strength in (("Z1", 0.3), ("Z4", 1.0)):
        scores[f"{z}|pre_s0"] = strength * sig + rng.normal(size=n)
        scores[f"{z}|rand_s0"] = rng.normal(size=n)
    down = {"pre_s0": 0.3 * sig + rng.normal(size=n)}
    an = S.analyze(y, genes, folds, scores, ["Z1", "Z4"], [0], down, rng.normal(size=n), tri,
                   n_boot=100, seed=0, min_gain=0.01, alpha=0.05)
    assert an["decision"]["best"] == "Z4" and an["decision"]["go"]
    assert all("p_holm" in an["attempts"][z]["G1"] for z in ("Z1", "Z4"))
    assert an["attempts"]["Z4"]["within_trinuc"]["pre"]["auc"] > 0.55
    d = S.diag_trinuc(y, genes, folds, tri, n_boot=50, seed=0)
    assert set(d) == {"cpg", "transition", "substitution_12", "trinuc_192"}
    dl = S.diag_llr(y, genes, folds, {"pre_s0": {"fwd": sig, "rc": rng.normal(size=n)},
                                      "rand_s0": {"fwd": rng.normal(size=n), "rc": rng.normal(size=n)}},
                    tri, n_boot=50, seed=0)
    assert dl["pre_fwd"]["auc"] > 0.6 and dl["pre_fwd"]["auc_minus"] == pytest.approx(1 - dl["pre_fwd"]["auc"])
    p = {**P, "attempts": {"Z1": ["site", "down"], "Z4": P["attempts"]["Z4"]}}
    S.save_results(tmp_path / "o", tmp_path / "t", {"analysis": an}, S.t5_rows(an, p))
    assert (tmp_path / "o" / "stage0.json").exists()
    assert len(pd.read_csv(tmp_path / "t" / "T5_stage0.csv")) == 2
