"""Testy odczytu bezwzględnego (OpenSpec `e7-abs-readout`, capability `absolute-state-readout`)."""

from __future__ import annotations

import copy

import numpy as np
import pandas as pd
import pytest
import torch

from wyrocznia import absread as R
from wyrocznia.baselines import trinuc_features
from wyrocznia.extract import extract_pairs
from wyrocznia.model import DNAGPT, GPTConfig
from wyrocznia.probe import ProbeResult
from wyrocznia.utils import REPO_ROOT, load_config

TINY = {"vocab_size": 5, "ctx_len": 64, "n_layer": 3, "n_head": 2, "d_model": 16, "d_ff": 32, "dropout": 0.0}
VAR = 32
A3 = ["ref_0", "ref_p1", "alt_0", "alt_p1"]
P = {"layer_rule": "x", "seeds": [0, 1], "unseen_seeds": [1], "offsets": [-1, 0, 1],
     "attempts": {"A1": ["ref_p1"], "A3": A3},
     "aux": {"M": ["ref_m1"], "K": ["trinuc", *A3], "W": A3},
     "wide_C_grid": [1.0, 10.0], "trinuc_features": "baseline_trinuc",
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
    cfg = load_config(REPO_ROOT / "configs" / "default.yaml")
    p = R.abs_params(cfg)
    assert list(p["attempts"]) == ["A1", "A2", "A3"] and list(p["aux"]) == ["M", "K", "W"]
    assert p["aux"]["W"] == p["attempts"]["A3"]
    assert p["wide_C_grid"][: len(cfg["probe"]["C_grid"])] == cfg["probe"]["C_grid"]


def test_bad_config():
    with pytest.raises(KeyError, match="alpha"):
        R.abs_params({"abs_readout": {k: v for k, v in P.items() if k != "alpha"}})
    with pytest.raises(ValueError, match="nieznane"):
        R.abs_params({"abs_readout": {**P, "attempts": {"A9": ["ref_0", "foo"]}}})
    with pytest.raises(ValueError, match="offsets"):
        R.abs_params({"abs_readout": {**P, "offsets": [0, 1]}})          # M wymaga pozycji −1
    with pytest.raises(ValueError, match="podzbiorem"):
        R.abs_params({"abs_readout": {**P, "unseen_seeds": [5]}})


def test_blocks_outside_registry():
    assert R.blocks_of(P, "A3") == A3 and R.blocks_of(P, "M") == ["ref_m1"]
    with pytest.raises(KeyError, match="A7"):
        R.blocks_of(P, "A7")


# --- ekstrakcja -------------------------------------------------------------------------------------


def test_extract_matches_site_and_manual():
    m = tiny_model()
    w, alt = windows()
    res = R.extract_abs(m, w, alt, VAR, layer=2, offsets=[-1, 0, 1], batch_pairs=5)
    assert res["ref"].shape == res["alt"].shape == (12, 3, 16)
    old = extract_pairs(m, w, alt, VAR, batch_pairs=5)
    np.testing.assert_allclose(R.site_delta(res, [-1, 0, 1]), old.site[:, 2], atol=1e-5)
    np.testing.assert_allclose(res["ref"][:, 0], res["alt"][:, 0], atol=1e-5)   # 255: wariantu jeszcze nie widać
    assert res["causal_max"] <= 1e-4
    with torch.no_grad():
        r = torch.from_numpy(w.astype(np.int64))
        a = r.clone()
        a[:, VAR] = torch.from_numpy(alt.astype(np.int64))
        hr, ha = m(r, return_hidden=True)[2][2], m(a, return_hidden=True)[2][2]
    np.testing.assert_allclose(res["ref"], hr[:, VAR - 1:VAR + 2].numpy(), atol=1e-5)
    np.testing.assert_allclose(res["alt"], ha[:, VAR - 1:VAR + 2].numpy(), atol=1e-5)
    assert not np.allclose(res["ref"][:, 2], res["alt"][:, 2])                   # 257 widzi wariant


def test_extract_batch_independent_and_errors():
    m = tiny_model()
    w, alt = windows()
    a = R.extract_abs(m, w, alt, VAR, 1, [-1, 0, 1], batch_pairs=3)
    b = R.extract_abs(m, w, alt, VAR, 1, [-1, 0, 1], batch_pairs=12)
    np.testing.assert_allclose(a["ref"], b["ref"], atol=1e-5)
    np.testing.assert_allclose(a["alt"], b["alt"], atol=1e-5)
    with pytest.raises(ValueError, match="ALT"):
        R.extract_abs(m, w, w[:, VAR], VAR, 1, [0], 4)
    with pytest.raises(ValueError, match="poza oknem"):
        R.extract_abs(m, w, alt, VAR, 1, [40], 4)


# --- macierze i sondy ---------------------------------------------------------------------------------


@pytest.fixture()
def feat_setup(tmp_path):
    m = tiny_model()
    w, alt = windows(n=30)
    ids = np.arange(100, 130)
    root = tmp_path / "features"
    for tag in ("pre_s0", "rand_s0"):
        res = R.extract_abs(m, w, alt, VAR, 1, [-1, 0, 1], batch_pairs=8)
        (root / tag).mkdir(parents=True)
        assert not R.abs_done(root / tag)
        R.save_abs(root / tag, res, ids, {"layer": 1})
        assert R.abs_done(root / tag)
    (root / "baseline_trinuc").mkdir()
    np.save(root / "baseline_trinuc" / "S_main.npy", trinuc_features(w, alt, var_index=VAR))
    np.save(root / "baseline_trinuc" / "S_main_ids.npy", ids)
    return root, ids, res


def test_build_matrix_dims_order_ids(feat_setup):
    root, ids, res = feat_setup
    X = R.build_matrix(root, "pre_s0", A3, ids, [-1, 0, 1], "baseline_trinuc")
    assert X.shape == (30, 4 * 16) and X.dtype == np.float32
    np.testing.assert_allclose(X[:, :16], res["ref"][:, 1], atol=1e-2)           # ref_0 pierwszy
    np.testing.assert_allclose(X[:, 48:], res["alt"][:, 2], atol=1e-2)           # alt_p1 ostatni
    K = R.build_matrix(root, "pre_s0", P["aux"]["K"], ids, [-1, 0, 1], "baseline_trinuc")
    assert K.shape == (30, 192 + 64) and np.all(K[:, :192].sum(axis=1) == 1)
    with pytest.raises(ValueError, match="kolejność"):
        R.load_block(root / "pre_s0", "ref_0", ids[::-1], [-1, 0, 1])
    with pytest.raises(ValueError, match="wierszy"):
        R.save_abs(root / "pre_s0", res, ids[:5], {})


def test_run_probes_skip_and_wide_grid(feat_setup, tmp_path):
    root, ids, _ = feat_setup
    rng = np.random.default_rng(0)
    s = pd.DataFrame({"variation_id": ids, "gene": [f"G{i}" for i in range(30)],
                      "label": rng.integers(0, 2, 30), "fold": np.arange(30) % 5})
    calls = []

    def fake_probe(X, y, genes, folds, ids, cfg):
        calls.append((X.shape[1], tuple(cfg["probe"]["C_grid"])))
        oof = pd.DataFrame({"variation_id": ids, "gene": genes, "label": y, "fold": folds,
                            "score": X[:, 0].astype(float), "pred": 0})
        return ProbeResult(oof=oof, summary={"auc": 0.5, "ci_low": 0.4, "ci_high": 0.6, "C_per_fold": [1.0]})

    cfg = {"probe": {"C_grid": [1.0], "inner_folds": 3, "max_iter": 10},
           "stats": {"n_boot": 10, "n_perm": 10, "boot_seed": 0}}
    before = copy.deepcopy(cfg)
    layers = {"pre_s0": 1, "rand_s0": 1}
    out = tmp_path / "out"
    sc = R.run_probes(P, layers, root, s, out, cfg, probe_fn=fake_probe, log=lambda x: None)
    assert cfg == before                                                          # siatka projektu nietknięta
    assert len(calls) == 10 and len(sc) == 10 and "W|rand_s0" in sc
    # A1, A3, M, K — siatka projektu; W — siatka rozszerzona
    assert [c for c in calls if c[1] == (1.0, 10.0)] == [(64, (1.0, 10.0))] * 2
    assert sorted(c[0] for c in calls if c[1] == (1.0,)) == [16, 16, 16, 16, 64, 64, 256, 256]
    R.run_probes(P, layers, root, s, out, cfg, probe_fn=fake_probe, log=lambda x: None)
    assert len(calls) == 10                                                       # gotowe pominięte
    assert len(list(out.glob("oof_*.parquet"))) == 10


# --- analiza ---------------------------------------------------------------------------------------------


def test_class_mean_auc_within_group():
    y = np.array([1, 0, 1, 0, 0, 0, 1, 1])
    groups = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    perfect_within = np.array([2, 1, 2, 1, 1, 1, 2, 2.0])                         # idealne w klasie, klasy równe
    assert R.class_mean_auc(y, perfect_within, groups) == pytest.approx(0.5)
    g2 = np.array([0, 1, 0, 1, 1, 1, 0, 0])                                       # klasa = etykieta
    assert R.class_mean_auc(y, np.arange(8.0) * 0 + g2 * -1 + 1, g2) == pytest.approx(1.0)


def test_confirm_rule():
    p1 = {"delta": 0.012, "p_holm": 0.01, "p": 0.2}
    assert R.confirm_rule(p1, {"ci_low": 0.001}, 0.01, 0.05)["confirmed"]
    assert R.confirm_rule(p1, {"ci_low": 0.001}, 0.01, 0.05)["verdict"] == "odczyt bezwzględny potwierdzony"
    assert not R.confirm_rule({**p1, "delta": 0.009}, {"ci_low": 0.001}, 0.01, 0.05)["confirmed"]
    assert not R.confirm_rule({**p1, "p_holm": 0.06}, {"ci_low": 0.001}, 0.01, 0.05)["confirmed"]
    r = R.confirm_rule(p1, {"ci_low": -0.001}, 0.01, 0.05)                        # brak przewagi nad rand
    assert not r["confirmed"] and r["verdict"].endswith("niepotwierdzony")
    assert not R.confirm_rule(p1, {"ci_low": 0.001}, 0.01, 0.05, p_key="p")["confirmed"]


def test_analyze_and_save(tmp_path):
    rng = np.random.default_rng(0)
    n = 1500
    y = (rng.random(n) < 0.2).astype(int)
    genes = np.array([f"G{i % 300}" for i in range(n)])
    folds = np.array([i % 300 % 5 for i in range(n)])
    tri = rng.integers(0, 192, n)
    sig = y + rng.normal(size=n)
    noise = lambda: rng.normal(size=n)
    scores = {}
    for z, strength in (("A1", 0.3), ("A3", 1.0), ("M", 0.1), ("K", 1.2), ("W", 1.0)):
        for k in (0, 1):
            scores[f"{z}|pre_s{k}"] = strength * sig + noise()
            scores[f"{z}|rand_s{k}"] = noise()
    down = {f"pre_s{k}": 0.3 * sig + noise() for k in (0, 1)}
    comb = {f"pre_s{k}": 0.8 * sig + noise() for k in (0, 1)}
    an = R.analyze(y, genes, folds, scores, P, down, 0.2 * sig + noise(), comb, tri, n_boot=100, seed=0)
    d = an["decision"]
    assert d["best"] == "A3" and d["confirmed"] and d["unseen"]["confirmed"] and d["winner_inflation"] > 0
    for z in ("A1", "A3"):
        r = an["attempts"][z]
        assert {"auc_pre", "auc_rand", "P1", "P2", "P3", "unseen", "decomposition"} <= set(r)
        assert "p_holm" in r["P1"] and r["P1"]["p_holm"] >= r["P1"]["p"]
        assert set(r["decomposition"]["pre"]) == {"within_gene", "within_trinuc", "between_trinuc"}
        assert len(r["unseen"]["P1"]["delta_k"]) == 1 and len(r["P1"]["delta_k"]) == 2
    assert set(an["aux"]) == {"M", "K", "W"}
    assert "p_holm" not in an["aux"]["M"]["vs_trinuc"]                           # pomocnicze poza Holmem
    assert "vs_C" in an["aux"]["K"] and "vs_C" not in an["aux"]["M"]
    assert an["aux"]["W"]["same_blocks_as"] == "A3" and "minus_attempt_rand" in an["aux"]["W"]
    assert an["attempts"]["A3"]["decomposition"]["pre"]["within_trinuc"] > 0.55
    rows = R.t6_rows(an, P)
    R.save_results(tmp_path / "o", tmp_path / "t", {"analysis": an}, rows)
    assert (tmp_path / "o" / "abs.json").exists()
    t = pd.read_csv(tmp_path / "t" / "T6_abs_readout.csv")
    assert list(t["probe"]) == ["A1", "A3", "M", "K", "W"] and list(t["kind"][:2]) == ["rejestr"] * 2
