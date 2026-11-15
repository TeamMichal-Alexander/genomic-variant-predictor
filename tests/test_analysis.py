"""Testy analizy H1/H2/LLR (plan analizy S_main D2–D5; OpenSpec `e4-probe-layers`)."""

from __future__ import annotations

import numpy as np
import pytest

from synthetic import make_variant_scores
from wyrocznia import analysis as A
from wyrocznia import metrics as M


def synthetic_matrix(means: dict[str, float], n_boot: int = 1000, noise: float = 0.005,
                     shared: float = 0.004, seed: int = 0) -> A.BootMatrix:
    """Macierz AUC „z bootstrapu” bez danych: średnie kolumn + szum wspólny (geny) + własny."""
    rng = np.random.default_rng(seed)
    common = shared * rng.normal(size=(n_boot, 1))
    names = list(means)
    mat = np.array([means[n] for n in names])[None, :] + common + noise * rng.normal(size=(n_boot, len(names)))
    return A.BootMatrix(names=names, boot=mat, point={n: means[n] for n in names}, n_boot=n_boot, seed=0)


def col(model: str, layer: int, pool: str = "down") -> str:
    return A.column_name(model, pool, layer)


PRE = ["pre_s0", "pre_s1", "pre_s2"]
RAND = ["rand_s0", "rand_s1", "rand_s2"]


# --- 3.1 macierz z bootstrapu ---------------------------------------------------------------


def test_boot_matrix_matches_bootstrap_auc():
    y, a, g = make_variant_scores(signal=1.0, seed=1)
    _, b, _ = make_variant_scores(signal=0.5, seed=2)
    bm = A.boot_auc_matrix(y, {"a": a, "b": b}, g, n_boot=100, seed=3)
    ra = M.bootstrap_auc(y, a, g, n_boot=100, seed=3)
    np.testing.assert_array_equal(bm.column("a"), ra["boot_aucs"])
    assert bm.point["a"] == ra["auc"]
    pb = M.paired_bootstrap(y, a, b, g, n_boot=100, seed=3)
    np.testing.assert_array_equal(bm.column("a") - bm.column("b"), pb["deltas"])


# --- 3.2 reguła warstwy, moda C -----------------------------------------------------------------


def test_select_layer_near_tie_picks_earliest():
    assert A.select_layer([0.55, 0.60, 0.603, 0.601, 0.59, 0.58, 0.57]) == 1
    assert A.select_layer([0.55, 0.60, 0.61, 0.601]) == 2
    assert A.select_layer([0.70, 0.55, 0.60], allowed=[1, 2]) == 2  # H2: tylko warstwy 1–6


def test_mode_C_tie_smaller():
    assert A.mode_C([1e-3, 1e-3, 1e-5, 1e-5, 1.0]) == 1e-5
    assert A.mode_C([0.1, 0.1, 0.1, 1e-4]) == 0.1


# --- 3.3 H1 -----------------------------------------------------------------------------------------


def h1_matrix(pre_by_layer, rand_by_layer, seed_offsets=(0.0, 0.0, 0.0), **kw):
    means = {}
    for layer, (mp, mr) in enumerate(zip(pre_by_layer, rand_by_layer)):
        for k in range(3):
            means[col(PRE[k], layer)] = mp + seed_offsets[k]
            means[col(RAND[k], layer)] = mr
    return synthetic_matrix(means, **kw)


def test_h1_identical_models_zero():
    bm = synthetic_matrix({col(m, 0): 0.6 for m in PRE + RAND}, noise=0.0)
    for k in range(3):  # identyczne kolumny pre_k i rand_k
        bm.boot[:, bm.names.index(col(RAND[k], 0))] = bm.boot[:, bm.names.index(col(PRE[k], 0))]
    r = A.pair_aggregate(bm, [col(m, 0) for m in PRE], [col(m, 0) for m in RAND])
    assert r["delta"] == 0 and (r["ci_low"], r["ci_high"]) == (0.0, 0.0) and r["p"] == 1.0


def test_h1_seed_spread_flag_and_wide_ci():
    bm = h1_matrix([0.6] * 7, [0.58] * 7, seed_offsets=(-0.03, 0.0, 0.03), noise=0.002, shared=0.001)
    r = A.pair_aggregate(bm, [col(m, 3) for m in PRE], [col(m, 3) for m in RAND])
    assert r["seed_flag"] is True
    assert r["ci_wide_high"] - r["ci_wide_low"] > r["ci_high"] - r["ci_low"]
    assert r["seed_summary"]["n"] == 3


def test_h1_curve_simultaneous_and_l0_control():
    pre = [0.56, 0.58, 0.60, 0.62, 0.61, 0.60, 0.59]
    rand = [0.56, 0.57, 0.57, 0.57, 0.57, 0.57, 0.57]
    r = A.h1_analysis(h1_matrix(pre, rand), PRE, RAND, pool="down")
    assert [row["layer"] for row in r["curve"]] == [1, 2, 3, 4, 5, 6]
    for row in r["curve"]:
        assert row["sim_ci_high"] - row["sim_ci_low"] >= 0.98 * (row["ci_high"] - row["ci_low"])
    assert r["pretraining_helps"] is True
    assert r["l0_control"]["flag"] is False
    assert r["selected_layer"] == 3
    assert r["summary_i"]["layer"] == 3


def test_h1_equal_max_on_different_layers():
    # pre i rand osiągają ten sam sufit, tylko na innych warstwach → (ii) bez efektu, (i) „efekt”.
    pre = [0.56, 0.57, 0.58, 0.59, 0.62, 0.59, 0.58]
    rand = [0.56, 0.58, 0.62, 0.58, 0.57, 0.57, 0.57]
    r = A.h1_analysis(h1_matrix(pre, rand), PRE, RAND, pool="down")
    ii = r["summary_ii"]
    assert ii["ci_low"] < 0 < ii["ci_high"]
    assert r["summary_i"]["ci_low"] > 0  # wersja „lekko optymistyczna” daje się złapać


def test_l0_control_flag():
    pre = [0.60] + [0.6] * 6
    rand = [0.57] + [0.6] * 6
    assert A.h1_analysis(h1_matrix(pre, rand), PRE, RAND, pool="down")["l0_control"]["flag"] is True


# --- 3.4 H2 ---------------------------------------------------------------------------------------------


def test_holm():
    np.testing.assert_allclose(A.holm([0.01, 0.03]), [0.02, 0.03])
    np.testing.assert_allclose(A.holm([0.04, 0.01]), [0.04, 0.02])


def test_h2_analysis():
    means = {col(m, l): (0.56 if l == 0 else 0.60 + 0.005 * (l == 3)) for m in PRE + RAND for l in range(7)}
    means["baseline_trinuc"] = 0.586
    bm = synthetic_matrix(means)
    r = A.h2_analysis(bm, PRE, RAND, pool="down", trinuc="baseline_trinuc")
    assert r["layer"] == 1  # 0,600 vs 0,605: remis ≤ 0,005 → najwcześniejsza z warstw 1–6
    assert len(r["per_seed"]) == 3 and r["all_ci_positive"] is True
    assert len(r["p_holm"]) == 2 and r["p_holm"][0] >= r["p_main"]
    assert r["l0_check"]["flag"] is False


# --- 3.5 LLR -------------------------------------------------------------------------------------------


def test_llr_sign():
    y, s, g = make_variant_scores(signal=1.0, seed=4)
    llr = -s  # P mają NIŻSZE LLR
    bm = A.boot_auc_matrix(y, {A.llr_column("pre_s0", "site"): -llr}, g, n_boot=50, seed=0)
    r = A.llr_analysis(bm, ["pre_s0"], [])
    assert r["pre_s0"]["site"]["auc"] > 0.5


def test_summary_sorted_labels():
    bm = h1_matrix([0.6] * 7, [0.6] * 7)
    r = A.h1_analysis(bm, PRE, RAND, pool="down")
    assert all(row["label"] in A.ALL_LABELS for row in r["curve"])
    assert r["summary_i"]["label"] in A.ALL_LABELS
