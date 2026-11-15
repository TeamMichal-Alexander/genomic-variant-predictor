"""Testy statystyki ewaluacji (TECHNICAL §14, §17; OpenSpec `e3-metrics`)."""

from __future__ import annotations

import time

import numpy as np
import pytest
import torch
from sklearn.metrics import roc_auc_score

from synthetic import make_variant_scores
from wyrocznia import metrics as M


# --- 2.1 metryki punktowe ----------------------------------------------------


def test_perfect_classifier_metrics():
    y, s, g = make_variant_scores(perfect=True)
    r = M.classification_metrics(y, s, g)
    assert r["auc"] == 1.0
    assert r["pr_auc"] == 1.0


def test_counts():
    y = np.array([0, 0, 0, 0, 0, 0, 0, 1, 1, 1])
    s = np.arange(10, dtype=float)
    g = np.array(list("AABBCCDDDA"))
    r = M.classification_metrics(y, s, g)
    assert (r["n"], r["n_genes"], r["n_B"], r["n_P"]) == (10, 4, 7, 3)


def test_without_pred_decision_fields_empty():
    y, s, g = make_variant_scores(signal=1.0)
    r = M.classification_metrics(y, s, g)
    assert r["macro_f1"] is None and r["balanced_accuracy"] is None and r["confusion"] is None
    assert 0.5 < r["auc"] < 1.0


def test_with_pred_decision_fields():
    y = np.array([0, 0, 1, 1])
    r = M.classification_metrics(y, np.array([0.1, 0.6, 0.4, 0.9]), np.array(list("ABCD")),
                                 pred=np.array([0, 1, 0, 1]))
    assert r["confusion"] == [[1, 1], [1, 1]]  # [[TN, FP], [FN, TP]]
    assert r["balanced_accuracy"] == pytest.approx(0.5)
    assert r["macro_f1"] == pytest.approx(0.5)


def test_single_class_raises():
    with pytest.raises(ValueError):
        M.classification_metrics(np.zeros(5, int), np.arange(5.0), np.array(list("ABCDE")))


def test_length_mismatch_raises():
    with pytest.raises(ValueError):
        M.classification_metrics(np.array([0, 1]), np.arange(3.0), np.array(list("ABC")))


# --- 2.2 bootstrap po genach -------------------------------------------------


def test_bootstrap_perfect_ci_is_one():
    y, s, g = make_variant_scores(perfect=True)
    r = M.bootstrap_auc(y, s, g, n_boot=200, seed=0)
    assert r["auc"] == 1.0
    assert (r["ci_low"], r["ci_high"]) == (1.0, 1.0)


def test_bootstrap_random_ci_contains_half():
    y, s, g = make_variant_scores(n=2000, n_genes=300, seed=1)
    r = M.bootstrap_auc(y, s, g, n_boot=500, seed=0)
    assert r["ci_low"] < 0.5 < r["ci_high"]
    assert r["n_valid"] + r["n_skipped"] == 500


def test_gene_bootstrap_wider_than_variant_bootstrap():
    # 20 dużych genów: w połowie wynik rośnie z P, w połowie maleje — AUC zależy od tego, które geny wylosujemy.
    rng = np.random.default_rng(0)
    y, s, g = [], [], []
    for i in range(20):
        yi = (rng.random(100) < 0.3).astype(int)
        sign = 1.0 if i % 2 == 0 else -1.0
        y.append(yi), s.append(sign * 2.0 * yi + rng.normal(size=100)), g.append(np.full(100, i))
    y, s, g = np.concatenate(y), np.concatenate(s), np.concatenate(g)
    by_gene = M.bootstrap_auc(y, s, g, n_boot=500, seed=0)
    by_variant = M.bootstrap_auc(y, s, np.arange(len(y)), n_boot=500, seed=0)  # każdy wariant = osobny „gen”
    assert by_gene["ci_high"] - by_gene["ci_low"] > 2 * (by_variant["ci_high"] - by_variant["ci_low"])


def test_gene_drawn_twice_contributes_twice():
    genes = np.array(["A", "A", "A", "B", "C", "C"])
    gb = M.GeneBootstrap(genes, n_boot=50, seed=3)
    sizes = {"A": 3, "B": 1, "C": 2}
    for b in range(50):
        idx = gb.indices(b)
        drawn = gb.gene_names[gb.draws[b]]
        expected = sum(sizes[x] for x in drawn)
        assert len(idx) == expected
        for name in sizes:  # krotność wariantów genu = liczba wylosowań × wielkość genu
            assert np.isin(idx, np.flatnonzero(genes == name)).sum() == (drawn == name).sum() * sizes[name]


# --- 2.3 powtórzenia z jedną klasą -------------------------------------------


def test_single_class_replicates_skipped_with_warning():
    # 50 genów po 4 warianty, P tylko w jednym genie → ok. 36% prób bez żadnego P.
    g = np.repeat(np.arange(50), 4)
    y = np.zeros(200, int)
    y[:2] = 1
    s = np.random.default_rng(0).normal(size=200)
    with pytest.warns(UserWarning, match="pominięto"):
        r = M.bootstrap_auc(y, s, g, n_boot=300, seed=0)
    assert r["n_skipped"] > 0.05 * 300
    assert r["n_valid"] + r["n_skipped"] == 300
    assert np.isnan(r["boot_aucs"]).sum() == r["n_skipped"]


# --- 2.4 porównanie sparowane ------------------------------------------------


def test_paired_same_method():
    y, s, g = make_variant_scores(signal=1.0)
    r = M.paired_bootstrap(y, s, s, g, n_boot=200, seed=0)
    assert r["delta"] == 0.0
    assert (r["ci_low"], r["ci_high"]) == (0.0, 0.0)
    assert r["p"] == 1.0


def test_paired_clearly_better():
    y, s_good, g = make_variant_scores(perfect=True)
    _, s_rand, _ = make_variant_scores(seed=7)
    r = M.paired_bootstrap(y, s_good, s_rand, g, n_boot=300, seed=0)
    assert r["ci_low"] > 0
    assert r["p"] == 0.0
    assert r["p_floor"] == pytest.approx(1 / r["n_valid"])


def test_paired_consistent_with_single_bootstraps():
    y, a, g = make_variant_scores(signal=1.0, seed=2)
    _, b, _ = make_variant_scores(signal=0.5, seed=3)
    ra = M.bootstrap_auc(y, a, g, n_boot=200, seed=5)
    rb = M.bootstrap_auc(y, b, g, n_boot=200, seed=5)
    rp = M.paired_bootstrap(y, a, b, g, n_boot=200, seed=5)
    np.testing.assert_array_equal(rp["deltas"], ra["boot_aucs"] - rb["boot_aucs"])
    assert rp["delta"] == pytest.approx(ra["auc"] - rb["auc"], abs=0.02)  # średnia Δ ≈ różnica punktowa


# --- 2.5 test permutacyjny ---------------------------------------------------


def test_permutation_perfect_signal():
    y, s, _ = make_variant_scores(n=1000, n_genes=100, perfect=True)
    r = M.permutation_test(y, s, n_perm=1000, seed=0)
    assert r["auc"] == 1.0
    assert r["p"] == pytest.approx(1 / 1001)


def test_permutation_no_signal():
    y, s, _ = make_variant_scores(n=1000, n_genes=100, seed=4)
    r = M.permutation_test(y, s, n_perm=1000, seed=0)
    assert r["p"] > 0.05


@pytest.mark.parametrize("perfect", [True, False])
def test_permutation_p_in_range(perfect):
    y, s, _ = make_variant_scores(n=300, n_genes=50, perfect=perfect, seed=9)
    r = M.permutation_test(y, s, n_perm=50, seed=1)
    assert 0 < r["p"] <= 1


# --- 2.6 powtarzalność -------------------------------------------------------


def test_bootstrap_reproducible_and_independent_of_global_rng():
    y, s, g = make_variant_scores(signal=0.7)
    r1 = M.bootstrap_auc(y, s, g, n_boot=100, seed=11)
    np.random.seed(123)
    torch.manual_seed(123)
    np.random.random(1000)
    r2 = M.bootstrap_auc(y, s, g, n_boot=100, seed=11)
    assert (r1["ci_low"], r1["ci_high"]) == (r2["ci_low"], r2["ci_high"])
    np.testing.assert_array_equal(r1["boot_aucs"], r2["boot_aucs"])
    p1 = M.permutation_test(y, s, n_perm=100, seed=11)
    np.random.seed(7)
    assert M.permutation_test(y, s, n_perm=100, seed=11)["p"] == p1["p"]


def test_other_seed_other_draws():
    g = make_variant_scores()[2]
    assert not np.array_equal(M.GeneBootstrap(g, 20, seed=0).draws, M.GeneBootstrap(g, 20, seed=1).draws)


# --- 2.7 agregacja seedów ----------------------------------------------------


def test_seed_summary():
    r = M.seed_summary([0.70, 0.72, 0.74])
    assert r["mean"] == pytest.approx(0.72)
    assert r["sd"] == pytest.approx(0.02)
    assert r["n"] == 3


# --- 3.6 zgodność własnego AUC ze sklearn, 3.8 wartości domyślne z configu ---


@pytest.mark.parametrize("seed", range(5))
def test_fast_auc_matches_sklearn(seed):
    rng = np.random.default_rng(seed)
    y = (rng.random(500) < 0.2).astype(int)
    s = np.round(rng.normal(size=500) + y, 1)  # zaokrąglenie → dużo remisów
    assert M.auc(y, s) == pytest.approx(roc_auc_score(y, s), abs=1e-12)


def test_defaults_match_config(cfg):
    st = cfg["stats"]
    assert (M.N_BOOT, M.N_PERM, M.BOOT_SEED) == (st["n_boot"], st["n_perm"], st["boot_seed"])
    assert M.stats_params(cfg) == {"n_boot": st["n_boot"], "n_perm": st["n_perm"], "seed": st["boot_seed"]}


# --- 2.8 wydajność -----------------------------------------------------------


@pytest.mark.slow
def test_bootstrap_speed_s_main_size():
    y, s, g = make_variant_scores(n=37_000, n_genes=6_500, signal=0.5)
    t0 = time.perf_counter()
    M.bootstrap_auc(y, s, g, n_boot=1000, seed=0)
    assert time.perf_counter() - t0 < 30


# --- e4-probe-layers: wspólny bootstrap wielu par, jednoczesny CI, klasyfikacja ------------


def test_paired_multi_single_pair_equals_paired():
    y, a, g = make_variant_scores(signal=1.0, seed=2)
    _, b, _ = make_variant_scores(signal=0.5, seed=3)
    one = M.paired_bootstrap(y, a, b, g, n_boot=200, seed=4)
    multi = M.paired_bootstrap_multi(y, [a], [b], g, n_boot=200, seed=4)
    for key in ["delta", "ci_low", "ci_high", "p", "p_floor", "n_valid"]:
        assert multi[key] == one[key], key
    np.testing.assert_array_equal(multi["deltas"], one["deltas"])


def test_paired_multi_mean_of_pairs():
    y, a1, g = make_variant_scores(signal=1.0, seed=2)
    a2, a3 = (make_variant_scores(signal=s, seed=k)[1] for s, k in [(0.8, 5), (1.2, 6)])
    b1, b2, b3 = (make_variant_scores(signal=0.3, seed=k)[1] for k in (7, 8, 9))
    r = M.paired_bootstrap_multi(y, [a1, a2, a3], [b1, b2, b3], g, n_boot=150, seed=1)
    np.testing.assert_allclose(r["deltas"], r["deltas_k"].mean(axis=1))
    for k, (a, b) in enumerate([(a1, b1), (a2, b2), (a3, b3)]):
        single = M.paired_bootstrap(y, a, b, g, n_boot=150, seed=1)
        np.testing.assert_array_equal(r["deltas_k"][:, k], single["deltas"])
    assert len(r["delta_k"]) == 3


def test_simultaneous_ci_coverage():
    # Prawdziwe Δ = 0 dla 6 porównań; „bootstrap” = punkt + szum. Odsetek symulacji, w których
    # którykolwiek jednoczesny CI nie zawiera 0, ma być ≈ 5%.
    rng = np.random.default_rng(0)
    misses = 0
    n_sim = 1500
    for _ in range(n_sim):
        point = rng.normal(size=6)
        boot = point + rng.normal(size=(1000, 6))
        r = M.simultaneous_ci(boot, point)
        misses += bool(((r["ci_low"] > 0) | (r["ci_high"] < 0)).any())
    assert abs(misses / n_sim - 0.05) < 0.03


def test_simultaneous_ci_not_narrower_than_single():
    rng = np.random.default_rng(1)
    point = np.array([0.01, 0.02, 0.0, 0.03, 0.015, 0.005])
    boot = point + 0.005 * rng.normal(size=(2000, 6))
    r = M.simultaneous_ci(boot, point)
    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
    assert (r["ci_high"] - r["ci_low"] >= 0.98 * (hi - lo)).all()
    assert r["crit"] > 1.96
    assert (np.diff(r["p_adj"][np.argsort(np.abs(point / r["se"]))]) <= 1e-12).all()  # większy |z| → mniejsze p


def test_simultaneous_ci_zero_variance():
    r = M.simultaneous_ci(np.zeros((100, 3)), np.zeros(3))
    assert (r["ci_low"] == 0).all() and (r["ci_high"] == 0).all() and (r["p_adj"] == 1).all()


@pytest.mark.parametrize("delta, lo, hi, agree, label", [
    (0.03, 0.01, 0.05, True, "praktycznie istotne"),
    (0.01, 0.002, 0.018, True, "istotne, ale małe"),
    (0.001, -0.01, 0.012, True, "≈"),
    (0.0, -0.03, 0.03, True, "nierozstrzygnięte"),
    (0.03, 0.01, 0.05, False, "nierozstrzygnięte"),
    (-0.03, -0.05, -0.01, True, "praktycznie istotne (ujemne)"),
    (-0.01, -0.018, -0.002, True, "istotne, ale małe (ujemne)"),
])
def test_classify_effect(delta, lo, hi, agree, label):
    assert M.classify_effect(delta, lo, hi, seeds_agree=agree) == label
