"""Testy sondy (TECHNICAL §12; OpenSpec `e3-probe`)."""

from __future__ import annotations

import numpy as np
import pytest
import scipy.sparse as sp
import torch

from synthetic import make_probe_data
from wyrocznia import metrics as M
from wyrocznia import probe as P

OOF_COLUMNS = ["variation_id", "gene", "label", "fold", "score", "pred"]


def run(d, **kw):
    return P.run_probe(d["X"], d["y"], d["genes"], d["folds"], ids=d["ids"], **kw)


# --- 2.1 pokrycie, sygnał ------------------------------------------------------


def test_oof_coverage_and_order():
    d = make_probe_data(signal=1.0)
    r = run(d, C=0.1)
    assert list(r.oof.columns) == OOF_COLUMNS
    assert len(r.oof) == len(d["y"])
    np.testing.assert_array_equal(r.oof["variation_id"], d["ids"])
    np.testing.assert_array_equal(r.oof["fold"], d["folds"])
    np.testing.assert_array_equal(r.oof["label"], d["y"])
    assert r.oof["score"].between(0, 1).all()


def test_signal_recovered():
    r = run(make_probe_data(signal=3.0))
    assert r.summary["auc"] > 0.9


def test_no_signal_ci_contains_half():
    r = run(make_probe_data(signal=0.0, seed=3))
    assert r.summary["ci_low"] < 0.5 < r.summary["ci_high"]


# --- 2.2 brak przecieku -------------------------------------------------------


@pytest.mark.parametrize("k", [0, 3])
def test_shuffling_test_fold_labels_changes_nothing_for_that_fold(k):
    d = make_probe_data(signal=1.0, seed=1)
    before = run(d)
    d2 = {key: v.copy() for key, v in d.items()}
    m = d2["folds"] == k
    d2["y"][m] = np.random.default_rng(5).permutation(d2["y"][m])
    after = run(d2)
    np.testing.assert_array_equal(before.oof["score"][m], after.oof["score"][m])
    assert before.summary["C_per_fold"][k] == after.summary["C_per_fold"][k]


def test_changing_test_fold_features_does_not_change_its_C():
    d = make_probe_data(signal=1.0, seed=2)
    before = run(d)
    d2 = {key: v.copy() for key, v in d.items()}
    m = d2["folds"] == 2
    d2["X"][m] = 100 * np.random.default_rng(0).normal(size=d2["X"][m].shape)
    after = run(d2)
    assert before.summary["C_per_fold"][2] == after.summary["C_per_fold"][2]


# --- 2.3 wybór C ------------------------------------------------------------------


def test_fixed_C_everywhere():
    r = run(make_probe_data(signal=1.0), C=0.01)
    assert r.summary["C_per_fold"] == [0.01] * 5


def test_C_from_grid(cfg):
    r = run(make_probe_data(signal=0.5), cfg=cfg)
    assert set(r.summary["C_per_fold"]) <= set(cfg["probe"]["C_grid"])


def test_tie_picks_smaller_C():
    # Idealny rozdział: każde C daje wewnętrzny AUC = 1 → remis → najmniejsze C z siatki.
    d = make_probe_data(signal=50.0)
    r = run(d)
    assert r.summary["C_per_fold"] == [min(P.C_GRID)] * 5


# --- 2.4 macierz rzadka, decyzje -------------------------------------------------


def test_sparse_matches_dense():
    d = make_probe_data(signal=1.0, seed=4)
    X = d["X"].copy()
    X[np.abs(X) < 1.0] = 0.0  # rzadka struktura
    dense = P.run_probe(X, d["y"], d["genes"], d["folds"], C=0.1)
    sparse = P.run_probe(sp.csr_matrix(X), d["y"], d["genes"], d["folds"], C=0.1)
    # Różnią się tylko centrowaniem, które przy wyrazie wolnym nie zmienia modelu (do tolerancji lbfgs).
    np.testing.assert_allclose(dense.oof["score"], sparse.oof["score"], atol=1e-3)


def test_pred_consistent_with_score():
    r = run(make_probe_data(signal=1.0), C=0.1)
    np.testing.assert_array_equal(r.oof["pred"], (r.oof["score"] > 0.5).astype(int))


# --- 2.5 podsumowanie ----------------------------------------------------------------


def test_summary_fields_and_ci_from_oof(cfg):
    r = run(make_probe_data(signal=1.0), cfg=cfg)
    for key in ["auc", "ci_low", "ci_high", "pr_auc", "macro_f1", "balanced_accuracy", "confusion",
                "n", "n_genes", "n_B", "n_P", "C_per_fold", "auc_per_fold", "n_conv_warnings"]:
        assert key in r.summary, key
    sp_ = M.stats_params(cfg)
    b = M.bootstrap_auc(r.oof["label"], r.oof["score"], r.oof["gene"], n_boot=sp_["n_boot"], seed=sp_["seed"])
    assert (r.summary["auc"], r.summary["ci_low"], r.summary["ci_high"]) == (b["auc"], b["ci_low"], b["ci_high"])
    assert len(r.summary["auc_per_fold"]) == 5


# --- 2.6 walidacja wejścia -------------------------------------------------------------


def test_gene_in_two_folds_raises():
    d = make_probe_data()
    g0 = d["genes"][d["folds"] == 0][0]
    d["genes"] = d["genes"].copy()
    d["genes"][np.flatnonzero(d["folds"] == 1)[0]] = g0  # gen g0 teraz w foldach 0 i 1
    with pytest.raises(ValueError, match=str(g0)):
        run(d)


def test_nan_raises():
    d = make_probe_data()
    d["X"][3, 1] = np.nan
    with pytest.raises(ValueError):
        run(d)


def test_length_mismatch_raises():
    d = make_probe_data()
    with pytest.raises(ValueError):
        P.run_probe(d["X"][:-1], d["y"], d["genes"], d["folds"])


def test_fold_with_one_class_raises():
    d = make_probe_data()
    d["y"] = d["y"].copy()
    d["y"][d["folds"] == 4] = 0
    with pytest.raises(ValueError, match="fold"):
        run(d)


# --- 2.7 powtarzalność, config ----------------------------------------------------------


def test_reproducible_regardless_of_global_rng():
    d = make_probe_data(signal=1.0)
    r1 = run(d)
    np.random.seed(99)
    torch.manual_seed(99)
    r2 = run(d)
    np.testing.assert_array_equal(r1.oof["score"], r2.oof["score"])
    assert r1.summary["C_per_fold"] == r2.summary["C_per_fold"]
    assert (r1.summary["ci_low"], r1.summary["ci_high"]) == (r2.summary["ci_low"], r2.summary["ci_high"])


def test_defaults_match_config(cfg):
    p = cfg["probe"]
    assert (P.C_GRID, P.INNER_FOLDS, P.MAX_ITER) == (list(p["C_grid"]), p["inner_folds"], p["max_iter"])


# --- flaga C na krawędzi siatki (e4-probe-layers, plan D1) -------------------------------


def test_count_edge_folds():
    grid = [1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]
    assert P.count_edge_folds([1e-6, 1e-6, 1e-3, 1e-3, 1.0], grid) == 3
    assert P.count_edge_folds([1e-4] * 5, grid) == 0


def test_summary_has_edge_flag(cfg):
    r = run(make_probe_data(signal=1.0), C=1e-6, cfg=cfg)
    assert r.summary["C_edge_folds"] == 5
