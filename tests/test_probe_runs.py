"""Testy wczytania cech i zapisu wyników sondy (OpenSpec `e3-baselines`, capability `probe-runs`)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from synthetic import make_probe_data
from wyrocznia import probe as P

IDS = np.array([11, 12, 13, 14, 15])


def write_feature_dir(path, X, ids=IDS, name="S_main", suffix=None):
    path.mkdir(parents=True, exist_ok=True)
    fname = name if suffix is None else f"{name}_{suffix}"
    if sp.issparse(X):
        sp.save_npz(path / f"{fname}.npz", X)
    else:
        np.save(path / f"{fname}.npy", X)
    if ids is not None:
        np.save(path / f"{name}_ids.npy", ids)
    return path


# --- wczytanie cech -------------------------------------------------------------------------


def test_load_dense_baseline(tmp_path):
    X = np.arange(15, dtype=np.uint8).reshape(5, 3)
    d = write_feature_dir(tmp_path / "baseline_trinuc", X)
    np.testing.assert_array_equal(P.load_features(d, "S_main", IDS), X)


def test_load_sparse_baseline(tmp_path):
    X = sp.random(5, 40, density=0.2, format="csr", dtype=np.float32, random_state=0)
    d = write_feature_dir(tmp_path / "baseline_kmer", X)
    out = P.load_features(d, "S_main", IDS)
    assert sp.issparse(out)
    np.testing.assert_array_equal(out.toarray(), X.toarray())


def test_load_model_layer(tmp_path):
    H = np.random.default_rng(0).normal(size=(5, 7, 256)).astype(np.float16)
    d = write_feature_dir(tmp_path / "pre_s0", H, suffix="down")
    out = P.load_features(d, "S_main", IDS, pool="down", layer=4)
    assert out.shape == (5, 256)
    np.testing.assert_array_equal(out, H[:, 4, :])


def test_ids_in_other_order_raise(tmp_path):
    d = write_feature_dir(tmp_path / "b", np.zeros((5, 2)), ids=IDS[::-1])
    with pytest.raises(ValueError, match="kolejno"):
        P.load_features(d, "S_main", IDS)


def test_wrong_length_raises(tmp_path):
    d = write_feature_dir(tmp_path / "b", np.zeros((4, 2)), ids=None)
    with pytest.raises(ValueError):
        P.load_features(d, "S_main", IDS)


def test_missing_features_raise(tmp_path):
    with pytest.raises(FileNotFoundError):
        P.load_features(tmp_path / "nic", "S_main", IDS)


# --- zapis wyników -----------------------------------------------------------------------------


@pytest.fixture
def result():
    d = make_probe_data(signal=1.0)
    return P.run_probe(d["X"], d["y"], d["genes"], d["folds"], ids=d["ids"], C=0.1)


def test_oof_file_names():
    assert P.oof_filename("baseline_kmer") == "oof_baseline_kmer.parquet"
    assert P.oof_filename("pre_s0", "down", 4) == "oof_pre_s0_down_L4.parquet"


def test_save_oof(tmp_path, result):
    path = P.save_oof(result, tmp_path, "pre_s0", "down", 4)
    back = pd.read_parquet(path)
    assert list(back.columns) == ["variation_id", "gene", "label", "fold", "score", "pred"]
    pd.testing.assert_frame_equal(back, result.oof)


def test_summary_replaces_same_combination(tmp_path, result):
    path = tmp_path / "summary.csv"
    P.update_summary(path, P.summary_row(result, "baseline_kmer"))
    P.update_summary(path, P.summary_row(result, "pre_s0", "down", 4))
    P.update_summary(path, P.summary_row(result, "pre_s0", "down", 5))
    row = P.summary_row(result, "baseline_kmer")
    row["auc"] = 0.123
    P.update_summary(path, row)  # ponownie ta sama kombinacja
    df = pd.read_csv(path)
    assert len(df) == 3
    assert df.loc[df["features"] == "baseline_kmer", "auc"].tolist() == [0.123]
    assert sorted(df.loc[df["features"] == "pre_s0", "layer"].tolist()) == [4, 5]


def test_summary_row_columns(result):
    row = P.summary_row(result, "pre_s0", "down", 4)
    for key in ["features", "pool", "layer", "auc", "ci_low", "ci_high", "auc_fold_mean", "pr_auc",
                "macro_f1", "balanced_accuracy", "n", "n_genes", "n_B", "n_P", "C_per_fold",
                "n_conv_warnings", "n_boot", "git_commit", "date", "C_edge_folds"]:
        assert key in row, key


# --- pomijanie gotowych kombinacji (e4-probe-layers) ---------------------------------------------


def test_pending_skips_done(tmp_path):
    grid = [1e-6, 1.0]
    keys = [("pre_s0", "down", 0), ("pre_s0", "down", 1), ("baseline_kmer", None, None)]
    state = {}
    assert P.pending_runs(tmp_path, keys, grid, state) == keys
    for f, pool, layer in keys[:2]:
        (tmp_path / P.oof_filename(f, pool, layer)).write_text("x")
        P.mark_done(state, f, pool, layer, grid)
    assert P.pending_runs(tmp_path, keys, grid, state) == keys[2:]
    assert P.pending_runs(tmp_path, keys, [1e-3, 1.0], state) == keys  # inna siatka → liczyć od nowa
    assert P.pending_runs(tmp_path, keys, grid, state, force=True) == keys
