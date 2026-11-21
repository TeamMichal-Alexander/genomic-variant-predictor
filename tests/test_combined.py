"""Testy sond łączonych i analizy przyrostu (OpenSpec `e4-combined`, capability `combined-probing`)."""

from __future__ import annotations

import json
from itertools import product

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from synthetic import make_probe_data
from wyrocznia import analysis as A
from wyrocznia import combined as CB
from wyrocznia import probe as P

IDS = np.array([11, 12, 13, 14, 15])
RULE = {"pre": ("down", 2), "rand": ("down", 1)}


def write_dir(path, X, ids, suffix=None):
    path.mkdir(parents=True, exist_ok=True)
    name = "S_main" if suffix is None else f"S_main_{suffix}"
    if sp.issparse(X):
        sp.save_npz(path / f"{name}.npz", X)
    else:
        np.save(path / f"{name}.npy", X)
    np.save(path / "S_main_ids.npy", ids)
    return path


def write_rule(path, pre=(2, "down"), rand=(1, "down")):
    path.write_text(json.dumps({"pre": {"layer": pre[0], "pool": pre[1], "C": 1.0},
                                "rand_own_best": {"layer": rand[0], "pool": rand[1], "C": 0.01}}))
    return path


# --- konfiguracja i reguła ------------------------------------------------------------------------


def test_read_layer_rule(tmp_path):
    assert CB.read_layer_rule(write_rule(tmp_path / "r.json")) == RULE


def test_missing_rule_raises(tmp_path):
    with pytest.raises(FileNotFoundError, match="reguły"):
        CB.read_layer_rule(tmp_path / "brak.json")


def test_expand_sets_uses_rule_layers():
    sets = {"A": ["baseline_trinuc"], "B": ["baseline_trinuc", "rand"], "C": ["baseline_trinuc", "pre"]}
    out = CB.expand_sets(sets, RULE, [0, 1, 2])
    assert list(out) == ["A", "B_0", "B_1", "B_2", "C_0", "C_1", "C_2"]
    assert out["A"] == [CB.Block("baseline_trinuc")]
    assert out["C_1"] == [CB.Block("baseline_trinuc"), CB.Block("pre_s1", "down", 2)]
    assert out["B_2"] == [CB.Block("baseline_trinuc"), CB.Block("rand_s2", "down", 1)]


def test_combined_params_requires_section():
    with pytest.raises(KeyError):
        CB.combined_params({})


def test_default_config_sets():
    from wyrocznia.utils import REPO_ROOT, load_config
    c = CB.combined_params(load_config(REPO_ROOT / "configs" / "default.yaml"))
    out = CB.expand_sets(c["sets"], RULE, c["seeds"])
    assert sorted(out) == sorted(["A", "D0"] + [f"{g}_{k}" for g in "BCD" for k in (0, 1, 2)])


# --- łączenie bloków --------------------------------------------------------------------------------


def test_stack_dense_and_sparse(tmp_path):
    rng = np.random.default_rng(0)
    tri = np.zeros((5, 192), dtype=np.uint8)
    tri[np.arange(5), rng.integers(0, 192, 5)] = 1
    km = sp.random(5, 5780, density=0.01, format="csr", dtype=np.float32, random_state=1)
    write_dir(tmp_path / "baseline_trinuc", tri, IDS)
    write_dir(tmp_path / "baseline_kmer", km, IDS)
    X = CB.stack_blocks(tmp_path, [CB.Block("baseline_trinuc"), CB.Block("baseline_kmer")], IDS)
    assert sp.issparse(X) and X.shape == (5, 5972)
    np.testing.assert_array_equal(X[:, :192].toarray(), tri)
    np.testing.assert_allclose(X[:, 192:].toarray(), km.toarray())


def test_stack_dense_with_model_layer(tmp_path):
    H = np.random.default_rng(2).normal(size=(5, 7, 16)).astype(np.float16)
    tri = np.eye(5, 192, dtype=np.uint8)
    write_dir(tmp_path / "baseline_trinuc", tri, IDS)
    write_dir(tmp_path / "pre_s0", H, IDS, suffix="down")
    X = CB.stack_blocks(tmp_path, [CB.Block("baseline_trinuc"), CB.Block("pre_s0", "down", 2)], IDS)
    assert isinstance(X, np.ndarray) and X.shape == (5, 208)
    np.testing.assert_array_equal(X[:, 192:], H[:, 2, :].astype(np.float64))


def test_stack_wrong_order_raises(tmp_path):
    write_dir(tmp_path / "a", np.zeros((5, 2)), IDS)
    write_dir(tmp_path / "b", np.zeros((5, 3)), IDS[::-1])
    with pytest.raises(ValueError, match="kolejno"):
        CB.stack_blocks(tmp_path, [CB.Block("a"), CB.Block("b")], IDS)


# --- klasa trinukleotydu i AUC wewnątrz klas --------------------------------------------------------------


def test_trinuc_class():
    X = np.zeros((3, 192), dtype=np.uint8)
    X[[0, 1, 2], [5, 191, 0]] = 1
    np.testing.assert_array_equal(CB.trinuc_class(X), [5, 191, 0])
    X[0, 6] = 1
    with pytest.raises(ValueError, match="jedynk"):
        CB.trinuc_class(X)


def naive_within(y, s, g):
    wins = pairs = 0.0
    for grp in np.unique(g):
        m = g == grp
        pos, neg = s[m & (y == 1)], s[m & (y == 0)]
        for a, b in product(pos, neg):
            wins += 1.0 if a > b else 0.5 if a == b else 0.0
            pairs += 1
    return wins / pairs


def test_within_auc_matches_naive():
    rng = np.random.default_rng(3)
    n = 300
    y = (rng.random(n) < 0.3).astype(int)
    g = rng.integers(0, 12, n)
    s = np.round(rng.normal(size=n) + 0.5 * y, 1)  # zaokrąglenie → remisy
    assert CB.within_group_auc(y, s, g)["auc"] == pytest.approx(naive_within(y, s, g))


def test_within_auc_bootstrap_weights_match_expanded():
    rng = np.random.default_rng(4)
    n = 200
    y = (rng.random(n) < 0.3).astype(int)
    g = rng.integers(0, 8, n)
    s = rng.normal(size=n) + y
    idx = rng.integers(0, n, n)  # warianty z powtórzeniami jak w bootstrapie
    got = CB.WithinGroupAUC(y, s, g).compute(idx)["auc"]
    assert got == pytest.approx(naive_within(y[idx], s[idx], g[idx]))


def test_within_auc_constant_per_group_is_half():
    rng = np.random.default_rng(5)
    g = rng.integers(0, 10, 400)
    y = (rng.random(400) < 0.4).astype(int)
    s = g * 0.1  # trinukleotyd: ta sama ocena w całej klasie
    assert CB.within_group_auc(y, s, g)["auc"] == pytest.approx(0.5)


def test_within_groups_split_by_fold():
    g = CB.within_groups([3, 3, 5, 5], [0, 1, 0, 1])
    assert len(set(g.tolist())) == 4
    with pytest.raises(ValueError):
        CB.within_groups([1, 2], [0])


def test_within_auc_skips_single_label_groups():
    y = np.array([1, 0, 1, 0, 0, 0, 1, 1])
    g = np.array([0, 0, 0, 0, 1, 1, 2, 2])
    s = np.array([0.9, 0.1, 0.8, 0.2, 0.5, 0.6, 0.3, 0.4])
    r = CB.within_group_auc(y, s, g)
    assert r["auc"] == 1.0 and r["n_groups_used"] == 1 and r["n_groups_skipped"] == 2 and r["n_pairs"] == 4


# --- przyrost: blok z sygnałem vs blok szumu ----------------------------------------------------------


@pytest.fixture(scope="module")
def two_blocks():
    d = make_probe_data(n=1500, n_genes=250, d=4, signal=0.7, seed=7)
    rng = np.random.default_rng(8)
    extra = rng.normal(size=(1500, 4))
    extra[:, 0] += 0.7 * d["y"]  # sygnał niezależny od pierwszego bloku
    noise = rng.normal(size=(1500, 4))
    cfg = {"probe": {"C_grid": [0.01, 1.0], "inner_folds": 3, "max_iter": 2000},
           "stats": {"n_boot": 300, "n_perm": 100, "boot_seed": 0}}
    run = lambda X: P.run_probe(X, d["y"], d["genes"], d["folds"], cfg=cfg).oof["score"].to_numpy()
    scores = {"A": run(d["X"]), "C_0": run(np.hstack([d["X"], extra])), "N_0": run(np.hstack([d["X"], noise]))}
    return A.boot_auc_matrix(d["y"], scores, d["genes"], n_boot=300, seed=0)


def test_block_with_signal_increases_auc(two_blocks):
    q = A.pair_aggregate(two_blocks, ["C_0"], ["A"])
    assert q["ci_low"] > 0


def test_noise_block_ci_contains_zero(two_blocks):
    q = A.pair_aggregate(two_blocks, ["N_0"], ["A"])
    assert q["ci_low"] <= 0  # szum nie daje przyrostu (może lekko obniżyć AUC)


# --- całość na danych syntetycznych ----------------------------------------------------------------------------


@pytest.fixture(scope="module")
def pipeline(tmp_path_factory):
    root = tmp_path_factory.mktemp("comb")
    n, seeds = 1200, [0, 1]
    d = make_probe_data(n=n, n_genes=220, d=4, seed=11)
    y, ids = d["y"], d["ids"]
    rng = np.random.default_rng(12)
    s_main = pd.DataFrame({"variation_id": ids, "gene": d["genes"], "label": y, "fold": d["folds"]})
    feat, probe_dir = root / "features", root / "results" / "probe"
    probe_dir.mkdir(parents=True)

    cls = rng.integers(0, 24, n)
    cls[y == 1] = rng.integers(0, 12, int((y == 1).sum()))  # klasa trinukleotydu niesie trochę sygnału
    tri = np.zeros((n, 192), dtype=np.uint8)
    tri[np.arange(n), cls] = 1
    write_dir(feat / "baseline_trinuc", tri, ids)
    write_dir(feat / "baseline_kmer", sp.random(n, 50, density=0.1, format="csr", random_state=13), ids)
    for k in seeds:
        H = rng.normal(size=(n, 7, 6)).astype(np.float16)
        H[:, 2, 0] += (0.8 * y).astype(np.float16)  # pre: sygnał ponad klasę trinukleotydu
        write_dir(feat / f"pre_s{k}", H, ids, suffix="down")
        write_dir(feat / f"rand_s{k}", rng.normal(size=(n, 7, 6)).astype(np.float16), ids, suffix="down")
    rule = write_rule(probe_dir / "layer_selection.json")

    cfg = {"probe": {"C_grid": [0.01, 1.0], "inner_folds": 3, "max_iter": 2000},
           "stats": {"n_boot": 200, "n_perm": 100, "boot_seed": 0},
           "combined": {"layer_rule": "x", "out_dir": "x", "seeds": seeds,
                        "sets": {"A": ["baseline_trinuc"], "D0": ["baseline_trinuc", "baseline_kmer"],
                                 "B": ["baseline_trinuc", "rand"], "C": ["baseline_trinuc", "pre"],
                                 "D": ["baseline_trinuc", "baseline_kmer", "pre"]},
                        "existing": {"A": "baseline_trinuc"}, "trinuc_features": "baseline_trinuc",
                        "within_extra": ["baseline_kmer"]}}
    # sondy pojedyncze, które w projekcie liczy 07b
    singles = [("baseline_trinuc", None, None), ("baseline_kmer", None, None)] + \
              [(f"pre_s{k}", "down", 2) for k in seeds] + [(f"rand_s{k}", "down", 1) for k in seeds]
    for src, pool, layer in singles:
        X = P.load_features(feat / src, "S_main", ids, pool=pool, layer=layer)
        r = P.run_probe(X, y, d["genes"], d["folds"], ids=ids, cfg=cfg)
        P.save_oof(r, probe_dir, src, pool, layer)
        P.update_summary(probe_dir / "summary.csv", P.summary_row(r, src, pool, layer))

    out_dir, tables = probe_dir / "combined", root / "results" / "tables"
    logs: list[str] = []
    rep = CB.run_combined(cfg, s_main, feat, probe_dir, out_dir, tables, rule, log=logs.append)
    rep2_logs: list[str] = []
    CB.run_combined(cfg, s_main, feat, probe_dir, out_dir, tables, rule, log=rep2_logs.append)
    return {"rep": rep, "out": out_dir, "tables": tables, "logs2": rep2_logs, "seeds": seeds}


def test_pipeline_files_and_t3(pipeline):
    t3 = pd.read_csv(pipeline["tables"] / "T3_combined.csv")
    assert list(t3["set"]) == ["A", "D0", "B_0", "B_1", "C_0", "C_1", "D_0", "D_1"]
    assert (pipeline["out"] / "combined.json").exists()
    assert (pipeline["out"] / "oof_C_0.parquet").exists()
    assert not (pipeline["out"] / "oof_A.parquet").exists()  # A z istniejącej sondy
    assert t3.set_index("set").loc["C_0", "n_features"] == 198


def test_pipeline_detects_increment(pipeline):
    inc = pipeline["rep"]["incremental"]
    assert inc["Q1"]["ci_low"] > 0 and inc["Q2"]["ci_low"] > 0
    assert "p_holm" in inc["Q1"] and inc["Q3"]["secondary"]


def test_pipeline_within_trinuc(pipeline):
    w = pipeline["rep"]["within_trinuc"]
    assert w["per_method"]["baseline_trinuc"]["auc"] == pytest.approx(0.5, abs=1e-9)
    assert w["mean_pre"] > 0.55
    assert w["pre_minus_rand"]["ci_low"] > 0


def test_pipeline_rerun_skips(pipeline):
    assert sum("pomijam" in line for line in pipeline["logs2"]) == 1 + 3 * len(pipeline["seeds"])
