"""Testy predykcji dla T (OpenSpec `e8-predict-t`, capability `timetest-predictions`)."""

from __future__ import annotations

import copy
import json
import subprocess
import sys

import pandas as pd
import pytest

from test_prereg import make_root
from wyrocznia import prereg as PR
from wyrocznia import timetest as TT
from wyrocznia.utils import REPO_ROOT, load_config, sha256_file

COUNTS = {"n_S_all": 100, "n_S_main": 60, "n_extra": 40, "n_extra_in_T_genes": 40, "n_T": 20,
          "n_shared_variants_S_all_T": 0}


@pytest.fixture
def cfg():
    return copy.deepcopy(load_config(REPO_ROOT / "configs" / "default.yaml"))


def make_tt_root(tmp_path, cfg):
    """Katalog z prerejestracją i wierszami `site` w summary.csv."""
    root = make_root(tmp_path)
    f = root / "results/probe/summary.csv"
    s = pd.read_csv(f)
    rows = []
    for k in range(3):
        rows.append({"features": f"pre_s{k}", "pool": "site", "layer": 2.0, "C_per_fold": "1 0.001 0.001 0.01 0.001"})
        rows.append({"features": f"rand_s{k}", "pool": "site", "layer": 2.0, "C_per_fold": "0.1 0.1 1 1 0.01"})
    pd.concat([s, pd.DataFrame(rows)]).to_csv(f, index=False)
    PR.run(cfg, root, today="2026-11-24")
    return root


def test_params_default_and_missing(cfg):
    p = TT.timetest_params(cfg)
    assert p["rehearsal"]["tolerance"] == 0.010 and p["sensitivity"]["varsplit"]["methods"][0] == "main"
    c = copy.deepcopy(cfg)
    del c["timetest"]["errors"]
    with pytest.raises(KeyError, match="errors"):
        TT.timetest_params(c)
    c = copy.deepcopy(cfg)
    del c["timetest"]["sensitivity"]["stars"]
    with pytest.raises(KeyError, match="stars"):
        TT.timetest_params(c)
    cfg["timetest"]["rehearsal"]["tolerance"] = 0.5
    with pytest.raises(ValueError, match="próg"):
        TT.timetest_params(cfg)


def test_site_C_rule(tmp_path, cfg):
    s = pd.read_csv(make_tt_root(tmp_path, cfg) / "results/probe/summary.csv")
    r = TT.site_C(s, "pre", [0, 1, 2], "site", 2)
    assert r["C"] == 0.001 and r["n_votes"] == 15 and r["C_votes"]["0.001"] == 9
    assert TT.site_C(s, "rand", [0, 1, 2], "site", 2)["C"] == 0.1            # remis 0.1 / 1 → mniejsze
    with pytest.raises(ValueError):
        TT.site_C(s, "pre", [0, 1, 2], "site", 5)


def test_addendum_has_no_hypotheses_and_pins_prereg(tmp_path, cfg):
    root = make_tt_root(tmp_path, cfg)
    d = TT.build_addendum(cfg, root, today="2026-11-24", counts=COUNTS)
    assert d["hypotheses"] == [] and "nie dodaje" in d["statement"]
    assert d["prereg"]["sha256"] == sha256_file(root / "results/prereg.json")
    s = d["sensitivity"]
    assert s["site"]["layer"] == 2 and s["site"]["models"]["pre"]["C"] == 0.001
    assert s["stars"]["extra_predictions"] is False and s["stars"]["min_stars"] == 2
    assert list(s["varsplit"]["methods"]) == ["main", "rand_same", "trinuc", "kmer"]
    assert s["varsplit"]["methods"]["main"]["C"] == 1.0 and s["varsplit"]["methods"]["kmer"]["C"] == 1e-05
    assert d["rehearsal"]["tolerance"] == 0.010
    text = TT.render_addendum(d)
    for x in d["errors"] + d["observations"] + d["post_unblinding"] + d["scores"]:
        assert x in text
    json.dumps(d)


def test_addendum_rejects_hypotheses_and_bad_inputs(tmp_path, cfg):
    root = make_tt_root(tmp_path, cfg)
    d = TT.build_addendum(cfg, root, counts=COUNTS)
    bad = copy.deepcopy(d)
    bad["hypotheses"] = [{"id": "W5"}]
    with pytest.raises(ValueError, match="hipotez"):
        TT.validate_addendum(bad)
    with pytest.raises(ValueError, match="wspólne warianty"):
        TT.build_addendum(cfg, root, counts={**COUNTS, "n_shared_variants_S_all_T": 1})
    c = copy.deepcopy(cfg)
    c["timetest"]["sensitivity"]["varsplit"]["methods"] = ["main", "llr"]      # metoda bez sondy
    with pytest.raises(ValueError, match="llr"):
        TT.build_addendum(c, root, counts=COUNTS)


def test_addendum_requires_prereg(tmp_path, cfg):
    with pytest.raises(FileNotFoundError, match="prerejestracji"):
        TT.build_addendum(cfg, make_root(tmp_path), counts=COUNTS)


def test_run_addendum_writes_once(tmp_path, cfg):
    root = make_tt_root(tmp_path, cfg)
    prereg_before = (root / "results/prereg.json").read_bytes()
    before = sorted(p for p in root.rglob("*") if p.is_file())
    TT.run_addendum(cfg, root, dry_run=True, counts=COUNTS)
    assert sorted(p for p in root.rglob("*") if p.is_file()) == before        # podgląd niczego nie tworzy
    d, _ = TT.run_addendum(cfg, root, counts=COUNTS)
    jp = root / cfg["timetest"]["addendum_json"]
    saved = jp.read_text()
    assert (root / cfg["timetest"]["addendum_md"]).exists()
    with pytest.raises(FileExistsError):
        TT.run_addendum(cfg, root, counts=COUNTS)
    assert jp.read_text() == saved
    assert (root / "results/prereg.json").read_bytes() == prereg_before       # prerejestracja nietknięta
    assert TT.check_addendum(d, root) == []


def test_check_addendum_detects_changed_prereg(tmp_path, cfg):
    root = make_tt_root(tmp_path, cfg)
    d, _ = TT.run_addendum(cfg, root, counts=COUNTS)
    f = root / "results/prereg.json"
    f.write_text(f.read_text().replace('"C": 1.0', '"C": 0.1', 1))
    assert any("prereg.json" in x for x in TT.check_addendum(d, root))


def test_file_matches_tag_real_repo():
    assert TT.file_matches_tag("results/prereg.json", "prereg") is True
    with pytest.raises(RuntimeError, match="brak"):
        TT.file_matches_tag("results/prereg.json", "nie-ma-takiego-taga")


def test_set_counts_real_data():
    processed = REPO_ROOT / "data" / "processed"
    if not (processed / "S_all.parquet").exists():
        pytest.skip("brak danych")
    c = TT.set_counts(processed)
    assert c["n_S_all"] == c["n_S_main"] + c["n_extra"] and c["n_shared_variants_S_all_T"] == 0


def test_script_addendum_dry_run():
    jp = REPO_ROOT / "results" / "prereg_addendum.json"
    before = jp.read_text() if jp.exists() else None
    r = subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / "08_predict_timetest.py"), "--stage", "addendum",
                        "--dry-run"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "Aneks nr 1" in r.stdout and "podgląd" in r.stdout
    assert (jp.read_text() if jp.exists() else None) == before


def test_committed_addendum_is_consistent():
    """Strażnik: zapisany aneks nie ma hipotez i wskazuje niezmienioną prerejestrację."""
    jp = REPO_ROOT / "results" / "prereg_addendum.json"
    if not jp.exists():
        pytest.skip("aneks jeszcze nie zapisany")
    d = json.loads(jp.read_text())
    assert d["hypotheses"] == [] and TT.check_addendum(d, REPO_ROOT) == []


# ================================================================ cechy, sondy końcowe, predykcje

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402

from synthetic import make_probe_data  # noqa: E402
from wyrocznia import absread as R  # noqa: E402
from wyrocznia import probe as P  # noqa: E402

D, A3 = 6, ["ref_0", "ref_p1", "alt_0", "alt_p1"]
RULE = {"pre": ("down", 2), "rand": ("down", 1)}
PREREG = {"seeds": [0, 1, 2], "layer": 2, "primary": "main", "methods": {
    "main": {"probe": True, "source": "summary", "model": "pre", "layer": 2, "pooling": "down", "C": 1.0},
    "rand_same": {"probe": True, "source": "summary", "model": "rand", "layer": 2, "pooling": "down", "C": 0.1},
    "rand_own": {"probe": True, "source": "summary", "model": "rand", "layer": 1, "pooling": "down", "C": 0.01},
    "trinuc": {"probe": True, "source": "summary", "features": "baseline_trinuc", "C": 1.0},
    "kmer": {"probe": True, "source": "summary", "features": "baseline_kmer", "C": 0.01},
    "llr": {"probe": False, "source": "none"},
    "comb_pre": {"probe": True, "source": "combined", "set": "C", "C": 0.01},
    "comb_rand": {"probe": True, "source": "combined", "set": "B", "C": 0.1},
    "abs_pre": {"probe": True, "source": "abs", "model": "pre", "blocks": A3, "C": 0.1},
    "abs_rand": {"probe": True, "source": "abs", "model": "rand", "blocks": A3, "C": 1.0},
    "abs_tri_pre": {"probe": True, "source": "abs", "model": "pre", "blocks": ["trinuc", *A3], "C": 0.01}}}
ADD = {"sensitivity": {"site": {"pooling": "site", "layer": 2, "models": {"pre": {"C": 0.001}, "rand": {"C": 0.1}}},
                       "varsplit": {"methods": {"main": {"C": 1.0}, "rand_same": {"C": 0.1}, "trinuc": {"C": 1.0},
                                                "kmer": {"C": 0.01}}}}}


def make_world(tmp_path, n_s=300, n_t=60, n_x=90):
    """Sztuczne zbiory S_main / T / X i komplet plików cech w układzie `features/`."""
    rng = np.random.default_rng(0)
    d = make_probe_data(n=n_s, n_genes=40, d=D, signal=1.0)
    s = pd.DataFrame({"variation_id": np.arange(n_s), "gene": [f"g{g}" for g in d["genes"]], "label": d["y"],
                      "fold": d["folds"]})
    t = pd.DataFrame({"variation_id": 10_000 + np.arange(n_t), "gene": [f"t{i % 9}" for i in range(n_t)]})
    x = pd.DataFrame({"variation_id": 20_000 + np.arange(n_x), "gene": [f"t{i % 9}" for i in range(n_x)],
                      "label": rng.integers(0, 2, n_x)})
    tables, feat = {"S_main": s, "T": t, "X": x}, tmp_path / "features"
    for name, tab in tables.items():
        n, ids = len(tab), tab["variation_id"].to_numpy()
        y = tab["label"].to_numpy() if "label" in tab else np.zeros(n)
        for b in ("baseline_trinuc", "baseline_kmer"):
            (feat / b).mkdir(parents=True, exist_ok=True)
            np.save(feat / b / f"{name}_ids.npy", ids)
        tri = np.zeros((n, 192), dtype=np.uint8)
        tri[np.arange(n), rng.integers(0, 192, n)] = 1
        np.save(feat / "baseline_trinuc" / f"{name}.npy", tri)
        sp.save_npz(feat / "baseline_kmer" / f"{name}.npz", sp.random(n, 30, density=0.3, random_state=1, format="csr"))
        for m in ("pre", "rand"):
            for k in range(3):
                fd = feat / f"{m}_s{k}"
                fd.mkdir(parents=True, exist_ok=True)
                base = rng.normal(size=(n, 7, D)) + (y[:, None, None] if m == "pre" else 0) * 0.8
                if name == "X":
                    np.save(TT.extra_block_path(fd, "X", "down", 2), base[:, 2].astype(np.float16))
                    np.save(fd / "X_ids.npy", ids)
                    continue
                np.save(fd / f"{name}_down.npy", base.astype(np.float16))
                np.save(fd / f"{name}_site.npy", (base + rng.normal(size=base.shape)).astype(np.float16))
                np.save(fd / f"{name}_llr.npy", rng.normal(size=(n, 2)).astype(np.float32))
                np.save(fd / f"{name}_ids.npy", ids)
                R.save_abs(fd, {"ref": rng.normal(size=(n, 3, D)), "alt": rng.normal(size=(n, 3, D))}, ids, {}, name)
    return tables, feat


@pytest.fixture
def specs():
    return TT.probe_specs(PREREG, ADD)


def test_absread_set_name(tmp_path):
    ids = np.arange(5)
    R.save_abs(tmp_path, {"ref": np.ones((5, 3, 4)), "alt": np.zeros((5, 3, 4))}, ids, {"a": 1}, "T")
    assert R.abs_done(tmp_path, "T") and not R.abs_done(tmp_path)          # S_main osobno
    assert (tmp_path / "T_abs_ref.npy").exists()
    assert R.load_block(tmp_path, "ref_0", ids, [-1, 0, 1], "T").shape == (5, 4)
    with pytest.raises(ValueError, match="zbiorze T"):
        R.load_block(tmp_path, "ref_0", ids[::-1], [-1, 0, 1], "T")


def test_extra_table():
    s_all = pd.DataFrame({"variation_id": [5, 1, 9, 3, 7], "gene": list("abcde")})
    s_main = pd.DataFrame({"variation_id": [1, 3]})
    x = TT.extra_table(s_all, s_main)
    assert x["variation_id"].tolist() == [5, 9, 7] and len(x) + len(s_main) == len(s_all)
    with pytest.raises(ValueError, match="podzbiorem"):
        TT.extra_table(s_all, pd.DataFrame({"variation_id": [1, 99]}))


def test_real_extra_set_is_in_T_genes_without_T_variants():
    processed = REPO_ROOT / "data" / "processed"
    if not (processed / "S_all.parquet").exists():
        pytest.skip("brak danych")
    tab = TT.load_tables(processed)
    assert not set(tab["X"]["variation_id"]) & set(tab["S_main"]["variation_id"])
    assert not set(tab["X"]["variation_id"]) & set(tab["T"]["variation_id"])
    assert "label" not in tab["T"].columns
    TT.assert_no_leak(tab["S_main"], tab["T"], True, "test")


def test_assert_no_leak():
    tr = pd.DataFrame({"variation_id": [1, 2], "gene": ["a", "b"]})
    te = pd.DataFrame({"variation_id": [3, 4], "gene": ["c", "d"]})
    TT.assert_no_leak(tr, te, True, "ok")
    with pytest.raises(ValueError, match="wspólnych wariantów"):
        TT.assert_no_leak(tr, te.assign(variation_id=[2, 4]), False, "x")
    with pytest.raises(ValueError, match="wspólnych genów"):
        TT.assert_no_leak(tr, te.assign(gene=["a", "d"]), True, "x")
    TT.assert_no_leak(tr, te.assign(gene=["a", "d"]), False, "podział wariantowy dopuszcza geny")
    with pytest.raises(ValueError, match="etykiety"):
        TT.assert_no_leak(tr, te.assign(label=[0, 1]), True, "x")


def test_probe_specs(specs):
    names = [s["name"] for s in specs]
    assert len(specs) == 16 and "llr" not in names
    assert names[-4:] == ["sens_varsplit_main", "sens_varsplit_rand_same", "sens_varsplit_trinuc", "sens_varsplit_kmer"]
    by = {s["name"]: s for s in specs}
    assert by["sens_site_pre"]["C"] == 0.001 and by["sens_site_pre"]["pool"] == "site" and by["sens_site_pre"]["layer"] == 2
    assert by["sens_varsplit_main"]["train"] == "S_all" and by["sens_varsplit_main"]["C"] == by["main"]["C"]
    assert by["trinuc"]["seeds"] == [None] and by["abs_pre"]["seeds"] == [0, 1, 2]
    bad = copy.deepcopy(ADD)
    bad["sensitivity"]["varsplit"]["methods"]["main"]["C"] = 0.5
    with pytest.raises(ValueError, match="C w aneksie"):
        TT.probe_specs(PREREG, bad)


def test_method_matrix_shapes_and_ids(tmp_path, cfg, specs):
    tables, feat = make_world(tmp_path)
    want = {"main": D, "rand_own": D, "trinuc": 192, "kmer": 30, "comb_pre": 192 + D, "comb_rand": 192 + D,
            "abs_pre": 4 * D, "abs_tri_pre": 192 + 4 * D, "sens_site_pre": D}
    by = {s["name"]: s for s in specs}
    for name, d in want.items():
        for set_name in ("S_main", "T"):
            ids = tables[set_name]["variation_id"].to_numpy()
            X = TT.method_matrix(by[name], by[name]["seeds"][0], set_name, ids, feat, cfg, RULE, "X")
            assert X.shape == (len(ids), d), name
    xi = tables["X"]["variation_id"].to_numpy()
    assert TT.method_matrix(by["main"], 0, "X", xi, feat, cfg, RULE, "X").shape == (len(xi), D)
    assert TT.method_matrix(by["kmer"], None, "X", xi, feat, cfg, RULE, "X").shape == (len(xi), 30)
    ti = tables["T"]["variation_id"].to_numpy()
    for name in ("main", "comb_pre", "abs_pre", "trinuc"):
        with pytest.raises(ValueError, match="kolejność"):
            TT.method_matrix(by[name], by[name]["seeds"][0], "T", ti[::-1], feat, cfg, RULE, "X")
    with pytest.raises(ValueError, match="abs_pre"):
        TT.method_matrix(by["abs_pre"], 0, "T", ti[::-1], feat, cfg, RULE, "X")
    with pytest.raises(ValueError, match="kolejność"):
        TT.method_matrix(by["main"], 0, "X", xi[::-1], feat, cfg, RULE, "X")


def test_fit_final_matches_cv_fold_and_coefs(cfg):
    d = make_probe_data(n=600, n_genes=80, d=5, signal=1.0)
    X16 = d["X"].astype(np.float16)
    res = P.run_probe(X16, d["y"], d["genes"], d["folds"], ids=d["ids"], C=0.1, cfg=cfg)
    te = d["folds"] == 0
    model, _ = TT.fit_final(X16[~te], d["y"][~te], 0.1, cfg["probe"]["max_iter"])
    np.testing.assert_allclose(TT.proba(model, X16[te]), res.oof["score"].to_numpy()[te], rtol=0, atol=1e-12)
    co = TT.export_coefs(model)
    np.testing.assert_allclose(TT.score_from_coefs(co, X16[te]), TT.proba(model, X16[te]), atol=1e-12)
    score, _ = TT.rehearse(X16, d["y"], d["folds"], 0.1, cfg["probe"]["max_iter"])
    np.testing.assert_allclose(score, res.oof["score"].to_numpy(), atol=1e-12)
    with pytest.raises(ValueError, match="obie klasy"):
        TT.fit_final(X16[:10], np.zeros(10), 0.1, 100)
    with pytest.raises(ValueError, match="wierszy"):
        TT.fit_final(X16[:10], d["y"][:9], 0.1, 100)


def test_final_probe_sparse_coefs():
    rng = np.random.default_rng(0)
    X = sp.random(200, 20, density=0.3, random_state=0, format="csr")
    y = rng.integers(0, 2, 200)
    model, _ = TT.fit_final(X, y, 0.1, 500)
    co = TT.export_coefs(model)
    assert co["mean"].size == 0
    np.testing.assert_allclose(TT.score_from_coefs(co, X), TT.proba(model, X), atol=1e-12)
    assert sp.issparse(TT.vstack(X, X)) and TT.vstack(X, X).shape == (400, 20)
    assert TT.vstack(np.ones((2, 3)), np.zeros((1, 3))).shape == (3, 3)


def test_rehearsal_verdict():
    ok = TT.rehearsal_verdict([{"name": "a", "auc_rehearsal": 0.605, "auc_cv": 0.600}], 0.010)
    assert ok["passed"] and ok["methods"][0]["ok"]
    bad = TT.rehearsal_verdict([{"name": "a", "auc_rehearsal": 0.60, "auc_cv": 0.60},
                                {"name": "b", "auc_rehearsal": 0.58, "auc_cv": 0.60}], 0.010)
    assert not bad["passed"] and [r["ok"] for r in bad["methods"]] == [True, False]
    assert not TT.rehearsal_verdict([], 0.010)["passed"]


def test_predict_all_content(tmp_path, cfg, specs):
    tables, feat = make_world(tmp_path)
    df, coefs, obs = TT.predict_all(specs, tables, feat, cfg, RULE, "X", "llr", [0, 1, 2])
    assert set(TT.expected_columns(specs, "llr", [0, 1, 2])) == set(df.columns)
    assert df["variation_id"].tolist() == tables["T"]["variation_id"].tolist() and not df.isna().any().any()
    np.testing.assert_allclose(df["score_main"], df[[f"score_main_s{k}" for k in range(3)]].mean(axis=1))
    assert (df["pred_main"] == (df["score_main"] >= 0.5)).all() and "pred_llr" not in df.columns
    llr = np.mean([-np.load(feat / f"pre_s{k}" / "T_llr.npy")[:, 1] for k in range(3)], axis=0)
    np.testing.assert_allclose(df["score_llr"], llr, atol=1e-6)   # plik LLR jest float32
    assert len(coefs) == 12 * 3 + 2 * 2 and obs["methods"]["main"]["mean_score_T"] > 0
    # wynik odtworzony z zapisanych współczynników
    ti = tables["T"]["variation_id"].to_numpy()
    by = {s["name"]: s for s in specs}
    for name, seed, tag in (("abs_pre", 1, "abs_pre_s1"), ("kmer", None, "kmer"), ("sens_varsplit_main", 0, "sens_varsplit_main_s0")):
        X = TT.method_matrix(by[name], seed, "T", ti, feat, cfg, RULE, "X")
        col = f"score_{tag}"
        np.testing.assert_allclose(TT.score_from_coefs(coefs[tag], X), df[col], atol=1e-12)
    # podział wariantowy naprawdę uczy na większym zbiorze
    assert not np.allclose(df["score_sens_varsplit_main"], df["score_main"])
    # powtarzalność: drugie wyliczenie daje ten sam plik
    df2, _, _ = TT.predict_all(specs, tables, feat, cfg, RULE, "X", "llr", [0, 1, 2])
    a, b = tmp_path / "a.parquet", tmp_path / "b.parquet"
    df.to_parquet(a, index=False)
    df2.to_parquet(b, index=False)
    assert sha256_file(a) == sha256_file(b)


def test_predict_all_stops_on_leak_and_bad_order(tmp_path, cfg, specs):
    tables, feat = make_world(tmp_path)
    leak = dict(tables, T=tables["T"].assign(gene=tables["S_main"]["gene"].iloc[0]))
    with pytest.raises(ValueError, match="wspólnych genów"):
        TT.predict_all(specs, leak, feat, cfg, RULE, "X", "llr", [0, 1, 2])
    leak = dict(tables, X=tables["X"].assign(variation_id=tables["T"]["variation_id"].iloc[0]))
    with pytest.raises(ValueError, match="wspólnych wariantów"):
        TT.predict_all(specs, leak, feat, cfg, RULE, "X", "llr", [0, 1, 2])
    np.save(feat / "pre_s0" / "T_ids.npy", tables["T"]["variation_id"].to_numpy()[::-1])
    with pytest.raises(ValueError, match="main"):
        TT.predict_all(specs, tables, feat, cfg, RULE, "X", "llr", [0, 1, 2])


def test_check_scores():
    TT.check_scores("a", np.array([0.2, 0.9]))
    with pytest.raises(ValueError, match="puste"):
        TT.check_scores("a", np.array([0.2, np.nan]))
    with pytest.raises(ValueError, match=r"\(0, 1\)"):
        TT.check_scores("a", np.array([0.2, 1.0]))
    TT.check_scores("llr", np.array([-3.0, 2.0]), probe=False)


def test_gate(tmp_path, cfg):
    root = make_tt_root(tmp_path, cfg)
    with pytest.raises(FileNotFoundError, match="aneksu"):
        TT.gate(cfg, root, check_tags=False)
    TT.run_addendum(cfg, root, counts=COUNTS)
    with pytest.raises(FileNotFoundError, match="próby generalnej"):
        TT.gate(cfg, root, check_tags=False)
    out = root / cfg["timetest"]["out_dir"]
    out.mkdir(parents=True)
    (out / "rehearsal.json").write_text(json.dumps({"passed": False}))
    with pytest.raises(ValueError, match="niezaliczona"):
        TT.gate(cfg, root, check_tags=False)
    (out / "rehearsal.json").write_text(json.dumps({"passed": True}))
    prereg, addendum, reh = TT.gate(cfg, root, check_tags=False)
    assert prereg["layer"] == 2 and addendum["hypotheses"] == [] and reh["passed"]
    f = root / "results/prereg.json"
    f.write_text(f.read_text() + " ")
    with pytest.raises(ValueError, match="aneks niezgodny"):
        TT.gate(cfg, root, check_tags=False)


def test_manifest_and_models(tmp_path):
    out = tmp_path / "results" / "timetest"
    out.mkdir(parents=True)
    pred = out / "predictions.parquet"
    pd.DataFrame({"variation_id": [1, 2], "score_main": [0.1, 0.9]}).to_parquet(pred, index=False)
    src = tmp_path / "f.npy"
    np.save(src, np.arange(3))
    m = TT.write_manifest(out, pred, {"f.npy": src}, [{"name": "main", "C": 1.0}], {"n": 2}, root=tmp_path)
    assert m["inputs"]["f.npy"] == sha256_file(src) and TT.check_manifest(m, tmp_path) == []
    pd.DataFrame({"variation_id": [1, 2], "score_main": [0.1, 0.8]}).to_parquet(pred, index=False)
    assert "SHA-256" in TT.check_manifest(m, tmp_path)[0]
    co = {"mean": np.zeros(2), "scale": np.ones(2), "coef": np.array([1.0, -1.0]), "intercept": np.array([0.5])}
    TT.save_models({"main_s0": co}, out / "models")
    back = TT.load_model_coefs(out / "models" / "main_s0.npz")
    assert all(np.array_equal(back[k], co[k]) for k in co)


def test_trinuc_shift(tmp_path):
    tables, feat = make_world(tmp_path)
    r = TT.trinuc_shift(feat, "baseline_trinuc", tables["S_main"]["variation_id"].to_numpy(),
                        tables["T"]["variation_id"].to_numpy())
    assert 0.0 <= r["total_variation"] <= 1.0


def test_committed_predictions_are_consistent():
    """Strażnik: zapisane predykcje zgadzają się z manifestem i nie niosą etykiet."""
    out = REPO_ROOT / "results" / "timetest"
    if not (out / "predictions.parquet").exists():
        pytest.skip("predykcje jeszcze nie zapisane")
    m = json.loads((out / "manifest.json").read_text())
    assert TT.check_manifest(m, REPO_ROOT) == []
    df = pd.read_parquet(out / "predictions.parquet")
    assert not df.isna().any().any() and not any("label" in c or "stars" in c for c in df.columns)
    t = pd.read_parquet(REPO_ROOT / "data" / "processed" / "T_ids.parquet")
    assert df["variation_id"].tolist() == t["variation_id"].tolist()
