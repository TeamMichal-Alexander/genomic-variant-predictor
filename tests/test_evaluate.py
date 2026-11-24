"""Testy ewaluacji na T (OpenSpec `e9-evaluate-t`, capability `timetest-evaluation`)."""

from __future__ import annotations

import copy
import json
import subprocess

import numpy as np
import pandas as pd
import pytest

from synthetic import make_variant_scores
from wyrocznia import analysis as A
from wyrocznia import evaluate as EV
from wyrocznia import metrics as M
from wyrocznia import plots as PL
from wyrocznia.utils import REPO_ROOT, load_config, sha256_file

ST = {"n_boot": 200, "n_perm": 500, "seed": 0}
SEEDS = [0, 1, 2]
METHODS = {m: {"label": m, "probe": m != "llr"} for m in
           ("main", "rand_same", "rand_own", "trinuc", "kmer", "llr", "comb_pre", "comb_rand", "abs_pre", "abs_rand",
            "abs_tri_pre")}
PREREG = {"alpha": 0.05, "primary": "main", "seeds": SEEDS, "methods": METHODS,
          "comparator_ids": ["rand_same", "trinuc", "kmer", "llr"], "extra_comparator_ids": ["rand_own"],
          "hypotheses": [
              {"id": "H3", "role": "confirmatory", "statement": "s", "method": "main", "comparator": "chance", "direction": "greater"},
              {"id": "H1-T", "role": "confirmatory", "statement": "s", "method": "main", "comparator": "rand_same", "direction": "greater"},
              {"id": "W1", "role": "secondary", "statement": "s", "method": "abs_pre", "comparator": "trinuc", "direction": "greater"},
              {"id": "W2", "role": "secondary", "statement": "s", "method": "abs_pre", "comparator": "abs_rand", "direction": "greater"},
              {"id": "W3", "role": "secondary", "statement": "s", "method": "comb_pre", "comparator": "comb_rand", "direction": "greater"},
              {"id": "W4", "role": "secondary", "statement": "s", "method": "llr", "comparator": "chance", "direction": "less"}]}
ADD = {"sensitivity": {"site": {"models": {"pre": {}, "rand": {}}}, "stars": {"min_stars": 2},
                       "varsplit": {"caveat": "c", "methods": {"main": {}, "rand_same": {}, "trinuc": {}, "kmer": {}}}}}
SIGNAL = {"main": 0.6, "rand_same": 0.2, "rand_own": 0.2, "trinuc": 0.8, "kmer": 0.8, "comb_pre": 1.0, "comb_rand": 0.7,
          "abs_pre": 1.4, "abs_rand": 0.5, "abs_tri_pre": 1.5, "sens_site_pre": 0.4, "sens_site_rand": 0.2,
          "sens_varsplit_main": 1.0, "sens_varsplit_rand_same": 0.4, "sens_varsplit_trinuc": 0.9, "sens_varsplit_kmer": 0.9}
NO_SEEDS = {"trinuc", "kmer", "sens_varsplit_trinuc", "sens_varsplit_kmer"}


def make_pred(n=1500, n_genes=200, seed=0, signal=SIGNAL, llr_signal=-0.5):
    """Sztuczny plik predykcji o tych samych kolumnach co prawdziwy + etykiety, gwiazdki, klasy trinukleotydu."""
    y, _, genes = make_variant_scores(n=n, n_genes=n_genes, seed=seed)
    rng = np.random.default_rng(seed + 1)
    sig = lambda s: 1 / (1 + np.exp(-(rng.normal(size=n) + s * y)))
    cols = {}
    for m, s in signal.items():
        seeds = [None] if m in NO_SEEDS else SEEDS
        per = [sig(s) for _ in seeds]
        for k, v in zip(seeds, per):
            if k is not None:
                cols[f"score_{m}_s{k}"] = v
        cols[f"score_{m}"] = np.mean(per, axis=0)
        cols[f"pred_{m}"] = (cols[f"score_{m}"] >= 0.5).astype(np.int8)
    per = [rng.normal(size=n) + llr_signal * y for _ in SEEDS]
    for k, v in zip(SEEDS, per):
        cols[f"score_llr_s{k}"] = v
    cols["score_llr"] = np.mean(per, axis=0)
    pred = pd.DataFrame({"variation_id": np.arange(n) + 100, "gene": [f"g{g}" for g in genes], **cols})
    return pred, y.astype(np.int64), rng.integers(1, 4, n), rng.integers(0, 12, n)


@pytest.fixture(scope="module")
def world():
    pred, y, stars, tri = make_pred()
    res, dist = EV.evaluate(pred, y, stars, tri, PREREG, ADD, ST, extra_pairs=[["abs_tri_pre", "trinuc"]])
    return pred, y, stars, tri, res, dist


def test_params():
    cfg = load_config(REPO_ROOT / "configs" / "default.yaml")
    assert EV.eval_params(cfg)["table"] == "T7_timetest.csv"
    c = copy.deepcopy(cfg)
    del c["evaluate"]["manifest"]
    with pytest.raises(KeyError, match="manifest"):
        EV.eval_params(c)


def test_permutation_default_unchanged_and_dist():
    y, s, _ = make_variant_scores(n=400, n_genes=50, seed=1)
    a = M.permutation_test(y, s, 200, 0)
    b = M.permutation_test(y, s, 200, 0, return_dist=True)
    assert set(a) == {"auc", "p", "n_perm", "seed"} and a["p"] == b["p"] and a["auc"] == b["auc"]
    assert b["perm_aucs"].shape == (200,) and abs(b["perm_aucs"].mean() - 0.5) < 0.02


def test_method_metrics(world):
    pred, y, *_ , res, _ = world
    m = res["methods"]["main"]
    assert m["ci_low"] < m["auc"] < m["ci_high"] and m["macro_f1"] is not None and len(m["confusion"]) == 2
    assert len(m["per_seed_auc"]) == 3
    assert m["seed_summary"]["mean"] == pytest.approx(np.mean(m["per_seed_auc"]))
    assert m["per_seed_auc"][0] == pytest.approx(M.auc(y, pred["score_main_s0"].to_numpy()))
    llr = res["methods"]["llr"]
    assert llr["macro_f1"] is None and llr["confusion"] is None and llr["auc"] < 0.5      # metoda bez progu
    assert "per_seed_auc" not in res["methods"]["trinuc"]


def test_missing_method_column(world):
    pred, y, stars, tri, *_ = world
    with pytest.raises(KeyError, match="score_kmer"):
        EV.evaluate(pred.drop(columns=["score_kmer"]), y, stars, tri, PREREG, ADD, ST)
    with pytest.raises(ValueError, match="długości"):
        EV.evaluate(pred, y[:-1], stars, tri, PREREG, ADD, ST)


def test_hypotheses_verdicts(world):
    *_, res, dist = world
    h = {x["id"]: x for x in res["hypotheses"]}
    assert all(h[k]["confirmed"] for k in ("H3", "H1-T", "W1", "W2", "W3", "W4"))
    assert h["H3"]["test"] == "permutation" and "p_holm" not in h["H3"] and "p_holm" not in h["H1-T"]
    assert h["W4"]["auc"] < 0.5 and h["W4"]["p"] < 0.01                # ogon dolny: małe p, nie ≈ 1
    assert dist is not None and len(dist) == ST["n_perm"]
    sec = [x for x in res["hypotheses"] if x["role"] == "secondary"]
    assert [x["p_holm"] for x in sec] == pytest.approx(A.holm([x["p_used"] for x in sec]))
    for x in sec:                                                        # p = 0 → dolna granica przed Holmem
        assert x["p_used"] >= x["p_floor"] > 0 and x["p_is_floor"] == (x["p"] == 0)
        assert x["p_holm"] >= x["p_used"]


def test_lower_tail_wrong_direction_is_not_confirmed():
    pred, y, stars, tri = make_pred(llr_signal=+0.5)                      # −LLR powyżej 0,5: W4 nie zachodzi
    res, _ = EV.evaluate(pred, y, stars, tri, PREREG, ADD, ST)
    w4 = next(x for x in res["hypotheses"] if x["id"] == "W4")
    assert w4["auc"] > 0.5 and w4["p"] > 0.9 and not w4["confirmed"] and not w4["direction_ok"]


def test_opposite_direction_pair():
    sig = dict(SIGNAL, main=0.1, rand_same=0.9)                           # „rand” lepszy niż metoda główna
    pred, y, stars, tri = make_pred(signal=sig)
    res, _ = EV.evaluate(pred, y, stars, tri, PREREG, ADD, ST)
    h1 = next(x for x in res["hypotheses"] if x["id"] == "H1-T")
    assert h1["delta"] < 0 and h1["verdict"] == "niepotwierdzona (kierunek przeciwny)" and not h1["confirmed"]


def test_null_signal_not_confirmed():
    pred, y, stars, tri = make_pred(signal={k: 0.0 for k in SIGNAL}, llr_signal=0.0)
    res, _ = EV.evaluate(pred, y, stars, tri, PREREG, ADD, ST)
    assert sum(x["confirmed"] for x in res["hypotheses"]) <= 1           # poziom istotności 0,05


def test_ci_disagreement_flag(monkeypatch):
    y = np.array([0, 1] * 50)
    genes = np.arange(100)
    monkeypatch.setattr(M, "permutation_test", lambda *a, **k: {"auc": 0.52, "p": 0.01, "perm_aucs": np.full(5, 0.5)})
    monkeypatch.setattr(M, "bootstrap_auc", lambda *a, **k: {"ci_low": 0.48, "ci_high": 0.56, "n_skipped": 0})
    monkeypatch.setattr(M, "auc", lambda *a, **k: 0.52)
    pred = pd.DataFrame({"gene": genes, "score_main": np.linspace(0, 1, 100)})
    pr = {"alpha": 0.05, "primary": "main", "hypotheses": [PREREG["hypotheses"][0]]}
    hyps, _ = EV.run_hypotheses(pred, y, genes, pr, ST)
    assert hyps[0]["confirmed"] and hyps[0]["ci_disagrees"] is True       # werdykt wg testu, flaga rozbieżności


def test_verdict_rule():
    assert EV._verdict(True, 0.01, 0.05) == "potwierdzona"
    assert EV._verdict(True, 0.20, 0.05) == "niepotwierdzona"
    assert EV._verdict(False, 0.01, 0.05) == "niepotwierdzona (kierunek przeciwny)"


def test_descriptive_and_sensitivity(world):
    pred, y, stars, tri, res, _ = world
    d, s = res["descriptive"], res["sensitivity"]
    pairs = [(c["a"], c["b"]) for c in d["comparisons"]]
    assert pairs == [("main", "rand_same"), ("main", "trinuc"), ("main", "kmer"), ("main", "llr"),
                     ("main", "rand_own"), ("abs_tri_pre", "trinuc")]
    assert all("verdict" not in c and "confirmed" not in c for c in d["comparisons"])
    wg = d["within_gene"]["main"]
    both = sum(1 for g in set(pred["gene"]) if len(set(y[(pred["gene"] == g).to_numpy()])) == 2)
    assert wg["n_groups_both_classes"] == both and 0 < d["within_trinuc"]["main"]["n_groups_both_classes"] <= 12
    assert d["counts"]["VUS_to_B"] + d["counts"]["VUS_to_P"] == len(y)
    assert s["stars"]["n"] == int((stars >= 2).sum()) and s["stars"]["methods"]["main"]["n"] == s["stars"]["n"]
    assert set(s["site"]["methods"]) == {"sens_site_pre", "sens_site_rand"} and s["site"]["pre_minus_rand"]["delta"] > 0
    assert [(c["a"], c["b"]) for c in s["site"]["vs_down"]] == [("sens_site_pre", "main"), ("sens_site_rand", "rand_same")]
    assert len(s["varsplit"]["vs_gene_split"]) == 4 and "main_minus_trinuc" in s["varsplit"]
    for part in (d, s["site"], s["stars"], s["varsplit"]):
        assert "bez reguły decyzyjnej" in part["note"]


def test_varsplit_missing(world):
    pred, y, stars, tri, *_ = world
    cut = pred[[c for c in pred.columns if "varsplit" not in c]]
    with pytest.raises(KeyError, match="wariantowego"):
        EV.evaluate(cut, y, stars, tri, PREREG, ADD, ST)
    res, _ = EV.evaluate(cut, y, stars, tri, PREREG, ADD, ST, allow_missing_varsplit=True)
    assert "skipped" in res["sensitivity"]["varsplit"]


def test_stars_subset_single_class(world):
    pred, y, stars, tri, *_ = world
    res, _ = EV.evaluate(pred, y, np.where(y == 1, 3, 1), tri, PREREG, ADD, ST)
    assert res["sensitivity"]["stars"]["methods"] is None and res["sensitivity"]["stars"]["n_B"] == 0


def test_deterministic(world):
    pred, y, stars, tri, res, _ = world
    again, _ = EV.evaluate(pred, y, stars, tri, PREREG, ADD, ST, extra_pairs=[["abs_tri_pre", "trinuc"]])
    assert json.dumps(EV._plain(again), sort_keys=True) == json.dumps(EV._plain(res), sort_keys=True)


def test_align_labels():
    pred = pd.DataFrame({"variation_id": [3, 1, 2]})
    lab = pd.DataFrame({"variation_id": [1, 2, 3], "label_2026": [0, 1, 1], "stars_2026": [1, 2, 3]})
    y, st = EV.align_labels(pred, lab)
    assert y.tolist() == [1, 0, 1] and st.tolist() == [3, 1, 2]
    with pytest.raises(ValueError, match="inny"):
        EV.align_labels(pred, lab.iloc[:2])
    with pytest.raises(ValueError, match="0/1"):
        EV.align_labels(pred, lab.assign(label_2026=[0, 2, 1]))
    with pytest.raises(ValueError, match="powtórzone"):
        EV.align_labels(pd.DataFrame({"variation_id": [1, 1, 2]}), lab)


def test_report_files_and_run_log(tmp_path, world):
    pred, y, *_ , res, dist = world
    labels = {m: f"metoda {m}" for m in METHODS}
    for i in range(2):
        paths = EV.save_report(res, tmp_path / "o", tmp_path / "t", "T7.csv", "runs.jsonl", {"mode": f"test{i}"}, labels)
    assert len(paths["run_log"].read_text().splitlines()) == 2             # dziennik tylko dopisywany
    saved = json.loads(paths["metrics"].read_text())
    assert saved["run"]["mode"] == "test1" and saved["hypotheses"][0]["id"] == "H3"
    table = pd.read_csv(paths["table"])
    assert len(table) == len(METHODS) + 6 and set(table["rodzaj"]) == {"metoda", "hipoteza (confirmatory)", "hipoteza (secondary)"}
    text = paths["metrics"].read_text() + paths["table"].read_text()
    assert "variation_id" not in text and "label_2026" not in text         # bez etykiet pojedynczych wariantów
    rocs = EV.roc_points(pred, y, ["main", "trinuc", "nie_ma"], labels)
    assert list(rocs) == ["main", "trinuc"] and len(rocs["main"]["fpr"]) <= 400
    figs = PL.plot_f3(rocs, dist, res["methods"]["main"]["auc"], 0.001, res["n"], res["n_B"], res["n_P"], tmp_path / "f")
    assert all(f.exists() and f.stat().st_size > 1000 for f in figs)
    assert PL._pl(0.5612) == "0,561" and PL._pl(0.0001, ".2g") == "0,0001"   # przecinek tylko w liczbie


def _git(root, *args):
    subprocess.run(["git", *args], cwd=root, check=True, capture_output=True)


def test_check_access(tmp_path):
    """Warunki dostępu w tymczasowym repozytorium: każdy niespełniony zatrzymuje przed odczytem etykiet."""
    root = tmp_path
    _git(root, "init", "-q")
    _git(root, "config", "user.email", "t@example.org")
    _git(root, "config", "user.name", "t")
    pred = root / "pred.parquet"
    pd.DataFrame({"variation_id": [1, 2], "score_main": [0.2, 0.8]}).to_parquet(pred, index=False)
    (root / "manifest.json").write_text(json.dumps({"predictions": {"sha256": sha256_file(pred)}}))
    labels = root / "labels.parquet"
    pd.DataFrame({"variation_id": [1, 2], "label_2026": [0, 1], "stars_2026": [1, 2]}).to_parquet(labels, index=False)
    sha = sha256_file(labels)
    _git(root, "add", "pred.parquet", "manifest.json")
    _git(root, "commit", "-q", "-m", "x")
    args = (root, "pred-tag", [("pred.parquet", "pred-tag")], "pred.parquet", "manifest.json")
    with pytest.raises(PermissionError, match="brak taga"):
        EV.check_access(*args, labels, sha)
    _git(root, "tag", "pred-tag")
    EV.check_access(*args, labels, sha)                                    # wszystko zgodne
    with pytest.raises(PermissionError, match="plik etykiet"):
        EV.check_access(*args, labels, "0" * 64)
    with pytest.raises(PermissionError, match="brak sumy"):
        EV.check_access(*args, labels, None)
    with pytest.raises(FileNotFoundError):
        EV.check_access(*args, root / "nie_ma.parquet", sha)
    pd.DataFrame({"variation_id": [1, 2], "score_main": [0.2, 0.9]}).to_parquet(pred, index=False)
    with pytest.raises(PermissionError, match="różni się od wersji pod tagiem"):
        EV.check_access(*args, labels, sha)
    with pytest.raises(PermissionError, match="manifeście"):               # tag zgodny, manifest nie
        EV.check_access(*args, labels, sha, matches=lambda *a: True)


def test_oof_path():
    d = REPO_ROOT / "results" / "probe"
    assert EV.oof_path({"kind": "baseline", "features": "baseline_trinuc"}, None, d).name == "oof_baseline_trinuc.parquet"
    assert EV.oof_path({"kind": "model", "model": "pre", "pool": "down", "layer": 2}, 1, d).name == "oof_pre_s1_down_L2.parquet"
    assert EV.oof_path({"kind": "combined", "set": "C"}, 0, d).parts[-2:] == ("combined", "oof_C_0.parquet")
    assert EV.oof_path({"kind": "abs", "model": "rand", "blocks": ["ref_0"]}, 2, d).name == "oof_A3_rand_s2.parquet"
    assert EV.oof_path({"kind": "abs", "model": "pre", "blocks": ["trinuc", "ref_0"]}, 2, d).name == "oof_K_pre_s2.parquet"


def test_rehearsal_predictions(tmp_path):
    s = pd.DataFrame({"variation_id": [5, 6, 7], "gene": list("abc")})
    for k in range(2):
        pd.DataFrame({"variation_id": [5, 6, 7], "score": [0.1 + k / 10, 0.6, 0.9]}).to_parquet(
            tmp_path / f"oof_pre_s{k}_down_L2.parquet", index=False)
    specs = [{"name": "main", "kind": "model", "model": "pre", "pool": "down", "layer": 2, "seeds": [0, 1], "train": "S_main"},
             {"name": "sens_varsplit_main", "kind": "model", "model": "pre", "pool": "down", "layer": 2, "seeds": [0, 1], "train": "S_all"}]
    df = EV.rehearsal_predictions(specs, s, tmp_path, {"s0": np.array([1.0, 2, 3])}, "llr")
    assert df["score_main"].tolist() == pytest.approx([0.15, 0.6, 0.9]) and df["pred_main"].tolist() == [0, 1, 1]
    assert "score_sens_varsplit_main" not in df.columns and df["score_llr"].tolist() == [1.0, 2.0, 3.0]
    pd.DataFrame({"variation_id": [7, 6, 5], "score": [0.1, 0.6, 0.9]}).to_parquet(tmp_path / "oof_pre_s1_down_L2.parquet", index=False)
    with pytest.raises(ValueError, match="kolejność"):
        EV.rehearsal_predictions(specs, s, tmp_path, None, None)


def test_script_modes_are_separated():
    """Tryb próby nie zna pliku etykiet: jego ścieżka powstaje wyłącznie w funkcji trybu właściwego."""
    src = (REPO_ROOT / "scripts" / "09_evaluate_timetest.py").read_text()
    reh = src[src.index("def run_rehearsal"):src.index("def run_unseal")]
    assert "LABELS_FILE" not in reh and '"sealed"' not in reh and "check_access" not in reh
    uns = src[src.index("def run_unseal"):src.index("def run_select")]
    sel = src[src.index("def run_select"):src.index("def main")]
    assert sel.index("check_access") < sel.index("read_parquet(labels_path)")   # wybór wariantów: te same kontrole
    assert uns.index("check_access") < uns.index("read_parquet(labels_path)")   # kontrole przed odczytem
    assert "rehearsal_dir" in reh and "rehearsal_dir" not in uns


def test_no_real_metrics_before_unsealing():
    """Dopóki nie ma taga predykcji, w repozytorium nie może być wyniku właściwego."""
    if EV.tag_exists("predictions-" + "sea" + "led"):
        pytest.skip("tag predykcji istnieje")
    assert not (REPO_ROOT / "results" / "timetest" / "metrics.json").exists()
