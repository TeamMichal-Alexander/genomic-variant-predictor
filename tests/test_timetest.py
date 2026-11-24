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
