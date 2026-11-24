"""Testy prerejestracji (OpenSpec `e4-prereg`, capability `preregistration`)."""

from __future__ import annotations

import copy
import json
import subprocess
import sys

import pandas as pd
import pytest

from wyrocznia import prereg as PR
from wyrocznia.utils import REPO_ROOT, load_config

SEEDS = [0, 1, 2]


def make_root(tmp_path, main_votes=("1 1 0.01 1 1", "1 0.1 1 1 1", "1 1 1 0.01 1"), rule_C=1.0):
    """Mały katalog z plikami źródłowymi w układzie repozytorium (same wyniki `S_main`)."""
    probe = tmp_path / "results" / "probe"
    (probe / "combined").mkdir(parents=True)
    (probe / "abs").mkdir()
    rows = [{"features": "baseline_trinuc", "pool": None, "layer": None, "C_per_fold": "1 0.01 1 1e-06 1"},
            {"features": "baseline_kmer", "pool": None, "layer": None, "C_per_fold": "1e-05 1e-05 0.0001 1e-05 1e-05"}]
    for k in SEEDS:
        rows.append({"features": f"pre_s{k}", "pool": "down", "layer": 2.0, "C_per_fold": main_votes[k]})
        rows.append({"features": f"rand_s{k}", "pool": "down", "layer": 2.0, "C_per_fold": "0.1 0.1 0.1 1 0.01"})
        rows.append({"features": f"rand_s{k}", "pool": "down", "layer": 1.0, "C_per_fold": "0.01 0.01 0.1 0.01 0.01"})
    pd.DataFrame(rows).to_csv(probe / "summary.csv", index=False)
    (probe / "layer_selection.json").write_text(json.dumps({
        "pre": {"layer": 2, "pool": "down", "C": rule_C}, "rand_own_best": {"layer": 1, "pool": "down", "C": 0.01}}))
    st = lambda c, n, **kw: {"n_features": n, "summary": {"C_per_fold": c}, **kw}
    (probe / "combined" / "run_state.json").write_text(json.dumps(
        {f"{z}_{k}": st([0.01, 0.01, 0.1, 0.01, 0.001], 448) for z in "BC" for k in SEEDS}))
    blocks = ["ref_0", "ref_p1", "alt_0", "alt_p1"]
    (probe / "abs" / "run_state.json").write_text(json.dumps(
        {f"{a}_{m}_s{k}": st([0.1, 0.1, 0.01, 0.1, 0.1], 1024, layer=2 if m == "pre" else 1, blocks=blocks)
         for a in ("A3", "K") for m in ("pre", "rand") for k in SEEDS}))
    return tmp_path


@pytest.fixture
def cfg():
    return copy.deepcopy(load_config(REPO_ROOT / "configs" / "default.yaml"))


def test_params_default_config(cfg):
    p = PR.prereg_params(cfg)
    assert p["primary"] == "main"
    assert [h["id"] for h in p["hypotheses"]] == ["H3", "H1-T", "W1", "W2", "W3", "W4"]
    assert sum(h["role"] == "secondary" for h in p["hypotheses"]) == 4


def test_params_missing_key(cfg):
    del cfg["prereg"]["limitations"]
    with pytest.raises(KeyError, match="limitations"):
        PR.prereg_params(cfg)


@pytest.mark.parametrize("field", ["direction", "comparator", "test"])
def test_hypothesis_missing_field(cfg, field):
    del cfg["prereg"]["hypotheses"][2][field]
    with pytest.raises(ValueError, match=f"W1.*{field}"):
        PR.prereg_params(cfg)


def test_hypothesis_duplicate_id(cfg):
    cfg["prereg"]["hypotheses"][3]["id"] = "W1"
    with pytest.raises(ValueError, match="powtórzony"):
        PR.prereg_params(cfg)


def test_hypothesis_unknown_method(cfg):
    cfg["prereg"]["hypotheses"][2]["method"] = "nie_ma"
    with pytest.raises(ValueError, match="nie ma parametrów"):
        PR.prereg_params(cfg)


def test_hypothesis_bad_direction_and_role(cfg):
    c2 = copy.deepcopy(cfg)
    cfg["prereg"]["hypotheses"][0]["direction"] = "inny"
    with pytest.raises(ValueError, match="kierunek"):
        PR.prereg_params(cfg)
    c2["prereg"]["hypotheses"][0]["role"] = "glowna"
    with pytest.raises(ValueError, match="rola"):
        PR.prereg_params(c2)


def test_source_from_timetest_rejected(cfg):
    cfg["prereg"]["sources"]["summary"] = "results/timetest/metrics.json"
    with pytest.raises(ValueError, match="testu czasowego"):
        PR.prereg_params(cfg)


def test_mode_C():
    assert PR.mode_C([1, 1, 0.01, 0.1, 1]) == 1.0
    assert PR.mode_C([0.1, 0.01, 0.1, 0.01]) == 0.01          # remis → mniejsze
    assert PR.mode_C([0.5]) == 0.5
    with pytest.raises(ValueError):
        PR.mode_C([])


def test_summary_votes_joins_seeds(tmp_path):
    s = pd.read_csv(make_root(tmp_path) / "results/probe/summary.csv")
    v = PR.summary_votes(s, ["pre_s0", "pre_s1", "pre_s2"], "down", 2)
    assert len(v) == 15 and PR.mode_C(v) == 1.0
    assert PR.summary_votes(s, ["baseline_kmer"]) == [1e-05, 1e-05, 0.0001, 1e-05, 1e-05]
    with pytest.raises(ValueError, match="oczekiwano 1 wiersza"):
        PR.summary_votes(s, ["pre_s0"], "down", 5)


def test_state_votes_missing_probe():
    with pytest.raises(KeyError, match="A3_pre_s1"):
        PR.state_votes({"A3_pre_s0": {"summary": {"C_per_fold": [1.0]}}}, ["A3_pre_s0", "A3_pre_s1"])


def test_read_rule(tmp_path):
    r = PR.read_rule(make_root(tmp_path) / "results/probe/layer_selection.json")
    assert r["pre"] == {"layer": 2, "pool": "down", "C": 1.0} and r["rand"]["layer"] == 1
    with pytest.raises(FileNotFoundError):
        PR.read_rule(tmp_path / "brak.json")


def test_build_fields_and_methods(cfg, tmp_path):
    d = PR.build(cfg, make_root(tmp_path), today="2026-11-24")
    for k in PR.TECHNICAL_FIELDS:
        assert d[k] not in (None, "", []), k
    assert (d["layer"], d["pooling"], d["C"], d["date"]) == (2, "down", 1.0, "2026-11-24")
    m = d["methods"]
    assert m["rand_same"]["layer"] == 2 and m["rand_own"]["layer"] == 1 and m["rand_own"]["C"] == 0.01
    assert m["trinuc"]["C"] == 1.0 and m["kmer"]["C"] == 1e-05 and m["llr"]["probe"] is False
    assert m["comb_pre"]["C"] == 0.01 and m["comb_pre"]["layer"] == 2 and m["comb_rand"]["layer"] == 1
    assert m["abs_pre"]["C"] == 0.1 and m["abs_pre"]["n_features"] == 1024 and m["abs_rand"]["layer"] == 1
    assert m["main"]["n_votes"] == 15 and m["trinuc"]["C_edge_share"] == 0.8
    assert len(d["comparators"]) == 4 and any("346" in x for x in d["limitations"])
    assert set(d["sources"]) == {"results/probe/summary.csv", "results/probe/combined/run_state.json",
                                 "results/probe/abs/run_state.json", "results/probe/layer_selection.json"}
    json.dumps(d)                                             # serializowalne


def test_build_rule_mismatch(cfg, tmp_path):
    with pytest.raises(ValueError, match="reguła D3"):
        PR.build(cfg, make_root(tmp_path, rule_C=0.01))


def test_primary_must_be_delta_down_pre(cfg, tmp_path):
    cfg["prereg"]["primary"] = "abs_pre"
    with pytest.raises(ValueError, match="sondą Δ"):
        PR.build(cfg, make_root(tmp_path))


def test_markdown_contains_everything(cfg, tmp_path):
    d = PR.build(cfg, make_root(tmp_path))
    text = PR.render_markdown(d)
    for h in d["hypotheses"]:
        assert f"**{h['id']}**" in text and h["statement"] in text
    for name in d["methods"]:
        assert f"`{name}`" in text
    for x in d["limitations"] + d["descriptive"] + d["sensitivity"]:
        assert x in text


def test_run_dry_run_writes_nothing(cfg, tmp_path):
    root = make_root(tmp_path)
    before = sorted(p for p in root.rglob("*") if p.is_file())
    d, text = PR.run(cfg, root, dry_run=True)
    assert sorted(p for p in root.rglob("*") if p.is_file()) == before
    assert "H3" in text and d["C"] == 1.0


def test_run_writes_and_refuses_overwrite(cfg, tmp_path):
    root = make_root(tmp_path)
    PR.run(cfg, root, today="2026-11-24")
    jp = root / cfg["prereg"]["out_json"]
    saved = jp.read_text()
    assert json.loads(saved)["layer"] == 2 and (root / cfg["prereg"]["out_md"]).exists()
    with pytest.raises(FileExistsError):
        PR.run(cfg, root)
    with pytest.raises(FileExistsError):
        PR.write(json.loads(saved), jp, root / cfg["prereg"]["out_md"])
    assert jp.read_text() == saved
    PR.run(cfg, root, dry_run=True)                           # podgląd działa także przy istniejącym pliku
    assert jp.read_text() == saved


def test_check_file_detects_changes(cfg, tmp_path):
    root = make_root(tmp_path)
    d, _ = PR.run(cfg, root)
    assert PR.check_file(d, root) == []
    bad = copy.deepcopy(d)
    bad["methods"]["main"]["C"] = 0.01                         # ręczna zmiana jednej wartości
    assert any("reguła D3" in x for x in PR.check_file(bad, root))
    f = root / "results/probe/summary.csv"
    f.write_text(f.read_text() + "\n")
    assert any("summary.csv" in x and "SHA-256" in x for x in PR.check_file(d, root))
    f.unlink()
    assert any("brak pliku" in x for x in PR.check_file(d, root))


def test_script_dry_run_does_not_create_file():
    """Skrypt w trybie podglądu działa na prawdziwych wynikach i nie zmienia `results/`."""
    jp = REPO_ROOT / "results" / "prereg.json"
    before = jp.read_text() if jp.exists() else None
    r = subprocess.run([sys.executable, str(REPO_ROOT / "scripts" / "07g_prereg.py"), "--dry-run"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "podgląd" in r.stdout and "**H1-T**" in r.stdout
    assert (jp.read_text() if jp.exists() else None) == before


def test_committed_prereg_is_consistent():
    """Strażnik: zapisana prerejestracja zgadza się z regułami i z plikami źródłowymi `S_main`."""
    jp = REPO_ROOT / "results" / "prereg.json"
    if not jp.exists():
        pytest.skip("prerejestracja jeszcze nie zapisana")
    d = json.loads(jp.read_text())
    assert PR.check_file(d, REPO_ROOT) == []
    rule = PR.read_rule(REPO_ROOT / "results" / "probe" / "layer_selection.json")["pre"]
    assert (d["layer"], d["pooling"], d["C"]) == (rule["layer"], rule["pool"], rule["C"])
    md = (REPO_ROOT / "results" / "prereg.md").read_text()
    assert all(f"**{h['id']}**" in md for h in d["hypotheses"])
