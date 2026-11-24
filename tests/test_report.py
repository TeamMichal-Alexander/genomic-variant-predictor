"""Testy materiałów końcowych (OpenSpec `e11-docs-release`, capability `project-release`)."""

from __future__ import annotations

import json
import re

import pytest

from wyrocznia import report as RP
from wyrocznia.utils import REPO_ROOT


def test_number_format():
    assert RP.num(0.5455) == "0,545" or RP.num(0.5455) == "0,546"       # zależnie od reprezentacji binarnej
    assert RP.num(-0.0486, 3, True) == "−0,049" and RP.num(0.0237, 3, True) == "+0,024"
    assert RP.num(-0.0001, 3, True) == "+0,000" and RP.num(0.0, 3) == "0,000"   # brak „minus zero”
    assert RP.integer(36893) == "36 893" and RP.ci(0.1, 0.2) == "[0,100; 0,200]"
    assert RP.pval({"p_used": 0.001, "p_is_floor": True}) == "< 0,001"
    assert RP.pval({"p_used": 0.0001, "p_is_floor": False}) == "0,0001"
    assert RP.pval({"p_holm": 0.018}, "p_holm") == "0,018"
    assert RP.table(["a", "b"], [["1", "2"]]) == ["| a | b |", "|---|---|", "| 1 | 2 |"]


def test_tables_are_up_to_date_and_deterministic():
    built = RP.build(REPO_ROOT)
    assert built == RP.build(REPO_ROOT)
    saved = (REPO_ROOT / RP.OUT).read_text(encoding="utf-8")
    assert saved == built, "docs/sprawozdanie_tabele.md jest nieaktualny — uruchom scripts/12_report_tables.py"


def test_tables_contain_all_hypotheses_and_methods():
    text = (REPO_ROOT / RP.OUT).read_text(encoding="utf-8")
    prereg = json.loads((REPO_ROOT / "results" / "prereg.json").read_text(encoding="utf-8"))
    metrics = json.loads((REPO_ROOT / "results" / "timetest" / "metrics.json").read_text(encoding="utf-8"))
    for h in metrics["hypotheses"]:
        row = next(l for l in text.splitlines() if l.startswith(f"| {h['id']} |"))
        assert h["verdict"] in row and h["statement"] in row
    assert {h["id"] for h in prereg["hypotheses"]} == {h["id"] for h in metrics["hypotheses"]}
    for m in prereg["methods"]:
        assert f"| `{m}` |" in text
    assert not re.search(r"\d\.\d{3}", text.split("## 1. Zbiory")[1]), "liczba z kropką dziesiętną w tabelach"
    assert "label_2026" not in text and "nie edytować ręcznie" in text


def test_readme_lists_all_scripts():
    readme = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    scripts = [p.name for p in (REPO_ROOT / "scripts").iterdir() if re.match(r"\d\d", p.name)]
    assert len(scripts) >= 18
    missing = [s for s in scripts if f"scripts/{s}" not in readme]
    assert not missing, f"README nie wymienia skryptów: {missing}"
    assert "run_all.sh" in readme and "Nie ma" in readme                 # odstępstwo zapisane jawnie
    for tag in ("data-v1", "prereg", "prereg-a1", "predictions-sealed"):
        assert f"`{tag}`" in readme


def test_report_draft_is_marked():
    text = (REPO_ROOT / "docs" / "sprawozdanie_szkic.md").read_text(encoding="utf-8")
    head = "\n".join(text.splitlines()[:12])
    assert "SZKIC" in head and "nie dokument do złożenia" in head and "Regulaminu" in head
    assert "## 7. Ograniczenia" in text and "## 8. Użycie narzędzi AI" in text
    assert text.count("[DO UZUPEŁNIENIA") >= 5 and "docs/sprawozdanie_tabele.md" in text
    assert "niepotwierdzona" in text and "nie ma zastosowania klinicznego" in text


def test_report_draft_numbers_match_results():
    """Kluczowe liczby szkicu zgadzają się z wynikami (szkic jest pisany ręcznie)."""
    text = (REPO_ROOT / "docs" / "sprawozdanie_szkic.md").read_text(encoding="utf-8")
    m = json.loads((REPO_ROOT / "results" / "timetest" / "metrics.json").read_text(encoding="utf-8"))["methods"]
    for name in ("main", "trinuc", "abs_tri_pre"):
        assert RP.num(m[name]["auc"]) in text, f"AUC metody {name} w szkicu ≠ metrics.json"
