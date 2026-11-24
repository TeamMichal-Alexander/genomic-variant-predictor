"""Tabele do sprawozdania generowane z wyników (OpenSpec `e11-docs-release`, capability `project-release`).

Czyta wyłącznie pliki z `results/` i składa `docs/sprawozdanie_tabele.md`. Wynik jest
deterministyczny (bez dat uruchomienia), więc test może porównać plik w repozytorium z ponowną
generacją. Niczego nie liczy od nowa i nie dotyka etykiet.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from .utils import REPO_ROOT, load_config

OUT = "docs/sprawozdanie_tabele.md"
SUMMARY = "results/probe/summary.csv"
CONFIG = "configs/default.yaml"
SOURCES = {
    "h1": "results/probe/h1_h2.json", "combined": "results/probe/combined/combined.json",
    "finetune": "results/finetune/finetune.json", "stage0": "results/probe/stage0/stage0.json",
    "abs": "results/probe/abs/abs.json", "prereg": "results/prereg.json",
    "addendum": "results/prereg_addendum.json", "timetest": "results/timetest/metrics.json",
    "mutagenesis": "results/mutagenesis/summary.json",
}
ROLE = {"confirmatory": "potwierdzająca", "secondary": "wtórna"}


def num(v: float, digits: int = 3, sign: bool = False) -> str:
    """Liczba w zapisie polskim: przecinek dziesiętny, minus typograficzny, opcjonalny plus."""
    s = f"{abs(float(v)):.{digits}f}".replace(".", ",")
    if float(v) < 0 and float(f"{abs(float(v)):.{digits}f}") != 0:
        return "−" + s
    return ("+" + s) if sign else s


def integer(v: float) -> str:
    return f"{int(round(float(v))):,}".replace(",", " ")


def ci(lo: float, hi: float, digits: int = 3, sign: bool = False) -> str:
    return f"[{num(lo, digits, sign)}; {num(hi, digits, sign)}]"


def pval(h: dict[str, Any], key: str = "p_used") -> str:
    """p z oznaczeniem dolnej granicy testu („< 0,001”)."""
    v = float(h[key])
    if key == "p_used" and h.get("p_is_floor"):
        return "< " + num(v, 3)
    return num(v, 4) if v < 0.001 else num(v, 3)


def table(header: list[str], rows: list[list[str]]) -> list[str]:
    return ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)] + ["| " + " | ".join(r) + " |" for r in rows]


def load(root: Path = REPO_ROOT) -> dict[str, Any]:
    return {k: json.loads((root / p).read_text(encoding="utf-8")) for k, p in SOURCES.items()}


def summary_counts(root: Path = REPO_ROOT) -> dict[str, int]:
    """Liczności klas `S_main` z pierwszego wiersza `results/probe/summary.csv`."""
    import csv

    with (root / SUMMARY).open(encoding="utf-8", newline="") as f:
        row = next(csv.DictReader(f))
    return {"n_B": int(row["n_B"]), "n_P": int(row["n_P"])}


def pair_row(label: str, d: dict[str, Any]) -> list[str]:
    return [label, f"{num(d['delta'], 3, True)} {ci(d['ci_low'], d['ci_high'], 3, True)}", d.get("label", "")]


def build(root: Path = REPO_ROOT) -> str:
    """Treść `docs/sprawozdanie_tabele.md`."""
    r = load(root)
    h1, cb, ft, s0, ab, pr, tt, mu = (r[k] for k in ("h1", "combined", "finetune", "stage0", "abs", "prereg",
                                                      "timetest", "mutagenesis"))
    labels = {m: v["label"] for m, v in pr["methods"].items()}
    sm = summary_counts(root)
    L = ["# Tabele do sprawozdania", "",
         "Plik generowany przez `scripts/12_report_tables.py` z plików w `results/` — **nie edytować ręcznie**.",
         "Test `tests/test_report.py` sprawdza, że ponowna generacja daje ten sam plik.",
         "Źródła: " + ", ".join(f"`{p}`" for p in SOURCES.values()) + ".", ""]

    L += ["## 1. Zbiory", ""]
    L += table(["Zbiór", "Warianty", "Geny", "Łagodne (B)", "Chorobotwórcze (P)"],
               [["S_main (etykiety z 2023)", integer(h1["n"]), integer(h1["n_genes"]), integer(sm["n_B"]),
                 integer(sm["n_P"])],
                ["T (VUS z 2023, etykiety z 2026)", integer(tt["n"]), integer(tt["n_genes"]), integer(tt["n_B"]),
                 integer(tt["n_P"])]])
    L += ["", "Lejek filtrów: `results/tables/T1_data.csv`; raport jakości danych: `results/qc/data_report.md`.", ""]

    L += ["## 2. Wyniki na S_main (walidacja krzyżowa po genach)", "", "### 2.1 Metoda główna i proste cechy", ""]
    ls, bl = h1["layer_selection"], h1["baselines"]
    L += table(["Metoda", "AUC [CI 95%]"],
               [["sonda Δ `down`, model po pretrainingu, warstwa " + str(ls["pre"]["layer"]), num(ls["pre"]["mean_auc"])],
                ["sonda Δ `down`, model losowy, najlepsza warstwa", num(ls["rand_own_best"]["mean_auc"])],
                ["trinukleotyd", f"{num(bl['baseline_trinuc']['auc'])} {ci(*bl['baseline_trinuc']['ci'])}"],
                ["k-mery", f"{num(bl['baseline_kmer']['auc'])} {ci(*bl['baseline_kmer']['ci'])}"]])
    si = h1["h1"]["down"]["summary_i"]
    L += ["", f"H1 na S_main (pre − rand, warstwa z reguły): {num(si['delta'], 3, True)} "
              f"{ci(si['ci_low'], si['ci_high'], 3, True)}. Metoda główna − trinukleotyd: "
              f"{num(h1['h2']['secondary_vs_trinuc']['delta'], 3, True)} "
              f"{ci(h1['h2']['secondary_vs_trinuc']['ci_low'], h1['h2']['secondary_vs_trinuc']['ci_high'], 3, True)}.", ""]

    L += ["### 2.2 Eksperymenty eksploracyjne (plan po obejrzeniu wyników S_main)", ""]
    inc, fa, a3 = cb["incremental"], ft["analysis"], ab["analysis"]["attempts"]["A3"]
    z = s0["analysis"]["attempts"][s0["analysis"]["decision"]["best"]]
    L += table(["Eksperyment", "Wynik", "Porównanie", "Różnica [CI 95%]"], [
        ["sondy łączone: trinukleotyd + pre", num(inc["mean_auc"]["C"]), "− trinukleotyd",
         f"{num(inc['Q1']['delta'], 3, True)} {ci(inc['Q1']['ci_low'], inc['Q1']['ci_high'], 3, True)}"],
        ["sondy łączone: trinukleotyd + pre", num(inc["mean_auc"]["C"]), "− (trinukleotyd + rand)",
         f"{num(inc['Q2']['delta'], 3, True)} {ci(inc['Q2']['ci_low'], inc['Q2']['ci_high'], 3, True)}"],
        ["dostrajanie (1 ziarno): pre", num(fa["auc"]["ft_pre"]["auc"]), "− dostrojony rand",
         f"{num(fa['F2']['delta'], 3, True)} {ci(fa['F2']['ci_low'], fa['F2']['ci_high'], 3, True)}"],
        ["więcej pozycji i druga nić (najlepsza próba)", num(z["auc_pre"]["auc"]), "− sonda Δ `down`",
         f"{num(z['G1']['delta'], 3, True)} {ci(z['G1']['ci_low'], z['G1']['ci_high'], 3, True)}"],
        ["odczyt bezwzględny A3: pre", num(a3["auc_pre"]["auc"]), "− trinukleotyd",
         f"{num(a3['P1']['delta'], 3, True)} {ci(a3['P1']['ci_low'], a3['P1']['ci_high'], 3, True)}"],
        ["odczyt bezwzględny A3: pre", num(a3["auc_pre"]["auc"]), "− A3 rand",
         f"{num(a3['P2']['delta'], 3, True)} {ci(a3['P2']['ci_low'], a3['P2']['ci_high'], 3, True)}"]])
    L += ["", "Status: eksploracyjne. Na T sprawdzono W1–W3 (tabela 3).", ""]

    L += ["## 3. Test czasowy na T — hipotezy z prerejestracji", "",
          f"Poziom istotności {num(tt['alpha'], 2)}; hipotezy wtórne z korektą Holma po całej rodzinie.", ""]
    rows = []
    for h in tt["hypotheses"]:
        stat = (f"AUC {num(h['auc'])} {ci(h['ci_low'], h['ci_high'])}" if "auc" in h
                else f"Δ {num(h['delta'], 3, True)} {ci(h['ci_low'], h['ci_high'], 3, True)}")
        rows.append([h["id"], ROLE[h["role"]], h["statement"], stat, pval(h),
                     pval(h, "p_holm") if "p_holm" in h else "—", h["verdict"]])
    L += table(["Id", "Rola", "Hipoteza", "Wynik [CI 95%]", "p", "p po korekcie", "Werdykt"], rows)
    L += [""]

    L += ["## 4. Test czasowy na T — metody", ""]
    rows = []
    for m_, v in tt["methods"].items():
        ss = v.get("seed_summary", {})
        seeds = f"{num(ss['mean'])} ± {num(ss['sd'])}" if "sd" in ss else "—"
        rows.append([f"`{m_}`", labels.get(m_, m_), f"{num(v['auc'])} {ci(v['ci_low'], v['ci_high'])}", seeds,
                     num(v["pr_auc"]), num(v["macro_f1"]) if v["macro_f1"] is not None else "—"])
    L += table(["Id", "Metoda", "AUC [CI 95%]", "AUC ziaren (średnia ± SD)", "PR-AUC", "macro-F1"], rows)
    cm = tt["methods"][tt["primary"]]["confusion"]
    L += ["", f"Macierz pomyłek metody głównej (wiersze: prawda B, P; kolumny: decyzja B, P): "
              f"[[{integer(cm[0][0])}, {integer(cm[0][1])}], [{integer(cm[1][0])}, {integer(cm[1][1])}]].", ""]

    L += ["## 5. Analizy opisowe i analizy wrażliwości (bez reguły decyzyjnej)", "", "### 5.1 Porównania opisowe", ""]
    L += table(["Porównanie", "ΔAUC [CI 95%]", "Etykieta efektu"],
               [pair_row(f"`{c['a']}` − `{c['b']}`", c) for c in tt["descriptive"]["comparisons"]])
    wg, wt = tt["descriptive"]["within_gene"], tt["descriptive"]["within_trinuc"]
    L += ["", "### 5.2 AUC wewnątrz grup", ""]
    L += table(["Metoda", "wewnątrz genów", "wewnątrz klas trinukleotydu"],
               [[f"`{m_}`", num(wg[m_]["auc"]), num(wt[m_]["auc"])] for m_ in tt["methods"]])
    L += ["", f"Geny z obiema klasami: {integer(wg[tt['primary']]['n_groups_both_classes'])}; klasy trinukleotydu "
              f"z obiema klasami: {integer(wt[tt['primary']]['n_groups_both_classes'])}.", "", "### 5.3 Analizy wrażliwości", ""]
    sens = tt["sensitivity"]
    st, site, vs = sens["stars"], sens["site"], sens["varsplit"]
    rows = [[f"gwiazdki ≥ {st['min_stars']} ({integer(st['n'])} wariantów): `{m_}`",
             f"{num(v['auc'])} {ci(v['ci_low'], v['ci_high'])}"] for m_, v in (st["methods"] or {}).items()
            if m_ in (tt["primary"], "trinuc", "abs_pre", "abs_tri_pre")]
    rows += [[f"pooling `site`: `{m_}`", f"{num(v['auc'])} {ci(v['ci_low'], v['ci_high'])}"]
             for m_, v in site["methods"].items()]
    rows += [[f"podział wariantowy: `{m_}`", f"{num(v['auc'])} {ci(v['ci_low'], v['ci_high'])}"]
             for m_, v in vs.get("methods", {}).items()]
    L += table(["Analiza", "AUC [CI 95%]"], rows)
    L += [""]

    L += ["## 6. Mutageneza in silico (opisowo)", ""]
    g = mu["groups"]
    keys = [("SD wyników sondy na T", "sd_reference", 4), ("średnia |Δ wyniku|", "mean_abs_delta", 4),
            ("największa |Δ|", "max_abs_delta", 4), ("średnia z największej |Δ| na wariant", "mean_max_per_variant", 4),
            ("to samo w jednostkach SD", "mean_max_per_variant_in_sd", 2),
            ("blisko wariantu (≤ 5 nt)", "near_mean_of_max", 4), ("daleko (> 25 nt)", "far_mean_of_max", 4),
            ("lewa strona", "left_mean_of_max", 4), ("prawa strona", "right_mean_of_max", 4)]
    L += table(["Wielkość", "model po pretrainingu", "model losowy"],
               [[name, num(g["pre"][k], d), num(g["rand"][k], d)] for name, k, d in keys])
    L += ["", f"{integer(mu['n_variants'])} wariantów T wybranych regułą zapisaną przed losowaniem; zamiany w zakresie "
              f"±{integer(mu['flank'])} pozycji. {mu['note']}.", ""]

    L += ["## 7. Kolejność zdarzeń (tagi Git)", ""]
    tags = [tuple(t) for t in load_config(root / CONFIG)["release"]["tags"]]
    L += table(["Tag", "Co zamraża"], [[f"`{t}`", d] for t, d in tags])
    L += ["", f"Kod ewaluacji został wypchnięty między `{tags[-2][0]}` a `{tags[-1][0]}`; etykiety T otwarto raz, po "
              "ostatnim z tych tagów.", ""]
    return "\n".join(L)


def write(root: Path = REPO_ROOT) -> Path:
    out = root / OUT
    out.write_text(build(root), encoding="utf-8")
    return out
