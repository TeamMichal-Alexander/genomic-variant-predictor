"""Prerejestracja oceny na zbiorze T (OpenSpec `e4-prereg`, capability `preregistration`).

Plan: `openspec/changes/e4-prereg/design.md` (G1–G8), TECHNICAL §13.3.

Moduł składa plik `results/prereg.json`: deklaracje (hipotezy, komparatory, ograniczenia) pochodzą
z sekcji `prereg` konfiguracji, a liczby (warstwa, pooling, C każdej metody) są wyprowadzane jedną
regułą z zapisanych wyników walidacji krzyżowej na `S_main`. Nic tu nie czyta zbioru T.
"""

from __future__ import annotations

import json
from collections import Counter
from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd

from .utils import REPO_ROOT, git_commit, sha256_file

REQUIRED = ("out_json", "out_md", "meta_dir", "layer_rule", "seeds", "sources", "primary", "methods",
            "comparators", "extra_comparators", "threshold", "primary_metric", "secondary_metrics", "split",
            "alpha", "hypotheses", "correction", "decision", "expectations", "descriptive", "sensitivity",
            "limitations", "deviations")
HYP_FIELDS = ("id", "role", "statement", "method", "comparator", "direction", "test")
ROLES = ("confirmatory", "secondary")
DIRECTIONS = ("greater", "less")
CHANCE = "chance"                       # komparator „poziom losowy 0,5”
FORBIDDEN_SOURCE = "timetest"           # wyniki testu czasowego nie mogą być źródłem planu
TECHNICAL_FIELDS = ("primary_model", "layer", "pooling", "C", "threshold", "primary_metric", "secondary",
                    "comparators", "split", "git_commit", "date")
ROLE_PL = {"confirmatory": "potwierdzająca", "secondary": "wtórna"}
DIR_PL = {"greater": ">", "less": "<"}


def prereg_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `prereg` konfiguracji z kontrolą kluczy, hipotez i źródeł."""
    if "prereg" not in cfg:
        raise KeyError("brak sekcji `prereg` w konfiguracji")
    p = cfg["prereg"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"sekcja `prereg`: brak kluczy {missing}")
    check_sources(p["sources"])
    validate_hypotheses(p["hypotheses"], p["methods"])
    for name in [p["primary"], *p["comparators"], *p["extra_comparators"]]:
        if name not in p["methods"]:
            raise ValueError(f"`{name}` nie jest na liście metod")
    return p


def check_sources(sources: dict[str, str]) -> None:
    """Źródłem planu mogą być tylko wyniki `S_main` — nic z katalogu testu czasowego."""
    for key, path in sources.items():
        if FORBIDDEN_SOURCE in Path(path).parts or FORBIDDEN_SOURCE in str(path):
            raise ValueError(f"źródło `{key}` ({path}) wskazuje wyniki testu czasowego — niedozwolone w prerejestracji")


def validate_hypotheses(hyps: list[dict[str, Any]], methods: dict[str, Any]) -> None:
    """Każda hipoteza: komplet pól, unikalny identyfikator, znana metoda i komparator."""
    seen: set[str] = set()
    for h in hyps:
        hid = h.get("id", "?")
        for f in HYP_FIELDS:
            if not h.get(f):
                raise ValueError(f"hipoteza {hid}: brak pola `{f}`")
        if hid in seen:
            raise ValueError(f"hipoteza {hid}: powtórzony identyfikator")
        seen.add(hid)
        if h["role"] not in ROLES:
            raise ValueError(f"hipoteza {hid}: rola `{h['role']}` spoza {ROLES}")
        if h["direction"] not in DIRECTIONS:
            raise ValueError(f"hipoteza {hid}: kierunek `{h['direction']}` spoza {DIRECTIONS}")
        if h["method"] not in methods:
            raise ValueError(f"hipoteza {hid}: metoda `{h['method']}` nie ma parametrów na liście metod")
        if h["comparator"] != CHANCE and h["comparator"] not in methods:
            raise ValueError(f"hipoteza {hid}: komparator `{h['comparator']}` nie ma parametrów na liście metod")


def mode_C(values: list[float]) -> float:
    """Reguła D3: najczęstsza wartość C; przy remisie mniejsza."""
    if not values:
        raise ValueError("brak wartości C do wyboru")
    counts = Counter(float(v) for v in values)
    top = max(counts.values())
    return min(c for c, n in counts.items() if n == top)


def read_rule(path: str | Path) -> dict[str, dict[str, Any]]:
    """Reguła warstwy D3: {"pre": {layer, pool, C}, "rand": {layer, pool, C}}."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"brak pliku reguły wyboru warstwy: {path}")
    d = json.loads(path.read_text())
    return {k: {"layer": int(d[s]["layer"]), "pool": d[s]["pool"], "C": float(d[s]["C"])}
            for k, s in (("pre", "pre"), ("rand", "rand_own_best"))}


def summary_votes(summary: pd.DataFrame, features: list[str], pool: str | None = None,
                  layer: int | None = None) -> list[float]:
    """Wartości C z foldów (`C_per_fold`) dla podanych zestawów cech w `summary.csv`."""
    votes: list[float] = []
    for f in features:
        rows = summary[summary["features"] == f]
        if pool is not None:
            rows = rows[(rows["pool"] == pool) & (rows["layer"] == layer)]
        if len(rows) != 1:
            raise ValueError(f"summary: oczekiwano 1 wiersza dla {f} pool={pool} layer={layer}, jest {len(rows)}")
        votes += [float(x) for x in str(rows.iloc[0]["C_per_fold"]).split()]
    return votes


def state_votes(state: dict[str, Any], keys: list[str]) -> tuple[list[float], dict[str, Any]]:
    """Wartości C z foldów oraz pierwszy wpis (liczba cech, warstwa) z pliku `run_state.json`."""
    votes: list[float] = []
    for k in keys:
        if k not in state:
            raise KeyError(f"run_state: brak sondy `{k}`")
        votes += [float(x) for x in state[k]["summary"]["C_per_fold"]]
    return votes, state[keys[0]]


def method_params(spec: dict[str, Any], seeds: list[int], rule: dict[str, dict[str, Any]],
                  summary: pd.DataFrame, states: dict[str, dict[str, Any]], c_grid: list[float]) -> dict[str, Any]:
    """Parametry jednej metody: warstwa, pooling, C z reguły (G5) i udział głosów na krawędzi siatki."""
    out: dict[str, Any] = {"label": spec["label"], "source": spec["source"]}
    src = spec["source"]
    if src == "none":                                      # metoda bez sondy (zero-shot)
        return {**out, "probe": False}
    if src == "summary":
        if "features" in spec:                             # baseline: jeden zestaw cech
            votes = summary_votes(summary, [spec["features"]])
            out["features"] = spec["features"]
        else:
            r = rule[spec["layer"]]
            votes = summary_votes(summary, [f"{spec['model']}_s{k}" for k in seeds], r["pool"], r["layer"])
            out.update(model=spec["model"], layer=r["layer"], pooling=r["pool"], readout="delta")
    elif src == "combined":
        votes, first = state_votes(states["combined"], [f"{spec['key']}_{k}" for k in seeds])
        model = "pre" if spec["key"] == "C" else "rand"
        out.update(set=spec["key"], model=model, layer=rule[model]["layer"], pooling=rule[model]["pool"],
                   readout="trinuc + delta", n_features=int(first["n_features"]))
    elif src == "abs":
        votes, first = state_votes(states["abs"], [f"{spec['key']}_{spec['model']}_s{k}" for k in seeds])
        out.update(set=spec["key"], model=spec["model"], layer=int(first["layer"]), blocks=list(first["blocks"]),
                   readout="absolute", n_features=int(first["n_features"]))
    else:
        raise ValueError(f"nieznane źródło metody: {src}")
    edge = {float(min(c_grid)), float(max(c_grid))}
    counts = Counter(votes)
    return {**out, "probe": True, "C": mode_C(votes), "n_votes": len(votes),
            "C_votes": {f"{c:g}": n for c, n in sorted(counts.items())},
            "C_edge_share": round(sum(n for c, n in counts.items() if c in edge) / len(votes), 3)}


def source_hashes(paths: dict[str, str], root: Path) -> dict[str, str]:
    """SHA-256 plików źródłowych (ścieżki względem repozytorium)."""
    return {str(rel): sha256_file(root / rel) for rel in paths.values()}


def build(cfg: dict[str, Any], root: Path = REPO_ROOT, today: str | None = None) -> dict[str, Any]:
    """Słownik prerejestracji: pola z TECHNICAL §13.3 + metody z parametrami + hipotezy + dowód pochodzenia."""
    p = prereg_params(cfg)
    rule = read_rule(root / p["layer_rule"])
    summary = pd.read_csv(root / p["sources"]["summary"])
    states = {k: json.loads((root / p["sources"][k]).read_text()) for k in ("combined", "abs")}
    c_grid = [float(c) for c in cfg["probe"]["C_grid"]]
    methods = {name: method_params(spec, list(p["seeds"]), rule, summary, states, c_grid)
               for name, spec in p["methods"].items()}
    main = methods[p["primary"]]
    files = {**p["sources"], "layer_rule": p["layer_rule"]}
    d = {
        "primary_model": main["label"], "layer": main.get("layer"), "pooling": main.get("pooling"),
        "C": main.get("C"), "threshold": p["threshold"], "primary_metric": p["primary_metric"],
        "secondary": list(p["secondary_metrics"]),
        "comparators": [methods[c]["label"] for c in p["comparators"]],
        "split": p["split"], "git_commit": git_commit(), "date": today or date.today().isoformat(),
        "primary": p["primary"], "comparator_ids": list(p["comparators"]),
        "extra_comparator_ids": list(p["extra_comparators"]), "seeds": list(p["seeds"]),
        "methods": methods, "alpha": float(p["alpha"]), "hypotheses": [dict(h) for h in p["hypotheses"]],
        "correction": p["correction"], "decision": p["decision"], "expectations": list(p["expectations"]),
        "descriptive": list(p["descriptive"]), "sensitivity": list(p["sensitivity"]),
        "limitations": list(p["limitations"]), "deviations": [dict(x) for x in p["deviations"]],
        "C_rule": "moda C z foldów zewnętrznych i seedów na S_main; remis → mniejsze C (reguła D3)",
        "C_grid": c_grid, "layer_rule": rule, "sources": source_hashes(files, root),
        "plan": "openspec/changes/e4-prereg/design.md (G1–G8)", "status": "prerejestracja — przed predykcjami dla T",
    }
    validate(d)
    return d


def validate(d: dict[str, Any]) -> None:
    """Kontrola gotowego słownika: pola TECHNICAL, metoda główna = sonda Δ `down` na `pre`, zgodność z regułą D3."""
    main, rule = d["methods"][d["primary"]], d["layer_rule"]["pre"]
    if (main.get("model"), main.get("readout"), main.get("pooling")) != ("pre", "delta", "down"):
        raise ValueError("metoda główna musi być sondą Δ `down` na modelach `pre` (TECHNICAL §10)")
    missing = [k for k in TECHNICAL_FIELDS if d.get(k) in (None, "", [])]
    if missing:
        raise ValueError(f"prerejestracja: brak pól z TECHNICAL §13.3: {missing}")
    validate_hypotheses(d["hypotheses"], d["methods"])
    if (main["layer"], main["pooling"], main["C"]) != (rule["layer"], rule["pool"], rule["C"]):
        raise ValueError(f"metoda główna {main['layer'], main['pooling'], main['C']} ≠ reguła D3 "
                         f"{rule['layer'], rule['pool'], rule['C']}")
    for name in d["comparator_ids"] + d["extra_comparator_ids"]:
        if name not in d["methods"]:
            raise ValueError(f"komparator `{name}` nie ma parametrów")
    if not any(h["role"] == "confirmatory" for h in d["hypotheses"]):
        raise ValueError("brak hipotezy potwierdzającej")
    if not d["limitations"] or not d["deviations"]:
        raise ValueError("prerejestracja musi zawierać ograniczenia i odstępstwa")


def _method_line(name: str, m: dict[str, Any]) -> str:
    if not m["probe"]:
        return f"| `{name}` | {m['label']} | — | — | — | — |"
    layer = m.get("layer", "—")
    votes = ", ".join(f"{c} ×{n}" for c, n in m["C_votes"].items())
    return (f"| `{name}` | {m['label']} | {layer} | {m.get('pooling', '—')} | {m['C']:g} | "
            f"{votes} (krawędź siatki: {m['C_edge_share']:.0%}) |")


def render_markdown(d: dict[str, Any]) -> str:
    """Wersja czytelna po polsku — ta sama treść co plik JSON."""
    L = [f"# Prerejestracja oceny na zbiorze T", "",
         f"Data: **{d['date']}** · commit `{d['git_commit']}` · plan: `{d['plan']}`", "",
         "Zapis sporządzony **przed** powstaniem jakichkolwiek predykcji dla zbioru T. Wszystkie parametry "
         "wynikają z walidacji krzyżowej na `S_main`; etykiety T są zaplombowane. Plik maszynowy: "
         "`results/prereg.json` (ta sama treść).", "",
         "## 1. Metoda główna", "",
         f"- **Model:** {d['primary_model']} (`{d['primary']}`)",
         f"- **Warstwa:** {d['layer']} · **pooling:** `{d['pooling']}` · **C:** {d['C']:g}",
         f"- **Próg:** {d['threshold']}",
         f"- **Metryka główna:** {d['primary_metric']} · dodatkowe: {', '.join(d['secondary'])}",
         f"- **Podział:** {d['split']}", "",
         "## 2. Metody i parametry sond końcowych", "",
         f"Reguła C: {d['C_rule']}. Siatka: {', '.join(f'{c:g}' for c in d['C_grid'])}.", "",
         "| Id | Metoda | Warstwa | Pooling | C | Głosy foldów |", "|---|---|---|---|---|---|"]
    L += [_method_line(n, m) for n, m in d["methods"].items()]
    L += ["", f"Komparatory metody głównej: {', '.join(f'`{c}`' for c in d['comparator_ids'])}; "
              f"dodatkowo raportowany: {', '.join(f'`{c}`' for c in d['extra_comparator_ids'])}.", "",
          "## 3. Hipotezy", "", f"Poziom istotności α = {d['alpha']:g}. {d['decision']}.", "",
          f"Korekta wielokrotności — {d['correction']}.", "",
          "| Id | Rola | Treść | Metoda | Kierunek | Komparator | Test |", "|---|---|---|---|---|---|---|"]
    for h in d["hypotheses"]:
        comp = "0,5" if h["comparator"] == CHANCE else f"`{h['comparator']}`"
        L.append(f"| **{h['id']}** | {ROLE_PL[h['role']]} | {h['statement']} | `{h['method']}` | "
                 f"{DIR_PL[h['direction']]} | {comp} | {h['test']} |")
    for title, key in (("4. Zapisane oczekiwania", "expectations"), ("5. Analizy opisowe (bez reguły decyzyjnej)", "descriptive"),
                       ("6. Analizy wrażliwości", "sensitivity"), ("7. Znane ograniczenia", "limitations")):
        L += ["", f"## {title}", ""] + [f"- {x}" for x in d[key]]
    L += ["", "Wszystko, co zostanie policzone na T poza punktami 1–6, ma w sprawozdaniu etykietę „eksploracyjne”.",
          "", "## 8. Odstępstwa od TECHNICAL", "", "| Data | Co | Powód |", "|---|---|---|"]
    L += [f"| {x['date']} | {x['what']} | {x['why']} |" for x in d["deviations"]]
    L += ["", "## 9. Dowód pochodzenia (SHA-256 plików źródłowych)", ""]
    L += [f"- `{f}`: `{h}`" for f, h in d["sources"].items()]
    return "\n".join(L) + "\n"


def write(d: dict[str, Any], json_path: Path, md_path: Path) -> None:
    """Zapis obu plików; istniejącej prerejestracji nie nadpisujemy (design G6)."""
    json_path, md_path = Path(json_path), Path(md_path)
    if json_path.exists():
        raise FileExistsError(f"{json_path} już istnieje — prerejestracji nie nadpisujemy (zmiana wymaga decyzji "
                              f"zespołu i wpisu w dzienniku)")
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(d, indent=1, ensure_ascii=False) + "\n")
    md_path.write_text(render_markdown(d))


def check_file(d: dict[str, Any], root: Path = REPO_ROOT) -> list[str]:
    """Lista niezgodności zapisanej prerejestracji z regułami i plikami źródłowymi (pusta = w porządku)."""
    problems: list[str] = []
    try:
        validate(d)
    except (ValueError, KeyError) as e:
        problems.append(f"walidacja: {e}")
    for rel, digest in d.get("sources", {}).items():
        f = root / rel
        if not f.exists():
            problems.append(f"brak pliku źródłowego {rel}")
        elif sha256_file(f) != digest:
            problems.append(f"plik źródłowy {rel} ma inną sumę SHA-256 niż w prerejestracji")
    return problems


def run(cfg: dict[str, Any], root: Path = REPO_ROOT, dry_run: bool = False,
        today: str | None = None) -> tuple[dict[str, Any], str]:
    """Buduje plan; bez `dry_run` zapisuje pliki (odmowa, gdy prerejestracja istnieje). Zwraca (słownik, tekst)."""
    p = prereg_params(cfg)
    json_path = root / p["out_json"]
    if not dry_run and json_path.exists():
        raise FileExistsError(f"{json_path} już istnieje — prerejestracji nie nadpisujemy")
    d = build(cfg, root, today)
    if not dry_run:
        write(d, json_path, root / p["out_md"])
    return d, render_markdown(d)
