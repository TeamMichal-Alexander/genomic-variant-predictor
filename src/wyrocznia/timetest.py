"""Predykcje dla zbioru T (OpenSpec `e8-predict-t`, capability `timetest-predictions`).

Plan: `openspec/changes/e8-predict-t/design.md` (T1–T9), TECHNICAL §13.4.

Ten moduł nie czyta etykiet T. Korzysta wyłącznie z okien, identyfikatorów i cech T oraz ze
zbiorów z etykietami z 2023 roku (`S_main`, `S_all`).
"""

from __future__ import annotations

import json
import subprocess
from datetime import date
from pathlib import Path
from typing import Any

import pandas as pd

from . import prereg as PR
from .utils import REPO_ROOT, git_commit, resolve_path, sha256_file

REQUIRED = ("addendum_json", "addendum_md", "addendum_tag", "prereg_json", "prereg_tag", "summary", "out_dir",
            "extra_set", "sensitivity", "rehearsal", "scores", "predictions_content", "errors", "observations",
            "post_unblinding")
SENSITIVITY = ("site", "stars", "varsplit")
NO_HYPOTHESES = ("Aneks nie dodaje i nie zmienia żadnej hipotezy; results/prereg.json pozostaje bez zmian. "
                 "Doprecyzowuje parametry analiz, które TECHNICAL §13.6 wymienia bez parametrów, oraz sposób "
                 "wykonania predykcji.")


# ---------------------------------------------------------------- konfiguracja

def timetest_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `timetest` konfiguracji z kontrolą kluczy."""
    if "timetest" not in cfg:
        raise KeyError("brak sekcji `timetest` w konfiguracji")
    p = cfg["timetest"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"sekcja `timetest`: brak kluczy {missing}")
    miss = [k for k in SENSITIVITY if k not in p["sensitivity"]]
    if miss:
        raise KeyError(f"sekcja `timetest.sensitivity`: brak analiz {miss}")
    if not 0 < float(p["rehearsal"]["tolerance"]) < 0.1:
        raise ValueError("próg próby generalnej musi leżeć w (0; 0,1)")
    return p


# ---------------------------------------------------------------- git

def file_matches_tag(rel_path: str, tag: str, root: Path = REPO_ROOT) -> bool:
    """Czy plik na dysku jest bajt w bajt równy wersji pod tagiem Git (błąd, gdy taga lub pliku w tagu nie ma)."""
    r = subprocess.run(["git", "show", f"{tag}:{rel_path}"], cwd=root, capture_output=True)
    if r.returncode != 0:
        raise RuntimeError(f"brak `{rel_path}` pod tagiem `{tag}`: {r.stderr.decode().strip()}")
    return r.stdout == (root / rel_path).read_bytes()


# ---------------------------------------------------------------- aneks

def site_C(summary: pd.DataFrame, model: str, seeds: list[int], pool: str, layer: int) -> dict[str, Any]:
    """C dla sond na innym poolingu — ta sama reguła co w prerejestracji (moda z foldów i seedów)."""
    votes = PR.summary_votes(summary, [f"{model}_s{k}" for k in seeds], pool, layer)
    counts: dict[str, int] = {}
    for v in sorted(votes):
        counts[f"{v:g}"] = counts.get(f"{v:g}", 0) + 1
    return {"C": PR.mode_C(votes), "C_votes": counts, "n_votes": len(votes)}


def set_counts(processed: Path) -> dict[str, int]:
    """Liczności zbiorów do podziału wariantowego (bez etykiet T — tylko identyfikatory i geny)."""
    s_all = pd.read_parquet(processed / "S_all.parquet", columns=["variation_id", "gene"])
    s_main = pd.read_parquet(processed / "S_main.parquet", columns=["variation_id"])
    t = pd.read_parquet(processed / "T_ids.parquet", columns=["variation_id", "gene"])
    extra = s_all[~s_all["variation_id"].isin(s_main["variation_id"])]
    return {"n_S_all": int(len(s_all)), "n_S_main": int(len(s_main)), "n_extra": int(len(extra)),
            "n_extra_in_T_genes": int(extra["gene"].isin(set(t["gene"])).sum()), "n_T": int(len(t)),
            "n_shared_variants_S_all_T": int(s_all["variation_id"].isin(t["variation_id"]).sum())}


def build_addendum(cfg: dict[str, Any], root: Path = REPO_ROOT, today: str | None = None,
                   counts: dict[str, int] | None = None) -> dict[str, Any]:
    """Słownik aneksu: parametry analiz wrażliwości + zasady wykonania predykcji; bez hipotez."""
    p = timetest_params(cfg)
    prereg_path = root / p["prereg_json"]
    if not prereg_path.exists():
        raise FileNotFoundError(f"brak prerejestracji {prereg_path} — aneks powstaje dopiero po niej")
    prereg = json.loads(prereg_path.read_text())
    main = prereg["methods"][prereg["primary"]]
    summary = pd.read_csv(root / p["summary"])
    sens = p["sensitivity"]
    site = {"statement": sens["site"]["statement"], "pooling": sens["site"]["pool"], "layer": int(main["layer"]),
            "models": {m: site_C(summary, m, list(prereg["seeds"]), sens["site"]["pool"], int(main["layer"]))
                       for m in sens["site"]["models"]}}
    methods = {}
    for name in sens["varsplit"]["methods"]:
        if name not in prereg["methods"] or not prereg["methods"][name]["probe"]:
            raise ValueError(f"podział wariantowy: `{name}` nie jest metodą z sondą w prerejestracji")
        m = prereg["methods"][name]
        methods[name] = {"label": m["label"], "layer": m.get("layer"), "C": m["C"]}
    counts = counts if counts is not None else set_counts(resolve_path(cfg, "processed", root))
    if counts["n_shared_variants_S_all_T"] != 0:
        raise ValueError("S_all i T mają wspólne warianty — podział wariantowy niedopuszczalny")
    d = {
        "type": "aneks do prerejestracji", "number": 1, "date": today or date.today().isoformat(),
        "git_commit": git_commit(), "statement": NO_HYPOTHESES, "hypotheses": [],
        "prereg": {"file": p["prereg_json"], "tag": p["prereg_tag"], "sha256": sha256_file(prereg_path),
                   "date": prereg["date"]},
        "sensitivity": {
            "site": site,
            "stars": {"statement": sens["stars"]["statement"], "min_stars": int(sens["stars"]["min_stars"]),
                      "applied_at": "ewaluacja (podzbiór T)", "extra_predictions": False},
            "varsplit": {"statement": sens["varsplit"]["statement"], "caveat": sens["varsplit"]["caveat"],
                         "train_set": "S_all", "methods": methods, "counts": counts},
        },
        "rehearsal": {"statement": p["rehearsal"]["statement"], "tolerance": float(p["rehearsal"]["tolerance"])},
        "scores": list(p["scores"]), "predictions_content": list(p["predictions_content"]),
        "errors": list(p["errors"]), "observations": list(p["observations"]),
        "post_unblinding": list(p["post_unblinding"]),
        "sources": {p["summary"]: sha256_file(root / p["summary"])},
        "plan": "openspec/changes/e8-predict-t/design.md (T1–T9)",
    }
    validate_addendum(d)
    return d


def validate_addendum(d: dict[str, Any]) -> None:
    """Aneks nie może nieść hipotez i musi wskazywać niezmienioną prerejestrację."""
    if d.get("hypotheses"):
        raise ValueError("aneks nie może zawierać hipotez")
    for k in ("statement", "prereg", "sensitivity", "rehearsal", "scores", "predictions_content", "errors",
              "observations", "post_unblinding", "git_commit", "date"):
        if not d.get(k):
            raise ValueError(f"aneks: brak pola `{k}`")
    miss = [k for k in SENSITIVITY if k not in d["sensitivity"]]
    if miss:
        raise ValueError(f"aneks: brak analiz wrażliwości {miss}")
    if d["sensitivity"]["stars"]["extra_predictions"]:
        raise ValueError("analiza `stars` nie może wymagać dodatkowych predykcji")


def render_addendum(d: dict[str, Any]) -> str:
    """Wersja czytelna aneksu po polsku."""
    s, pr = d["sensitivity"], d["prereg"]
    L = [f"# Aneks nr {d['number']} do prerejestracji oceny na zbiorze T", "",
         f"Data: **{d['date']}** · commit `{d['git_commit']}` · plan: `{d['plan']}`", "",
         f"**{d['statement']}**", "",
         f"Prerejestracja: `{pr['file']}` (tag `{pr['tag']}`, data {pr['date']}), SHA-256 `{pr['sha256']}`.",
         "Aneks sporządzony przed ekstrakcją cech T dla odczytu bezwzględnego i przed jakimikolwiek "
         "predykcjami dla T. Hipotezy: **bez zmian** (lista hipotez aneksu jest pusta).", "",
         "## 1. Analizy wrażliwości (TECHNICAL §13.6)", "",
         f"### 1.1 Pooling `{s['site']['pooling']}`", "", s["site"]["statement"] + ".", "",
         "| Model | Warstwa | C | Głosy foldów |", "|---|---|---|---|"]
    for m, v in s["site"]["models"].items():
        votes = ", ".join(f"{c} ×{n}" for c, n in v["C_votes"].items())
        L.append(f"| `{m}_s0..s2` | {s['site']['layer']} | {v['C']:g} | {votes} |")
    c = s["varsplit"]["counts"]
    L += ["", "### 1.2 Tylko `stars ≥ 2`", "", s["stars"]["statement"] + ".", "",
          "### 1.3 Podział wariantowy", "", s["varsplit"]["statement"] + ".", "",
          f"Zbiór uczący: `S_all` = {c['n_S_all']} wariantów (`S_main` {c['n_S_main']} + {c['n_extra']} dodatkowych, "
          f"z czego {c['n_extra_in_T_genes']} w genach T). Wspólnych wariantów z T: {c['n_shared_variants_S_all_T']}.",
          "", "| Metoda | Warstwa | C (z prerejestracji) |", "|---|---|---|"]
    L += [f"| `{n}` — {m['label']} | {m['layer'] if m['layer'] is not None else '—'} | {m['C']:g} |"
          for n, m in s["varsplit"]["methods"].items()]
    L += ["", f"Zastrzeżenie: {s['varsplit']['caveat']}.", "",
          "## 2. Próba generalna na `S_main`", "", d["rehearsal"]["statement"] + ".", "",
          f"**Próg zgodności: |różnica AUC| ≤ {d['rehearsal']['tolerance']:.3f} dla każdej metody.**"]
    for title, key in (("3. Definicja wyników", "scores"), ("4. Zawartość pliku predykcji", "predictions_content"),
                       ("5. Błędy — zatrzymują pracę", "errors"),
                       ("6. Obserwacje — tylko do raportu, nie zmieniają metody", "observations"),
                       ("7. Błąd wykryty po odsłonięciu etykiet", "post_unblinding")):
        L += ["", f"## {title}", ""] + [f"- {x}" for x in d[key]]
    L += ["", "## 8. Dowód pochodzenia", ""] + [f"- `{f}`: `{h}`" for f, h in d["sources"].items()]
    return "\n".join(L) + "\n"


def write_addendum(d: dict[str, Any], json_path: Path, md_path: Path) -> None:
    """Zapis aneksu; istniejącego nie nadpisujemy."""
    json_path, md_path = Path(json_path), Path(md_path)
    if json_path.exists():
        raise FileExistsError(f"{json_path} już istnieje — aneksu nie nadpisujemy")
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(d, indent=1, ensure_ascii=False) + "\n")
    md_path.write_text(render_addendum(d))


def check_addendum(d: dict[str, Any], root: Path = REPO_ROOT) -> list[str]:
    """Niezgodności zapisanego aneksu: walidacja, zmieniona prerejestracja, zmienione źródła."""
    problems: list[str] = []
    try:
        validate_addendum(d)
    except ValueError as e:
        problems.append(f"walidacja: {e}")
    f = root / d["prereg"]["file"]
    if not f.exists() or sha256_file(f) != d["prereg"]["sha256"]:
        problems.append("results/prereg.json ma inną sumę SHA-256 niż zapisana w aneksie")
    for rel, digest in d.get("sources", {}).items():
        if not (root / rel).exists() or sha256_file(root / rel) != digest:
            problems.append(f"plik źródłowy {rel} ma inną sumę SHA-256 niż w aneksie")
    return problems


def run_addendum(cfg: dict[str, Any], root: Path = REPO_ROOT, dry_run: bool = False, today: str | None = None,
                 counts: dict[str, int] | None = None) -> tuple[dict[str, Any], str]:
    """Etap `addendum`: buduje aneks; bez `dry_run` zapisuje oba pliki (odmowa, gdy aneks istnieje)."""
    p = timetest_params(cfg)
    json_path = root / p["addendum_json"]
    if not dry_run and json_path.exists():
        raise FileExistsError(f"{json_path} już istnieje — aneksu nie nadpisujemy")
    d = build_addendum(cfg, root, today, counts)
    if not dry_run:
        write_addendum(d, json_path, root / p["addendum_md"])
    return d, render_addendum(d)
