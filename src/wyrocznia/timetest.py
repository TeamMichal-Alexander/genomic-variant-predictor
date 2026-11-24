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


# ================================================================ zbiory i przeciek

import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

from . import absread as R  # noqa: E402
from . import combined as CB  # noqa: E402
from . import probe as P  # noqa: E402

TRAIN_MAIN, TRAIN_ALL, TEST = "S_main", "S_all", "T"


def extra_table(s_all: pd.DataFrame, s_main: pd.DataFrame) -> pd.DataFrame:
    """Zbiór dodatkowy X = `S_all` minus `S_main` (kolejność jak w `S_all`), do podziału wariantowego."""
    x = s_all[~s_all["variation_id"].isin(s_main["variation_id"])].reset_index(drop=True)
    if len(x) + len(s_main) != len(s_all):
        raise ValueError("S_main nie jest podzbiorem S_all — zbiór dodatkowy źle zdefiniowany")
    return x


def load_tables(processed: Path) -> dict[str, pd.DataFrame]:
    """Tabele zbiorów: `S_main`, `T` (bez etykiet) i zbiór dodatkowy `X`."""
    s_main = pd.read_parquet(processed / "S_main.parquet")
    s_all = pd.read_parquet(processed / "S_all.parquet")
    return {"S_main": s_main, "T": pd.read_parquet(processed / "T_ids.parquet"), "X": extra_table(s_all, s_main)}


def assert_no_leak(train: pd.DataFrame, test: pd.DataFrame, gene_disjoint: bool, what: str) -> None:
    """Zbiór uczący i T: zero wspólnych wariantów; w podziale genowym także zero wspólnych genów."""
    if "label" in test.columns:
        raise ValueError(f"{what}: tabela T zawiera etykiety — niedozwolone przed ewaluacją")
    shared = set(train["variation_id"]) & set(test["variation_id"])
    if shared:
        raise ValueError(f"{what}: {len(shared)} wspólnych wariantów zbioru uczącego i T")
    if gene_disjoint:
        g = set(train["gene"]) & set(test["gene"])
        if g:
            raise ValueError(f"{what}: {len(g)} wspólnych genów zbioru uczącego i T")


# ================================================================ metody i macierze

def probe_specs(prereg: dict[str, Any], addendum: dict[str, Any]) -> list[dict[str, Any]]:
    """Lista sond końcowych: metody z prerejestracji + analizy wrażliwości z aneksu.

    Każda pozycja: `name` (kolumna w pliku predykcji), `kind`, parametry bloku cech, `C`,
    `seeds` (lista albo [None] dla baseline'ów), `train` (zbiór uczący), `group`.
    """
    seeds = list(prereg["seeds"])
    specs: list[dict[str, Any]] = []
    for name, m in prereg["methods"].items():
        if not m["probe"]:
            continue
        base = {"name": name, "method": name, "C": float(m["C"]), "train": TRAIN_MAIN, "group": "prereg"}
        if m["source"] == "summary" and "features" in m:
            specs.append({**base, "kind": "baseline", "features": m["features"], "seeds": [None]})
        elif m["source"] == "summary":
            specs.append({**base, "kind": "model", "model": m["model"], "pool": m["pooling"], "layer": int(m["layer"]),
                          "seeds": seeds})
        elif m["source"] == "combined":
            specs.append({**base, "kind": "combined", "set": m["set"], "seeds": seeds})
        elif m["source"] == "abs":
            specs.append({**base, "kind": "abs", "model": m["model"], "blocks": list(m["blocks"]), "seeds": seeds})
        else:
            raise ValueError(f"metoda {name}: nieznane źródło {m['source']}")
    site = addendum["sensitivity"]["site"]
    for model, v in site["models"].items():
        specs.append({"name": f"sens_site_{model}", "method": None, "kind": "model", "model": model,
                      "pool": site["pooling"], "layer": int(site["layer"]), "C": float(v["C"]), "seeds": seeds,
                      "train": TRAIN_MAIN, "group": "sens_site"})
    by_name = {s["name"]: s for s in specs}
    for name, v in addendum["sensitivity"]["varsplit"]["methods"].items():
        src = by_name[name]
        if float(v["C"]) != src["C"]:
            raise ValueError(f"podział wariantowy `{name}`: C w aneksie ≠ C w prerejestracji")
        specs.append({**src, "name": f"sens_varsplit_{name}", "train": TRAIN_ALL, "group": "sens_varsplit"})
    return specs


def extra_block_path(feat_dir: Path, extra: str, pool: str, layer: int) -> Path:
    return Path(feat_dir) / f"{extra}_{pool}_L{layer}.npy"


def load_extra_block(feat_dir: Path, extra: str, pool: str, layer: int, ids: Any) -> np.ndarray:
    """Cechy modelu dla zbioru dodatkowego: jedna warstwa (N, d) + kontrola kolejności wariantów."""
    f, ids_f = extra_block_path(feat_dir, extra, pool, layer), Path(feat_dir) / f"{extra}_ids.npy"
    if not f.exists() or not ids_f.exists():
        raise FileNotFoundError(f"brak cech zbioru dodatkowego: {f}")
    if not np.array_equal(np.load(ids_f), np.asarray(ids)):
        raise ValueError(f"{ids_f}: inna kolejność wariantów niż w tabeli zbioru — blok {f.name}")
    return np.load(f)


def method_matrix(spec: dict[str, Any], seed: int | None, set_name: str, ids: Any, feat_root: Path,
                  cfg: dict[str, Any], rule: dict[str, tuple[str, int]], extra: str) -> Any:
    """Macierz cech jednej sondy na zbiorze `set_name` (S_main, T albo zbiór dodatkowy), z kontrolą ids."""
    feat_root, kind = Path(feat_root), spec["kind"]
    try:
        if kind == "baseline":
            return P.load_features(feat_root / spec["features"], set_name, ids)
        if kind == "model":
            d = feat_root / f"{spec['model']}_s{seed}"
            if set_name == extra:
                return load_extra_block(d, extra, spec["pool"], spec["layer"], ids)
            return P.load_features(d, set_name, ids, pool=spec["pool"], layer=spec["layer"])
        if kind == "combined":
            blocks = CB.expand_sets(cfg["combined"]["sets"], rule, [seed])[f"{spec['set']}_{seed}"]
            return CB.stack_blocks(feat_root, blocks, ids, set_name)
        if kind == "abs":
            a = cfg["abs_readout"]
            return R.build_matrix(feat_root, f"{spec['model']}_s{seed}", spec["blocks"], ids, a["offsets"],
                                  a["trinuc_features"], set_name)
    except ValueError as e:
        raise ValueError(f"sonda `{spec['name']}` (seed {seed}, zbiór {set_name}): {e}") from e
    raise ValueError(f"nieznany rodzaj sondy: {kind}")


def vstack(a: Any, b: Any) -> Any:
    """Połączenie wierszy dwóch macierzy cech (rzadkich albo gęstych)."""
    if sp.issparse(a) or sp.issparse(b):
        return sp.vstack([sp.csr_matrix(a), sp.csr_matrix(b)], format="csr")
    return np.vstack([np.asarray(a), np.asarray(b)])


# ================================================================ sonda końcowa

def _as_float64(X: Any) -> Any:
    return X.tocsr().astype(np.float64) if sp.issparse(X) else np.asarray(X, dtype=np.float64)


def fit_final(X: Any, y: Any, C: float, max_iter: int) -> tuple[Any, int]:
    """Sonda końcowa: ten sam potok co w walidacji krzyżowej, stałe C, całość zbioru uczącego.

    Standaryzacja jest dopasowana tylko na `X` (zbiór uczący). Zwraca (model, liczba ostrzeżeń zbieżności).
    """
    X, y = _as_float64(X), np.asarray(y).astype(np.int64)
    if X.shape[0] != len(y):
        raise ValueError(f"{X.shape[0]} wierszy cech, a {len(y)} etykiet")
    if set(np.unique(y)) != {0, 1}:
        raise ValueError("zbiór uczący musi zawierać obie klasy 0/1")
    counter = [0]
    model = P._fit(P._make_model(float(C), sp.issparse(X), int(max_iter)), X, y, counter)
    return model, counter[0]


def proba(model: Any, X: Any) -> np.ndarray:
    """Prawdopodobieństwo klasy P."""
    return model.predict_proba(_as_float64(X))[:, 1]


def export_coefs(model: Any) -> dict[str, np.ndarray]:
    """Parametry sondy do zapisu: standaryzacja + współczynniki regresji."""
    sc, lr = model.named_steps["scale"], model.named_steps["logreg"]
    mean = sc.mean_ if sc.with_mean else np.zeros(0)
    return {"mean": np.asarray(mean, dtype=np.float64), "scale": np.asarray(sc.scale_, dtype=np.float64),
            "coef": np.asarray(lr.coef_[0], dtype=np.float64), "intercept": np.asarray(lr.intercept_, dtype=np.float64)}


def score_from_coefs(co: dict[str, np.ndarray], X: Any) -> np.ndarray:
    """Wynik odtworzony z zapisanych parametrów (kontrola pliku predykcji)."""
    X = _as_float64(X)
    if sp.issparse(X):
        z = X.multiply(1.0 / co["scale"]).tocsr() @ co["coef"]
    else:
        Z = X - co["mean"] if co["mean"].size else X
        z = (Z / co["scale"]) @ co["coef"]
    return 1.0 / (1.0 + np.exp(-(np.asarray(z).ravel() + float(co["intercept"][0]))))


# ================================================================ próba generalna

def rehearse(X: Any, y: Any, folds: Any, C: float, max_iter: int) -> tuple[np.ndarray, int]:
    """Każdy fold przewidziany sondą końcową uczoną na pozostałych foldach (stałe C) → wyniki OOF."""
    X, y, folds = _as_float64(X), np.asarray(y).astype(np.int64), np.asarray(folds)
    score, warn = np.full(len(y), np.nan), 0
    for k in np.unique(folds):
        te = folds == k
        model, w = fit_final(X[~te], y[~te], C, max_iter)
        score[te] = proba(model, X[te])
        warn += w
    return score, warn


def reference_auc(spec: dict[str, Any], seed: int | None, summary: pd.DataFrame,
                  states: dict[str, dict[str, Any]]) -> float:
    """AUC tej samej sondy z walidacji krzyżowej zapisane w `results/` (zagnieżdżony wybór C)."""
    kind = spec["kind"]
    if kind == "baseline":
        rows = summary[summary["features"] == spec["features"]]
    elif kind == "model":
        rows = summary[(summary["features"] == f"{spec['model']}_s{seed}") & (summary["pool"] == spec["pool"])
                       & (summary["layer"] == spec["layer"])]
    elif kind == "combined":
        return float(states["combined"][f"{spec['set']}_{seed}"]["summary"]["auc"])
    else:
        key = next(k for k, v in states["abs"].items()
                   if k.endswith(f"_{spec['model']}_s{seed}") and v["blocks"] == spec["blocks"]
                   and v["C_grid"] == states["grid"])
        return float(states["abs"][key]["summary"]["auc"])
    if len(rows) != 1:
        raise ValueError(f"brak wyniku odniesienia dla sondy {spec['name']} seed {seed}")
    return float(rows.iloc[0]["auc"])


def rehearsal_verdict(rows: list[dict[str, Any]], tolerance: float) -> dict[str, Any]:
    """Próba zaliczona, gdy |AUC próby − AUC walidacji krzyżowej| ≤ próg dla każdej metody."""
    for r in rows:
        r["diff"] = r["auc_rehearsal"] - r["auc_cv"]
        r["ok"] = bool(abs(r["diff"]) <= tolerance)
    return {"tolerance": tolerance, "passed": bool(rows) and all(r["ok"] for r in rows), "methods": rows}


def run_rehearsal(specs: list[dict[str, Any]], tables: dict[str, pd.DataFrame], feat_root: Path,
                  cfg: dict[str, Any], rule: dict, extra: str, summary: pd.DataFrame, states: dict,
                  tolerance: float, log: Any = None) -> dict[str, Any]:
    """Próba generalna dla wszystkich sond uczonych na `S_main` (podziału wariantowego nie da się tak sprawdzić)."""
    s = tables["S_main"]
    ids, y, folds = s["variation_id"].to_numpy(), s["label"].to_numpy(), s["fold"].to_numpy()
    max_iter, rows = int(cfg["probe"]["max_iter"]), []
    for spec in specs:
        if spec["train"] != TRAIN_MAIN:
            continue
        a_reh, a_cv, warn = [], [], 0
        for seed in spec["seeds"]:
            score, w = rehearse(method_matrix(spec, seed, "S_main", ids, feat_root, cfg, rule, extra), y, folds,
                                spec["C"], max_iter)
            a_reh.append(float(roc_auc_score(y, score)))
            a_cv.append(reference_auc(spec, seed, summary, states))
            warn += w
        rows.append({"name": spec["name"], "C": spec["C"], "auc_rehearsal": float(np.mean(a_reh)),
                     "auc_cv": float(np.mean(a_cv)), "per_seed_rehearsal": a_reh, "per_seed_cv": a_cv,
                     "n_conv_warnings": warn})
        if log:
            log(f"  {spec['name']:<22} C {spec['C']:<7g} próba {rows[-1]['auc_rehearsal']:.4f}  "
                f"CV {rows[-1]['auc_cv']:.4f}  różnica {rows[-1]['auc_rehearsal'] - rows[-1]['auc_cv']:+.4f}")
    return rehearsal_verdict(rows, tolerance)


# ================================================================ predykcje

def check_scores(name: str, score: np.ndarray, probe: bool = True) -> None:
    """Błędy zatrzymujące: wartości puste; wynik sondy poza (0, 1)."""
    if not np.all(np.isfinite(score)):
        raise ValueError(f"{name}: wartości puste lub nieskończone w wynikach")
    if probe and not (np.all(score > 0.0) and np.all(score < 1.0)):
        raise ValueError(f"{name}: wynik sondy poza przedziałem (0, 1)")


def zero_shot(feat_root: Path, model: str, seeds: list[int], set_name: str, ids: Any) -> dict[str, np.ndarray]:
    """−LLR `seq` (kolumna 1 pliku LLR) dla każdego seeda — znak z TECHNICAL §11.3."""
    out = {}
    for k in seeds:
        d = Path(feat_root) / f"{model}_s{k}"
        if not np.array_equal(np.load(d / f"{set_name}_ids.npy"), np.asarray(ids)):
            raise ValueError(f"{d}: inna kolejność wariantów niż lista zbioru {set_name} — blok LLR")
        out[f"s{k}"] = -np.load(d / f"{set_name}_llr.npy")[:, 1].astype(np.float64)
    return out


def predict_all(specs: list[dict[str, Any]], tables: dict[str, pd.DataFrame], feat_root: Path, cfg: dict[str, Any],
                rule: dict, extra: str, llr_method: str | None, seeds: list[int], threshold: float = 0.5,
                log: Any = None) -> tuple[pd.DataFrame, dict[str, dict[str, np.ndarray]], dict[str, Any]]:
    """Sondy końcowe i wyniki dla T. Zwraca (tabela predykcji, współczynniki sond, obserwacje do raportu)."""
    s, t, x = tables["S_main"], tables["T"], tables["X"]
    assert_no_leak(s, t, True, "podział genowy (S_main)")
    s_all = pd.concat([s[["variation_id", "gene", "label"]], x[["variation_id", "gene", "label"]]], ignore_index=True)
    assert_no_leak(s_all, t, False, "podział wariantowy (S_all)")
    ids = {"S_main": s["variation_id"].to_numpy(), "T": t["variation_id"].to_numpy(), "X": x["variation_id"].to_numpy()}
    y = {TRAIN_MAIN: s["label"].to_numpy(), TRAIN_ALL: s_all["label"].to_numpy()}
    max_iter = int(cfg["probe"]["max_iter"])
    cols: dict[str, np.ndarray] = {}
    coefs: dict[str, dict[str, np.ndarray]] = {}
    obs: dict[str, Any] = {"methods": {}, "n_conv_warnings": 0}
    for spec in specs:
        per_seed, train_means = [], []
        for seed in spec["seeds"]:
            Xtr = method_matrix(spec, seed, "S_main", ids["S_main"], feat_root, cfg, rule, extra)
            if spec["train"] == TRAIN_ALL:
                Xtr = vstack(Xtr, method_matrix(spec, seed, extra, ids["X"], feat_root, cfg, rule, extra))
            Xte = method_matrix(spec, seed, "T", ids["T"], feat_root, cfg, rule, extra)
            if Xte.shape[0] != len(t) or Xte.shape[1] != Xtr.shape[1]:
                raise ValueError(f"{spec['name']}: kształt cech T {Xte.shape} nie pasuje do zbioru uczącego {Xtr.shape}")
            model, w = fit_final(Xtr, y[spec["train"]], spec["C"], max_iter)
            sc = proba(model, Xte)
            tag = spec["name"] if seed is None else f"{spec['name']}_s{seed}"
            check_scores(tag, sc)
            coefs[tag] = export_coefs(model)
            per_seed.append(sc)
            train_means.append(float(proba(model, Xtr).mean()))
            obs["n_conv_warnings"] += w
            if seed is not None:
                cols[f"score_{tag}"] = sc
        mean = np.mean(per_seed, axis=0)
        cols[f"score_{spec['name']}"] = mean
        cols[f"pred_{spec['name']}"] = (mean >= threshold).astype(np.int8)
        obs["methods"][spec["name"]] = {
            "mean_score_T": float(mean.mean()), "mean_score_train": float(np.mean(train_means)),
            "share_pred_P_T": float((mean >= threshold).mean()),
            "seed_corr_T": ([float(np.corrcoef(per_seed[i], per_seed[j])[0, 1])
                             for i in range(len(per_seed)) for j in range(i + 1, len(per_seed))]),
        }
        if log:
            log(f"  {spec['name']:<24} C {spec['C']:<7g} średni wynik T {mean.mean():.3f} "
                f"(uczący {np.mean(train_means):.3f}), udział P {(mean >= threshold).mean():.3f}")
    if llr_method:
        z = zero_shot(feat_root, "pre", seeds, "T", ids["T"])
        for k, v in z.items():
            check_scores(f"{llr_method}_{k}", v, probe=False)
            cols[f"score_{llr_method}_{k}"] = v
        cols[f"score_{llr_method}"] = np.mean(list(z.values()), axis=0)
    names = [f"score_{sp_['name']}" for sp_ in specs] + ([f"score_{llr_method}"] if llr_method else [])
    obs["method_corr_T"] = {f"{a}|{b}": float(np.corrcoef(cols[a], cols[b])[0, 1])
                            for i, a in enumerate(names) for b in names[i + 1:]}
    df = pd.DataFrame({"variation_id": ids["T"], "gene": t["gene"].to_numpy(), **{c: cols[c] for c in sorted(cols)}})
    if df.isna().any().any() or len(df) != len(t):
        raise ValueError("plik predykcji: wartości puste albo zła liczba wierszy")
    return df, coefs, obs


def trinuc_shift(feat_root: Path, features: str, ids_s: Any, ids_t: Any) -> dict[str, float]:
    """Obserwacja: różnica rozkładu klas trinukleotydu T wobec `S_main` (odległość całkowitej wariacji)."""
    a = CB.trinuc_class(P.load_features(Path(feat_root) / features, "S_main", ids_s))
    b = CB.trinuc_class(P.load_features(Path(feat_root) / features, "T", ids_t))
    n = int(max(a.max(), b.max())) + 1
    pa, pb = np.bincount(a, minlength=n) / len(a), np.bincount(b, minlength=n) / len(b)
    return {"total_variation": float(0.5 * np.abs(pa - pb).sum()), "n_classes": n}


def expected_columns(specs: list[dict[str, Any]], llr_method: str | None, seeds: list[int]) -> list[str]:
    """Kolumny, które musi mieć plik predykcji."""
    cols = ["variation_id", "gene"]
    for sp_ in specs:
        cols += [f"score_{sp_['name']}", f"pred_{sp_['name']}"]
        cols += [f"score_{sp_['name']}_s{k}" for k in sp_["seeds"] if k is not None]
    if llr_method:
        cols += [f"score_{llr_method}"] + [f"score_{llr_method}_s{k}" for k in seeds]
    return cols


def save_models(coefs: dict[str, dict[str, np.ndarray]], out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for name, co in coefs.items():
        np.savez(out_dir / f"{name}.npz", **co)


def load_model_coefs(path: Path) -> dict[str, np.ndarray]:
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def write_manifest(out_dir: Path, predictions: Path, files: dict[str, Path], params: list[dict[str, Any]],
                   extra: dict[str, Any], root: Path = REPO_ROOT) -> dict[str, Any]:
    """Manifest: suma pliku predykcji, sumy plików wejściowych, parametry sond, commit i data."""
    m = {"predictions": {"file": str(predictions.relative_to(root)), "sha256": sha256_file(predictions)},
         "inputs": {k: sha256_file(v) for k, v in sorted(files.items())},
         "probes": params, "git_commit": git_commit(), "date": date.today().isoformat(), **extra}
    (out_dir / "manifest.json").write_text(json.dumps(m, indent=1, ensure_ascii=False) + "\n")
    return m


def check_manifest(manifest: dict[str, Any], root: Path = REPO_ROOT) -> list[str]:
    """Niezgodności: plik predykcji zmieniony po zapisie manifestu."""
    f = root / manifest["predictions"]["file"]
    if not f.exists():
        return [f"brak pliku predykcji {f}"]
    return [] if sha256_file(f) == manifest["predictions"]["sha256"] else [
        "plik predykcji ma inną sumę SHA-256 niż w manifeście"]


def gate(cfg: dict[str, Any], root: Path = REPO_ROOT, check_tags: bool = True) -> tuple[dict, dict, dict]:
    """Warunki wstępne etapu predykcji (T7): aneks, niezmieniona prerejestracja, zaliczona próba generalna."""
    p = timetest_params(cfg)
    add_path = root / p["addendum_json"]
    if not add_path.exists():
        raise FileNotFoundError(f"brak aneksu {add_path} — najpierw etap `addendum`")
    addendum = json.loads(add_path.read_text())
    problems = check_addendum(addendum, root)
    if problems:
        raise ValueError("aneks niezgodny: " + "; ".join(problems))
    if check_tags:
        for rel, tag in ((p["prereg_json"], p["prereg_tag"]), (p["addendum_json"], p["addendum_tag"])):
            if not file_matches_tag(rel, tag, root):
                raise ValueError(f"{rel} na dysku różni się od wersji pod tagiem `{tag}`")
    reh_path = root / p["out_dir"] / "rehearsal.json"
    if not reh_path.exists():
        raise FileNotFoundError(f"brak wyniku próby generalnej {reh_path} — najpierw etap `rehearsal`")
    reh = json.loads(reh_path.read_text())
    if not reh.get("passed"):
        raise ValueError("próba generalna niezaliczona — predykcje wstrzymane do wyjaśnienia w dzienniku")
    return json.loads((root / p["prereg_json"]).read_text()), addendum, reh
