"""Sonda (probing) — regresja logistyczna z walidacją krzyżową po genach (TECHNICAL §12).

Pytanie, na które odpowiada sonda: czy z cech wariantu (reprezentacji z warstwy modelu albo cech
baseline'u) da się *liniowo* odczytać, czy wariant jest chorobotwórczy? Sonda jest celowo prosta:
jeśli odczyt się udaje, informacja jest w cechach, a nie została „wymyślona” przez silny klasyfikator.

Każdy wariant dostaje predykcję **out-of-fold** (OOF): przewiduje go model, który nigdy nie
widział ani jego, ani żadnego wariantu z tego samego genu. C (siła regularyzacji) też wybieramy
bez foldu testowego — inaczej informacja z testu przeciekłaby do wyniku.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from wyrocznia import metrics as M

# Wartości domyślne = sekcja `probe` w configs/default.yaml (test pilnuje zgodności).
C_GRID = [1e-6, 1e-5, 1e-4, 0.001, 0.01, 0.1, 1.0]  # plan analizy D1 (2026-11-15)
INNER_FOLDS = 3
MAX_ITER = 2000


@dataclass
class ProbeResult:
    """Wynik sondy: tabela predykcji OOF (kolejność = wejście) i podsumowanie (wiersz tabeli T2)."""

    oof: pd.DataFrame
    summary: dict[str, Any]


def probe_params(cfg: dict[str, Any] | None) -> dict[str, Any]:
    """Parametry sondy i bootstrapu z configu (albo wartości domyślne)."""
    if cfg is None:
        return {"C_grid": list(C_GRID), "inner_folds": INNER_FOLDS, "max_iter": MAX_ITER,
                "n_boot": M.N_BOOT, "seed": M.BOOT_SEED}
    p = cfg["probe"]
    st = M.stats_params(cfg)
    return {"C_grid": [float(c) for c in p["C_grid"]], "inner_folds": int(p["inner_folds"]),
            "max_iter": int(p["max_iter"]), "n_boot": st["n_boot"], "seed": st["seed"]}


# --- walidacja wejścia (D5) -----------------------------------------------------------


def _validate(X: Any, y: np.ndarray, genes: np.ndarray, folds: np.ndarray, ids: np.ndarray) -> None:
    """Głośny błąd zamiast cicho zawyżonego wyniku."""
    n = X.shape[0]
    if not (len(y) == len(genes) == len(folds) == len(ids) == n):
        raise ValueError(f"niezgodne długości: X {n}, y {len(y)}, genes {len(genes)}, folds {len(folds)}, ids {len(ids)}")
    values = X.data if sp.issparse(X) else X
    if not np.isfinite(values).all():
        raise ValueError("cechy zawierają NaN albo nieskończoność")
    if not np.isin(y, (0, 1)).all():
        raise ValueError("etykiety muszą być 0 (B) albo 1 (P)")
    # Podział musi być genowy: gen w dwóch foldach = model widział „krewnych” wariantu testowego.
    per_gene = pd.Series(folds).groupby(pd.Series(genes)).nunique()
    bad = per_gene[per_gene > 1]
    if len(bad):
        raise ValueError(f"podział nie jest genowy: geny w więcej niż jednym foldzie, np. {list(bad.index[:5])}")
    for k in np.unique(folds):
        yk = y[folds == k]
        if yk.min() == yk.max():
            raise ValueError(f"fold {k} nie zawiera obu klas — AUC foldu nieokreślone")


# --- model (D6) ---------------------------------------------------------------------------


def _make_model(C: float, sparse: bool, max_iter: int) -> Pipeline:
    """Standaryzacja + regresja logistyczna ze zrównoważonymi wagami klas (S_main ma 5,6 B na 1 P).

    Dla macierzy rzadkiej nie odejmujemy średniej (zniszczyłoby to rzadkość, §11.2); przy wyrazie
    wolnym w regresji i tak nie zmienia to modelu.
    """
    return Pipeline([
        ("scale", StandardScaler(with_mean=not sparse)),
        ("logreg", LogisticRegression(C=C, class_weight="balanced", max_iter=max_iter)),
    ])


def _fit(model: Pipeline, X: Any, y: np.ndarray, counter: list[int]) -> Pipeline:
    """Dopasowanie z liczeniem ostrzeżeń o braku zbieżności (D7) zamiast ich ukrywania."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        model.fit(X, y)
    counter[0] += sum(issubclass(w.category, ConvergenceWarning) for w in caught)
    return model


# --- wybór C (D3) ----------------------------------------------------------------------------


def _select_C(X: Any, y: np.ndarray, genes: np.ndarray, p: dict[str, Any], sparse: bool, counter: list[int]) -> float:
    """C z siatki według średniego ROC-AUC z wewnętrznego GroupKFold po genach.

    Dostaje WYŁĄCZNIE dane treningowe zewnętrznego foldu. Remis → mniejsze C (silniejsza
    regularyzacja, prostsza sonda). GroupKFold bez tasowania jest deterministyczny.
    """
    splits = list(GroupKFold(n_splits=p["inner_folds"]).split(X, y, groups=genes))
    best_C, best_auc = None, -np.inf
    for C in sorted(p["C_grid"]):  # rosnąco: przy remisie zostaje mniejsze C
        aucs = []
        for tr, va in splits:
            if y[va].min() == y[va].max():
                continue  # wewnętrzny fold z jedną klasą nic nie mówi o AUC
            m = _fit(_make_model(C, sparse, p["max_iter"]), X[tr], y[tr], counter)
            aucs.append(roc_auc_score(y[va], m.predict_proba(X[va])[:, 1]))
        mean_auc = float(np.mean(aucs)) if aucs else -np.inf
        if mean_auc > best_auc + 1e-12:
            best_C, best_auc = C, mean_auc
    return float(best_C if best_C is not None else min(p["C_grid"]))


def count_edge_folds(C_per_fold: list[float], grid: list[float]) -> int:
    """W ilu foldach wybrane C leży na krawędzi siatki (min albo max) — sygnał, że optimum może być poza nią."""
    lo, hi = min(grid), max(grid)
    return int(sum(np.isclose(c, lo) or np.isclose(c, hi) for c in C_per_fold))


# --- protokół (§12) ------------------------------------------------------------------------------


def run_probe(
    X: Any,
    y: Any,
    genes: Any,
    folds: Any,
    ids: Any | None = None,
    C: float | None = None,
    cfg: dict[str, Any] | None = None,
) -> ProbeResult:
    """Sonda z predykcjami OOF po genach.

    X:     cechy (N × d), gęste (np. warstwa modelu) albo `scipy.sparse` (k-mery)
    y:     etykiety 0/1; genes: gen wariantu; folds: fold z `S_main` (rozłączne genowo)
    ids:   identyfikatory wariantów (domyślnie 0…N−1)
    C:     None → wybór z `probe.C_grid` w każdym foldzie; liczba → stałe C (§12 p. 4)
    """
    p = probe_params(cfg)
    sparse = sp.issparse(X)
    X = X.tocsr().astype(np.float64) if sparse else np.asarray(X, dtype=np.float64)  # float16 z ekstrakcji → float64
    y = np.asarray(y).astype(np.int64)
    genes = np.asarray(genes)
    folds = np.asarray(folds)
    ids = np.arange(len(y)) if ids is None else np.asarray(ids)
    _validate(X, y, genes, folds, ids)

    score = np.full(len(y), np.nan)
    pred = np.full(len(y), -1, dtype=np.int64)
    counter = [0]
    C_per_fold, auc_per_fold = [], []
    for k in np.unique(folds):
        test = folds == k
        train = ~test
        # Od tej linii fold k jest nietykalny aż do predykcji: C i skalowanie tylko z foldów ≠ k.
        C_k = float(C) if C is not None else _select_C(X[train], y[train], genes[train], p, sparse, counter)
        model = _fit(_make_model(C_k, sparse, p["max_iter"]), X[train], y[train], counter)
        score[test] = model.predict_proba(X[test])[:, 1]
        pred[test] = model.predict(X[test])
        C_per_fold.append(C_k)
        auc_per_fold.append(float(roc_auc_score(y[test], score[test])))

    oof = pd.DataFrame({"variation_id": ids, "gene": genes, "label": y, "fold": folds, "score": score, "pred": pred})

    # AUC główny z połączonych OOF (D4); per fold tylko do kontroli.
    boot = M.bootstrap_auc(y, score, genes, n_boot=p["n_boot"], seed=p["seed"])
    point = M.classification_metrics(y, score, genes, pred=pred)
    summary = {
        "auc": boot["auc"], "ci_low": boot["ci_low"], "ci_high": boot["ci_high"],
        "pr_auc": point["pr_auc"], "macro_f1": point["macro_f1"],
        "balanced_accuracy": point["balanced_accuracy"], "confusion": point["confusion"],
        "n": point["n"], "n_genes": point["n_genes"], "n_B": point["n_B"], "n_P": point["n_P"],
        "C_per_fold": C_per_fold, "auc_per_fold": auc_per_fold,
        "auc_fold_mean": float(np.mean(auc_per_fold)),
        "n_conv_warnings": counter[0],
        "C_edge_folds": count_edge_folds(C_per_fold, p["C_grid"]),
        "n_boot": boot["n_boot"], "boot_seed": boot["seed"],
    }
    return ProbeResult(oof=oof, summary=summary)


# --- wczytanie cech i zapis wyników (07_probe.py; OpenSpec e3-baselines) -------------------------


def load_features(
    features_dir: str | Path,
    set_name: str,
    expected_ids: Any,
    pool: str | None = None,
    layer: int | None = None,
) -> Any:
    """Macierz cech zbioru `set_name` z katalogu `features/<źródło>/`.

    Baseline: `<set>.npz` (rzadka) albo `<set>.npy` (gęsta). Model (§10): `<set>_<pool>.npy` o
    kształcie (N, 7, 256) → warstwa `layer`. Jeśli jest `<set>_ids.npy`, musi być identyczny z
    `expected_ids` (kolejność wierszy `S_main`) — cechy jednego wariantu z etykietą innego to
    najgroźniejszy cichy błąd, więc wolimy się zatrzymać.
    """
    d = Path(features_dir)
    expected_ids = np.asarray(expected_ids)
    if pool is not None:
        f = d / f"{set_name}_{pool}.npy"
        if not f.exists():
            raise FileNotFoundError(f"brak cech modelu: {f}")
        if layer is None:
            raise ValueError("dla cech modelu podaj warstwę (layer)")
        X = np.asarray(np.load(f, mmap_mode="r")[:, layer, :])
    elif (d / f"{set_name}.npz").exists():
        X = sp.load_npz(d / f"{set_name}.npz").tocsr()
    elif (d / f"{set_name}.npy").exists():
        X = np.load(d / f"{set_name}.npy")
    else:
        raise FileNotFoundError(f"brak cech {set_name} w {d}")

    if X.shape[0] != len(expected_ids):
        raise ValueError(f"cechy mają {X.shape[0]} wierszy, a zbiór {len(expected_ids)}")
    ids_file = d / f"{set_name}_ids.npy"
    if ids_file.exists() and not np.array_equal(np.load(ids_file), expected_ids):
        raise ValueError(f"{ids_file}: inna kolejność wariantów niż w tabeli zbioru — cechy nie pasują do etykiet")
    return X


def oof_filename(features: str, pool: str | None = None, layer: int | None = None) -> str:
    """`oof_<źródło>.parquet` (baseline) albo `oof_<źródło>_<pool>_L<l>.parquet` (model), §12 p. 5."""
    return f"oof_{features}.parquet" if pool is None else f"oof_{features}_{pool}_L{layer}.parquet"


def save_oof(result: ProbeResult, out_dir: str | Path, features: str, pool: str | None = None,
             layer: int | None = None) -> Path:
    """Zapis tabeli predykcji OOF do `results/probe/`."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    path = out / oof_filename(features, pool, layer)
    result.oof.to_parquet(path, index=False)
    return path


SUMMARY_COLUMNS = [
    "features", "pool", "layer", "auc", "ci_low", "ci_high", "auc_fold_mean", "pr_auc", "macro_f1",
    "balanced_accuracy", "n", "n_genes", "n_B", "n_P", "C_per_fold", "n_conv_warnings", "n_boot",
    "git_commit", "date", "C_edge_folds",
]


def summary_row(result: ProbeResult, features: str, pool: str | None = None, layer: int | None = None,
                git_commit: str = "", run_date: str | None = None) -> dict[str, Any]:
    """Jeden wiersz tabeli T2 (`results/probe/summary.csv`)."""
    s = result.summary
    row = {k: s[k] for k in SUMMARY_COLUMNS if k in s}
    row.update({
        "features": features,
        "pool": pool or "",
        "layer": "" if layer is None else int(layer),
        "C_per_fold": " ".join(f"{c:g}" for c in s["C_per_fold"]),
        "C_edge_folds": int(s.get("C_edge_folds", 0)),
        "git_commit": git_commit,
        "date": run_date or date.today().isoformat(),
    })
    return {k: row[k] for k in SUMMARY_COLUMNS}


def _summary_key(df: pd.DataFrame) -> pd.Series:
    """Klucz kombinacji (źródło, pool, warstwa) odporny na puste pola i `4.0` vs `4` po wczytaniu CSV."""
    pool = df["pool"].fillna("").astype(str)
    layer = df["layer"].apply(lambda v: "" if pd.isna(v) or v == "" else str(int(float(v))))
    return df["features"].astype(str) + "|" + pool + "|" + layer


def update_summary(path: str | Path, row: dict[str, Any]) -> pd.DataFrame:
    """Dopisuje wiersz do `summary.csv`; ta sama kombinacja zastępuje stary wiersz (tabela = ostatnie wyniki)."""
    path = Path(path)
    new = pd.DataFrame([row], columns=SUMMARY_COLUMNS)
    if path.exists():
        old = pd.read_csv(path)
        old = old[~_summary_key(old).isin(_summary_key(new))]
        new = pd.concat([old, new], ignore_index=True)
    new = new.assign(_k=_summary_key(new)).sort_values("_k").drop(columns="_k")
    path.parent.mkdir(parents=True, exist_ok=True)
    new.to_csv(path, index=False)
    return new


# --- pomijanie gotowych kombinacji (07b_layers_s.py) -------------------------------------------------------


RunKey = tuple  # (źródło cech, pool | None, warstwa | None)


def _state_key(features: str, pool: str | None, layer: int | None) -> str:
    return oof_filename(features, pool, layer)


def mark_done(state: dict[str, Any], features: str, pool: str | None, layer: int | None, grid: list[float]) -> None:
    """Zapamiętuje, że kombinację policzono z daną siatką C (stan zapisuje skrypt w `run_state.json`)."""
    state[_state_key(features, pool, layer)] = [float(c) for c in grid]


def pending_runs(out_dir: str | Path, keys: list[RunKey], grid: list[float], state: dict[str, Any],
                 force: bool = False) -> list[RunKey]:
    """Kombinacje do policzenia: brak pliku OOF albo policzone z inną siatką C (albo `force`)."""
    if force:
        return list(keys)
    grid = [float(c) for c in grid]
    out = Path(out_dir)
    return [k for k in keys
            if not (out / oof_filename(*k)).exists() or state.get(_state_key(*k)) != grid]
