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
C_GRID = [0.001, 0.01, 0.1, 1.0]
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
        "n_boot": boot["n_boot"], "boot_seed": boot["seed"],
    }
    return ProbeResult(oof=oof, summary=summary)
