"""Statystyka ewaluacji wariantów (TECHNICAL §14).

Czyste funkcje na tablicach: etykiety `y` (0 = łagodny B, 1 = chorobotwórczy P), wyniki `score`
(wyższy = bardziej chorobotwórczy) i geny `genes`. Moduł nie czyta plików ani modeli — dostaje
gotowe liczby z `probe.py`, baseline'ów albo testu czasowego.

Najważniejsza idea: **losujemy geny, nie warianty**. Warianty z jednego genu nie są niezależne
(podobna sekwencja, podobna klasa), więc bootstrap po wariantach dawałby zbyt wąskie przedziały
ufności. Gen wylosowany dwa razy wnosi wszystkie swoje warianty dwa razy.
"""

from __future__ import annotations

import warnings
from typing import Any, Sequence

import numpy as np
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    roc_auc_score,
)

# Wartości domyślne = sekcja `stats` w configs/default.yaml (test pilnuje zgodności).
N_BOOT = 1000
N_PERM = 10_000
BOOT_SEED = 0

#: Powyżej tego udziału pominiętych powtórzeń bootstrapu ostrzegamy, że CI może być obciążony.
MAX_SKIPPED_FRAC = 0.05


def stats_params(cfg: dict[str, Any]) -> dict[str, int]:
    """Parametry statystyki z configu: `n_boot`, `n_perm`, `seed`."""
    st = cfg["stats"]
    return {"n_boot": int(st["n_boot"]), "n_perm": int(st["n_perm"]), "seed": int(st["boot_seed"])}


# --- walidacja wejścia --------------------------------------------------------


def _check(y: Any, score: Any, genes: Any | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray | None]:
    """Zamienia wejście na tablice i sprawdza: równe długości, etykiety 0/1, obie klasy."""
    y = np.asarray(y)
    score = np.asarray(score, dtype=float)
    if y.ndim != 1 or score.shape != y.shape:
        raise ValueError(f"y i score muszą być wektorami tej samej długości ({y.shape} vs {score.shape})")
    if genes is not None:
        genes = np.asarray(genes)
        if genes.shape != y.shape:
            raise ValueError(f"genes ma inną długość niż y ({genes.shape} vs {y.shape})")
    if not np.isin(y, (0, 1)).all():
        raise ValueError("etykiety muszą być 0 (B) albo 1 (P)")
    y = y.astype(np.int64)
    if y.min() == y.max():
        raise ValueError("potrzebne są obie klasy (B i P) — AUC jest nieokreślone")
    if not np.isfinite(score).all():
        raise ValueError("score zawiera NaN albo nieskończoność")
    return y, score, genes


# --- AUC z grup remisów ----------------------------------------------------------
#
# AUC = P(wynik losowego P > wynik losowego B), remis liczy się jako 1/2 (Mann–Whitney).
# Wyniki sortujemy raz i zamieniamy na numer grupy remisów (`dense`). Wtedy dla dowolnej próby
# wariantów (także z powtórzeniami) wystarczy policzyć, ile B i ile P jest w każdej grupie
# (`bincount`) — bez ponownego sortowania. To robi z 1000 powtórzeń bootstrapu sekundy.


def _dense_ranks(score: np.ndarray) -> tuple[np.ndarray, int]:
    """Numer grupy remisów każdego wyniku (0 = najniższy) i liczba grup."""
    uniq, dense = np.unique(score, return_inverse=True)
    return dense.ravel(), len(uniq)


def _auc_from_counts(n_pos: np.ndarray, n_neg: np.ndarray) -> float:
    """AUC z liczności P i B w kolejnych grupach remisów; NaN, gdy brak jednej z klas."""
    total_pos, total_neg = n_pos.sum(), n_neg.sum()
    if total_pos == 0 or total_neg == 0:
        return float("nan")
    neg_below = np.cumsum(n_neg) - n_neg  # ile B ma wynik ściśle niższy niż ta grupa
    wins = (n_pos * neg_below).sum() + 0.5 * (n_pos * n_neg).sum()
    return float(wins / (total_pos * total_neg))


def _auc_sample(dense: np.ndarray, k: int, y: np.ndarray, idx: np.ndarray | None = None) -> float:
    """AUC dla próby `idx` (indeksy z powtórzeniami) albo całego zbioru."""
    d = dense if idx is None else dense[idx]
    yy = y if idx is None else y[idx]
    n_all = np.bincount(d, minlength=k)
    n_pos = np.bincount(d, weights=yy, minlength=k)
    return _auc_from_counts(n_pos, n_all - n_pos)


def auc(y: Any, score: Any) -> float:
    """ROC-AUC liczone z rang (zgodne z `sklearn.metrics.roc_auc_score`, także przy remisach)."""
    y, score, _ = _check(y, score)
    dense, k = _dense_ranks(score)
    return _auc_sample(dense, k, y)


# --- metryki punktowe (§14.1, §14.6) --------------------------------------------


def classification_metrics(y: Any, score: Any, genes: Any, pred: Any | None = None) -> dict[str, Any]:
    """ROC-AUC, PR-AUC i liczności; z decyzjami `pred` (0/1) także macro-F1, BA i macierz pomyłek.

    Bez `pred` pola decyzyjne są `None`: próg ustala sonda (`predict()`, §12), nie ta funkcja.
    Macierz pomyłek: `[[TN, FP], [FN, TP]]` (wiersze = prawda, kolumny = decyzja; 0 = B, 1 = P).
    """
    y, score, genes = _check(y, score, genes)
    out: dict[str, Any] = {
        "auc": float(roc_auc_score(y, score)),
        "pr_auc": float(average_precision_score(y, score)),
        "macro_f1": None,
        "balanced_accuracy": None,
        "confusion": None,
        "n": int(len(y)),
        "n_genes": int(len(np.unique(genes))),
        "n_B": int((y == 0).sum()),
        "n_P": int((y == 1).sum()),
    }
    if pred is not None:
        pred = np.asarray(pred)
        if pred.shape != y.shape or not np.isin(pred, (0, 1)).all():
            raise ValueError("pred musi być wektorem 0/1 tej samej długości co y")
        out["macro_f1"] = float(f1_score(y, pred, average="macro"))
        out["balanced_accuracy"] = float(balanced_accuracy_score(y, pred))
        out["confusion"] = confusion_matrix(y, pred, labels=[0, 1]).tolist()
    return out


# --- bootstrap po genach (§14.2) -------------------------------------------------


class GeneBootstrap:
    """Próby genów dla bootstrapu: przygotowane raz, w pełni wyznaczone przez `seed`.

    Kolejność losowań zależy tylko od ziarna i listy genów. Dlatego CI metody A, CI metody B i
    porównanie A vs B (z tym samym ziarnem) używają **tych samych** prób — liczby w tabelach
    są ze sobą spójne. Własny generator (`default_rng`) = niezależność od globalnego stanu losowości.
    """

    def __init__(self, genes: Any, n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> None:
        names, codes = np.unique(np.asarray(genes), return_inverse=True)
        codes = codes.ravel()
        self.gene_names = names
        self.n_boot = int(n_boot)
        # Warianty posortowane po genie: każdy gen to ciągły wycinek `order[start : start + count]`.
        self._order = np.argsort(codes, kind="stable")
        self._counts = np.bincount(codes, minlength=len(names))
        self._starts = np.concatenate(([0], np.cumsum(self._counts)[:-1]))
        rng = np.random.default_rng(seed)
        #: draws[b] = numery genów wylosowanych (ze zwracaniem) w powtórzeniu b
        self.draws = rng.integers(0, len(names), size=(self.n_boot, len(names)), dtype=np.int32)

    def indices(self, b: int) -> np.ndarray:
        """Indeksy wariantów powtórzenia `b`: wszystkie warianty każdego wylosowanego genu."""
        d = self.draws[b]
        lens = self._counts[d]
        out_starts = np.concatenate(([0], np.cumsum(lens)[:-1]))
        pos = np.repeat(self._starts[d] - out_starts, lens) + np.arange(lens.sum())
        return self._order[pos]


def _boot_aucs(gb: GeneBootstrap, y: np.ndarray, score: np.ndarray) -> np.ndarray:
    """AUC w każdym powtórzeniu; NaN tam, gdzie próba ma tylko jedną klasę."""
    dense, k = _dense_ranks(score)
    return np.array([_auc_sample(dense, k, y, gb.indices(b)) for b in range(gb.n_boot)])


def _warn_skipped(n_skipped: int, n_boot: int) -> None:
    if n_skipped > MAX_SKIPPED_FRAC * n_boot:
        warnings.warn(
            f"bootstrap: pominięto {n_skipped}/{n_boot} powtórzeń z jedną klasą — "
            "za mało genów z obiema klasami, CI może być obciążony",
            UserWarning,
            stacklevel=3,
        )


def bootstrap_auc(y: Any, score: Any, genes: Any, n_boot: int = N_BOOT, seed: int = BOOT_SEED) -> dict[str, Any]:
    """AUC z 95% przedziałem ufności z bootstrapu po genach (§14.2).

    Powtórzenia z jedną klasą są pomijane (AUC nieokreślone) i liczone w `n_skipped`.
    `boot_aucs` (tablica, NaN = pominięte) służy do kontroli; nie zapisujemy jej do raportów.
    """
    y, score, genes = _check(y, score, genes)
    gb = GeneBootstrap(genes, n_boot, seed)
    aucs = _boot_aucs(gb, y, score)
    valid = aucs[~np.isnan(aucs)]
    n_skipped = int(len(aucs) - len(valid))
    _warn_skipped(n_skipped, n_boot)
    lo, hi = np.percentile(valid, [2.5, 97.5]) if len(valid) else (np.nan, np.nan)
    return {
        "auc": auc(y, score),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "n_valid": int(len(valid)),
        "n_skipped": n_skipped,
        "n_boot": int(n_boot),
        "seed": int(seed),
        "boot_aucs": aucs,
    }


# --- porównanie sparowane (§14.3) ---------------------------------------------------


def paired_bootstrap(
    y: Any, score_a: Any, score_b: Any, genes: Any, n_boot: int = N_BOOT, seed: int = BOOT_SEED
) -> dict[str, Any]:
    """ΔAUC = AUC(A) − AUC(B) na tych samych wylosowanych genach w każdym powtórzeniu (§14.3).

    p = min(1, 2 × min(udział Δ ≤ 0, udział Δ ≥ 0)). Gdy wszystkie Δ są po jednej stronie zera,
    wzór daje p = 0 — to tylko znaczy, że p < `p_floor` = 1 / liczba ważnych powtórzeń
    (w tekście: „p < 0,001” przy 1000 powtórzeń).
    """
    y, score_a, genes = _check(y, score_a, genes)
    _, score_b, _ = _check(y, score_b, genes)
    gb = GeneBootstrap(genes, n_boot, seed)
    deltas = _boot_aucs(gb, y, score_a) - _boot_aucs(gb, y, score_b)
    valid = deltas[~np.isnan(deltas)]
    n_skipped = int(len(deltas) - len(valid))
    _warn_skipped(n_skipped, n_boot)
    if len(valid) == 0:
        raise ValueError("żadne powtórzenie nie zawierało obu klas")
    lo, hi = np.percentile(valid, [2.5, 97.5])
    p = min(1.0, 2 * min(float(np.mean(valid <= 0)), float(np.mean(valid >= 0))))
    return {
        "delta": float(valid.mean()),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "p": p,
        "p_floor": 1.0 / len(valid),
        "auc_a": auc(y, score_a),
        "auc_b": auc(y, score_b),
        "n_valid": int(len(valid)),
        "n_skipped": n_skipped,
        "n_boot": int(n_boot),
        "seed": int(seed),
        "deltas": deltas,
    }


# --- test permutacyjny (§14.5) -------------------------------------------------------


def permutation_test(y: Any, score: Any, n_perm: int = N_PERM, seed: int = BOOT_SEED,
                     return_dist: bool = False) -> dict[str, Any]:
    """p = (1 + #{AUC_perm ≥ AUC_obs}) / (1 + n_perm) dla permutacji etykiet wariantów (§14.5).

    Generator jest inny niż w bootstrapie (ziarno rozszerzone o 1), więc permutacje i próby genów
    nie są ze sobą skorelowane. p nigdy nie jest zerem: najmniejsza wartość to 1 / (1 + n_perm).
    """
    y, score, _ = _check(y, score)
    dense, k = _dense_ranks(score)
    n_all = np.bincount(dense, minlength=k)
    observed = _auc_sample(dense, k, y)
    rng = np.random.default_rng([seed, 1])
    hits, dist = 0, np.empty(n_perm if return_dist else 0)
    for i in range(n_perm):
        n_pos = np.bincount(dense, weights=rng.permutation(y), minlength=k)
        a = _auc_from_counts(n_pos, n_all - n_pos)
        if a >= observed - 1e-12:  # tolerancja na błąd zaokrągleń
            hits += 1
        if return_dist:
            dist[i] = a
    out = {"auc": observed, "p": (1 + hits) / (1 + n_perm), "n_perm": int(n_perm), "seed": int(seed)}
    if return_dist:  # rozkład AUC z permutacji — do wykresu F3; wynik domyślny bez zmian
        out["perm_aucs"] = dist
    return out


# --- agregacja seedów (§14.6) ---------------------------------------------------------


def seed_summary(values: Sequence[float]) -> dict[str, float | int]:
    """Średnia ± odchylenie standardowe z próby (ddof = 1: 3 seedy to próba możliwych przebiegów)."""
    v = np.asarray(values, dtype=float)
    return {
        "mean": float(v.mean()),
        "sd": float(v.std(ddof=1)) if len(v) > 1 else float("nan"),
        "n": int(len(v)),
    }


# --- e4-probe-layers: wspólny bootstrap wielu par, jednoczesny CI, klasyfikacja (plan D2–D5) ---


def paired_bootstrap_multi(
    y: Any, scores_a: Sequence[Any], scores_b: Sequence[Any], genes: Any,
    n_boot: int = N_BOOT, seed: int = BOOT_SEED,
) -> dict[str, Any]:
    """Δ = średnia_k [AUC(A_k) − AUC(B_k)] na tych samych genach w każdym powtórzeniu (plan D2).

    Służy H1: A_k = `pre_s<k>`, B_k = `rand_s<k>`. Dla K = 1 wynik jest identyczny z
    `paired_bootstrap`. `deltas_k` (powtórzenia × K) i `delta_k` (średnie) to Δ każdej pary z tych
    samych prób — do tabeli „trzy seedy osobno” i porównania rozrzutu seedów z SE bootstrapu.
    """
    if len(scores_a) != len(scores_b) or len(scores_a) == 0:
        raise ValueError("potrzebna ta sama, niezerowa liczba wyników A i B")
    y, _, genes = _check(y, scores_a[0], genes)
    checked_a = [_check(y, s, genes)[1] for s in scores_a]
    checked_b = [_check(y, s, genes)[1] for s in scores_b]
    gb = GeneBootstrap(genes, n_boot, seed)
    deltas_k = np.column_stack([_boot_aucs(gb, y, a) - _boot_aucs(gb, y, b) for a, b in zip(checked_a, checked_b)])
    deltas = deltas_k.mean(axis=1)
    valid_mask = ~np.isnan(deltas)
    valid = deltas[valid_mask]
    n_skipped = int(len(deltas) - len(valid))
    _warn_skipped(n_skipped, n_boot)
    if len(valid) == 0:
        raise ValueError("żadne powtórzenie nie zawierało obu klas")
    lo, hi = np.percentile(valid, [2.5, 97.5])
    p = min(1.0, 2 * min(float(np.mean(valid <= 0)), float(np.mean(valid >= 0))))
    return {
        "delta": float(valid.mean()), "ci_low": float(lo), "ci_high": float(hi),
        "p": p, "p_floor": 1.0 / len(valid),
        "delta_k": [float(v) for v in deltas_k[valid_mask].mean(axis=0)],
        "auc_a": [auc(y, a) for a in checked_a], "auc_b": [auc(y, b) for b in checked_b],
        "n_valid": int(len(valid)), "n_skipped": n_skipped, "n_boot": int(n_boot), "seed": int(seed),
        "deltas": deltas, "deltas_k": deltas_k,
    }


def simultaneous_ci(deltas_boot: Any, point: Any, level: float = 0.95) -> dict[str, Any]:
    """Jednoczesne CI dla L porównań naraz (statystyka maksimum; plan D3).

    Pojedynczy CI 95% dla każdej z 6 warstw osobno daje łącznie ok. 26% szans, że któraś „wyjdzie”
    przypadkiem. Tu szukamy jednej stałej c takiej, że w 95% powtórzeń bootstrapu WSZYSTKIE
    standaryzowane odchylenia |Δ_b,l − Δ̂_l| / SE_l są ≤ c. CI_l = Δ̂_l ± c·SE_l, a p_l
    (skorygowane) = udział powtórzeń z maksimum ≥ |Δ̂_l| / SE_l.
    """
    D = np.asarray(deltas_boot, dtype=float)
    point = np.asarray(point, dtype=float)
    D = D[~np.isnan(D).any(axis=1)]
    se = D.std(axis=0, ddof=1)
    safe = np.where(se > 0, se, 1.0)
    T = (np.abs(D - point) / safe * (se > 0)).max(axis=1)
    crit = float(np.quantile(T, level)) if (se > 0).any() else 0.0
    z = np.where(se > 0, np.abs(point) / safe, np.where(point == 0, 0.0, np.inf))
    p_adj = np.array([1.0 if zi == 0 else float(np.mean(T >= zi)) for zi in z])
    return {
        "ci_low": point - crit * se, "ci_high": point + crit * se, "crit": crit, "se": se,
        "p_adj": p_adj, "p_floor": 1.0 / len(D), "n_valid": int(len(D)),
    }


def classify_effect(delta: float, ci_low: float, ci_high: float, seeds_agree: bool = True,
                    margin: float = 0.02) -> str:
    """Etykieta efektu wg progów planu analizy (D5); kierunek ujemny opisany symetrycznie.

    Kolejność ma znaczenie: najpierw istotność (CI nie zawiera 0), potem równoważność.
    Seedy niezgodne co do znaku → zawsze „nierozstrzygnięte”.
    """
    if not seeds_agree:
        return "nierozstrzygnięte"
    if ci_low > 0:
        return "praktycznie istotne" if delta >= margin else "istotne, ale małe"
    if ci_high < 0:
        return "praktycznie istotne (ujemne)" if delta <= -margin else "istotne, ale małe (ujemne)"
    if ci_low > -margin and ci_high < margin:
        return "≈"
    return "nierozstrzygnięte"
