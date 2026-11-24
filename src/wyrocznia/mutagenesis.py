"""Mutageneza in silico (OpenSpec `e10-mutagenesis-figures`, capability `in-silico-mutagenesis`).

Plan: `openspec/changes/e10-mutagenesis-figures/design.md` (M1–M6), TECHNICAL §15.

Analiza OPISOWA: jak zmienia się wynik sondy głównej, gdy w pobliżu wariantu zamienimy jedną
literę jednocześnie w oknie REF i ALT. Moduł nie zna ścieżki pliku etykiet — wybór wariantów
dostaje etykiety od skryptu 09. Niczego nie uczy: wynik liczony jest z zapisanych współczynników.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd

REQUIRED = ("out_dir", "selected", "classes", "n_per_class", "seed", "flank", "base_tolerance", "groups")
CATEGORY = {(1, 1): "TP", (0, 0): "TN", (0, 1): "FP", (1, 0): "FN"}      # (etykieta, predykcja)
LETTERS = "ACGT"
N_CODE = 4
NOTE = "analiza opisowa — bez reguły decyzyjnej, bez testów (design M5)"


def mut_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Sekcja `mutagenesis` konfiguracji z kontrolą kluczy."""
    if "mutagenesis" not in cfg:
        raise KeyError("brak sekcji `mutagenesis` w konfiguracji")
    p = cfg["mutagenesis"]
    missing = [k for k in REQUIRED if k not in p]
    if missing:
        raise KeyError(f"sekcja `mutagenesis`: brak kluczy {missing}")
    bad = [c for c in p["classes"] if c not in CATEGORY.values()]
    if bad:
        raise ValueError(f"nieznane kategorie {bad}")
    return p


# ---------------------------------------------------------------- wybór wariantów (M1)

def categories(y: Any, pred: Any) -> np.ndarray:
    """Kategoria trafności każdego wariantu: TP, TN, FP, FN (klasa dodatnia = chorobotwórczy)."""
    y, pred = np.asarray(y).astype(int), np.asarray(pred).astype(int)
    if y.shape != pred.shape or not (np.isin(y, (0, 1)).all() and np.isin(pred, (0, 1)).all()):
        raise ValueError("etykiety i predykcje muszą być wektorami 0/1 tej samej długości")
    return np.array([CATEGORY[(a, b)] for a, b in zip(y, pred)])


def select_variants(table: pd.DataFrame, y: Any, pred: Any, classes: list[str], n_per_class: int,
                    seed: int) -> pd.DataFrame:
    """Po `n_per_class` wariantów z każdej kategorii: losowo z ziarnem, najwyżej jeden na gen.

    Kategorie w podanej kolejności; w kategorii tasowanie generatorem `[seed, numer kategorii]`;
    brane kolejno warianty, których gen nie został jeszcze wybrany (w żadnej kategorii).
    """
    cat = categories(y, pred)
    genes = table["gene"].to_numpy()
    used: set[Any] = set()
    picked: list[int] = []
    for ci, c in enumerate(classes):
        idx = np.flatnonzero(cat == c)
        order = np.random.default_rng([int(seed), ci]).permutation(idx)
        got = 0
        for i in order:
            if genes[i] in used:
                continue
            used.add(genes[i])
            picked.append(int(i))
            got += 1
            if got == n_per_class:
                break
        if got < n_per_class:
            raise ValueError(f"kategoria {c}: tylko {got} wariantów w różnych genach, potrzeba {n_per_class}")
    out = table.iloc[picked].reset_index(drop=True).copy()
    out["category"] = cat[picked]
    out["label_2026"] = np.asarray(y).astype(int)[picked]
    return out


# ---------------------------------------------------------------- zamiany i okna (M2)

def substitutions(window: np.ndarray, var_index: int, flank: int) -> list[tuple[int, int]]:
    """Lista (przesunięcie, litera): pozycje wariant ± flank bez pozycji wariantu, 3 litery ≠ referencyjna.

    Pozycji z literą N nie zamieniamy i N nie wstawiamy.
    """
    window = np.asarray(window)
    if var_index - flank < 0 or var_index + flank >= len(window):
        raise ValueError("zakres zamian wychodzi poza okno")
    subs = []
    for off in range(-flank, flank + 1):
        ref = int(window[var_index + off])
        if off == 0 or ref == N_CODE:
            continue
        subs += [(off, b) for b in range(4) if b != ref]
    return subs


def mutated_windows(window: np.ndarray, var_index: int, subs: list[tuple[int, int]]) -> np.ndarray:
    """Okna REF: wiersz 0 = bez zamiany, dalej po jednym na zamianę. Okno ALT powstaje w ekstrakcji
    przez podstawienie litery ALT w pozycji wariantu — więc ta sama zamiana trafia do REF i ALT."""
    out = np.repeat(np.asarray(window)[None, :], len(subs) + 1, axis=0).copy()
    for r, (off, b) in enumerate(subs, start=1):
        out[r, var_index + off] = b
    return out


def build_batch(windows: np.ndarray, alts: np.ndarray, var_index: int, flank: int) -> dict[str, np.ndarray]:
    """Wszystkie okna wszystkich wariantów w jednej tablicy + indeksy do rozplatania wyniku."""
    W, A, vid, offs, lets = [], [], [], [], []
    for v, (w, a) in enumerate(zip(np.asarray(windows), np.asarray(alts))):
        subs = substitutions(w, var_index, flank)
        m = mutated_windows(w, var_index, subs)
        if not np.all(m[:, var_index] == w[var_index]):
            raise ValueError("zamiana dotknęła pozycji wariantu")
        W.append(m)
        A.append(np.full(len(m), a, dtype=alts.dtype))
        vid.append(np.full(len(m), v))
        offs.append(np.array([0] + [s[0] for s in subs]))
        lets.append(np.array([-1] + [s[1] for s in subs]))
    return {"windows": np.concatenate(W), "alt": np.concatenate(A), "variant": np.concatenate(vid),
            "offset": np.concatenate(offs), "letter": np.concatenate(lets)}


def group_scores(batch: dict[str, np.ndarray], feature_fns: list[Callable[[np.ndarray, np.ndarray], np.ndarray]],
                 score_fns: list[Callable[[np.ndarray], np.ndarray]]) -> np.ndarray:
    """Wynik grupy = średnia po seedach: cechy z modelu seeda k → wynik sondy seeda k (bez uczenia)."""
    if len(feature_fns) != len(score_fns) or not feature_fns:
        raise ValueError("po jednym modelu i jednej sondzie na seed")
    per_seed = [np.asarray(sc(ft(batch["windows"], batch["alt"])), dtype=np.float64)
                for ft, sc in zip(feature_fns, score_fns)]
    return np.mean(per_seed, axis=0)


def check_base(base: np.ndarray, expected: np.ndarray, ids: Any, tol: float, what: str) -> float:
    """Wynik bazowy policzony na nowo musi być równy wynikowi z pliku predykcji (M3)."""
    diff = np.abs(np.asarray(base) - np.asarray(expected))
    if (diff > tol).any():
        i = int(diff.argmax())
        raise ValueError(f"{what}: wynik bazowy wariantu {np.asarray(ids)[i]} różni się od pliku predykcji "
                         f"o {diff[i]:.4g} (tolerancja {tol})")
    return float(diff.max())


def delta_table(batch: dict[str, np.ndarray], scores: np.ndarray, ids: Any, group: str) -> tuple[pd.DataFrame, np.ndarray]:
    """Tabela Δscore (bez wierszy bazowych) i wektor wyników bazowych w kolejności wariantów."""
    ids = np.asarray(ids)
    is_base = batch["letter"] < 0
    base = scores[is_base]
    if len(base) != len(ids):
        raise ValueError("liczba wierszy bazowych ≠ liczba wariantów")
    keep = ~is_base
    df = pd.DataFrame({"variation_id": ids[batch["variant"][keep]], "group": group,
                       "offset": batch["offset"][keep], "letter": [LETTERS[b] for b in batch["letter"][keep]],
                       "delta_score": scores[keep] - base[batch["variant"][keep]]})
    return df, base


# ---------------------------------------------------------------- podsumowanie (M4)

def distance_curve(deltas: pd.DataFrame) -> pd.DataFrame:
    """`max_b |Δscore|` w każdej pozycji każdego wariantu → średnia i mediana po wariantach, według przesunięcia."""
    per = (deltas.assign(a=deltas["delta_score"].abs())
           .groupby(["group", "variation_id", "offset"], as_index=False)["a"].max())
    return (per.groupby(["group", "offset"])["a"].agg(mean="mean", median="median").reset_index()
            .sort_values(["group", "offset"]).reset_index(drop=True))


def summarize(deltas: pd.DataFrame, sd_ref: dict[str, float], cats: dict[Any, str]) -> dict[str, Any]:
    """Liczby zbiorcze dla każdej grupy: skala, strony, kategorie. Bez werdyktów i wartości p."""
    curve = distance_curve(deltas)
    out: dict[str, Any] = {"note": NOTE, "n_variants": int(deltas["variation_id"].nunique()), "groups": {}}
    for g, d in deltas.groupby("group"):
        a = d["delta_score"].abs()
        c = curve[curve["group"] == g]
        per_var = d.assign(a=a).groupby("variation_id")["a"].max()
        sd = float(sd_ref[g])
        by_cat = {}
        for cat in sorted(set(cats.values())):
            ids = [k for k, v in cats.items() if v == cat]
            by_cat[cat] = float(per_var[per_var.index.isin(ids)].mean())
        out["groups"][g] = {
            "sd_reference": sd,
            "mean_abs_delta": float(a.mean()), "max_abs_delta": float(a.max()),
            "share_abs_delta_above_sd": float((a > sd).mean()),
            "mean_max_per_variant": float(per_var.mean()),
            "mean_max_per_variant_in_sd": float(per_var.mean() / sd),
            "left_mean_of_max": float(c.loc[c["offset"] < 0, "mean"].mean()),
            "right_mean_of_max": float(c.loc[c["offset"] > 0, "mean"].mean()),
            "near_mean_of_max": float(c.loc[c["offset"].abs() <= 5, "mean"].mean()),
            "far_mean_of_max": float(c.loc[c["offset"].abs() > 25, "mean"].mean()),
            "mean_max_per_variant_by_category": by_cat,
        }
    return out


def save_outputs(out_dir: Path, deltas: pd.DataFrame, curve: pd.DataFrame, summary: dict[str, Any]) -> None:
    import json

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    deltas.to_parquet(out_dir / "delta_scores.parquet", index=False)
    curve.to_csv(out_dir / "distance_curve.csv", index=False)
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=1, ensure_ascii=False) + "\n")
