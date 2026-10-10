"""Okna DNA wokół wariantu: para REF / ALT (TECHNICAL §7).

Okno ma `window` = 512 liter, a wariant stoi na indeksie `var_index` = 256: 256 liter
przed wariantem, wariant, 255 po nim. Sekwencję bierzemy z nici **plus**, tak jak
w genomie referencyjnym.

**Dlaczego wariant jest w środku, skoro model jest przyczynowy?** W modelu GPT pozycja *t*
widzi wyłącznie pozycje ≤ *t*. Zmiana litery na indeksie 256 nie może więc wpłynąć na stany
ukryte pozycji 0…255 — te są **identyczne** dla REF i ALT (sprawdza to test przyczynowości
na prawdziwych danych, §10). Wpływa tylko na stany 256…511. Dlatego 256 liter przed wariantem
pracuje jako kontekst, a 255 liter po nim to miejsce, w którym „widać reakcję” modelu
na mutację — i stąd bierze się pooling `down` (średnia po pozycjach 256…511) z §10.

Ten moduł jest jedynym miejscem, które liczy granice okna i decyduje, czy okno jest poprawne.
Filtr F9 w `clinvar.py` woła te same funkcje, żeby reguła nie istniała w dwóch kopiach.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from .genome import N_CODE, bases_at, code_of


def window_size(cfg: dict[str, Any]) -> tuple[int, int]:
    """Zwraca `(window, var_index)` z configu — żadnych liczb wpisanych w kodzie (§18)."""
    return int(cfg["data"]["window"]), int(cfg["data"]["var_index"])


def window_bounds(pos: int, cfg: dict[str, Any]) -> tuple[int, int]:
    """Granice okna dla pozycji `pos` podanej **1-based** (jak w VCF).

    `start = (pos - 1) - var_index`, `end = start + window`; indeksy są 0-based,
    czyli gotowe do wycięcia z tablicy genomu.
    """
    window, var_index = window_size(cfg)
    start = (pos - 1) - var_index
    return start, start + window


def window_starts(pos: np.ndarray, cfg: dict[str, Any]) -> np.ndarray:
    """Wektorowa wersja `window_bounds` — same początki okien."""
    window, var_index = window_size(cfg)
    return np.asarray(pos, dtype=np.int64) - 1 - var_index


def valid_window_mask(
    chrom_array: np.ndarray,
    pos: np.ndarray,
    cfg: dict[str, Any],
    candidates: np.ndarray | None = None,
    chunk: int = 100_000,
) -> np.ndarray:
    """Maska wariantów, dla których okno jest poprawne — treść filtru F9 (§6.2).

    Okno jest poprawne, gdy mieści się w całości w chromosomie **i** nie zawiera litery N.
    Nie skracamy ani nie dopełniamy okien: wariant bez pełnego kontekstu po prostu odpada.

    `candidates` pozwala policzyć N tylko dla wybranych wierszy (np. tych, które przeszły F8) —
    reszta i tak jest odrzucona, a czytanie z `mmap` kosztuje.

    Litery czytamy porcjami po `chunk` okien: jedna porcja to `chunk × window` bajtów,
    więc przy 100 tys. okien jest to ~50 MB niezależnie od tego, ile wariantów ma chromosom.
    """
    window, _ = window_size(cfg)
    pos = np.asarray(pos, dtype=np.int64)
    start = window_starts(pos, cfg)
    fits = (start >= 0) & (start + window <= chrom_array.shape[0])
    if candidates is not None:
        fits = fits & np.asarray(candidates, dtype=bool)

    ok = np.zeros(pos.shape, dtype=bool)
    idx = np.flatnonzero(fits)
    offsets = np.arange(window)
    for lo in range(0, idx.size, chunk):
        part = idx[lo : lo + chunk]
        # Fancy indexing: dla każdego okna bierzemy `window` kolejnych pozycji naraz.
        block = chrom_array[start[part][:, None] + offsets]
        ok[part] = ~(block == N_CODE).any(axis=1)
    return ok


def window_is_valid(chrom_array: np.ndarray, pos: int, cfg: dict[str, Any]) -> bool:
    """Czy okno dla jednego wariantu jest poprawne (wersja skalarna `valid_window_mask`)."""
    return bool(valid_window_mask(chrom_array, np.array([pos]), cfg)[0])


def extract_ref_window(chrom_array: np.ndarray, pos: int, cfg: dict[str, Any]) -> np.ndarray:
    """Okno REF dla jednego wariantu. Zakłada, że okno jest poprawne (sprawdź wcześniej)."""
    start, end = window_bounds(pos, cfg)
    if start < 0 or end > chrom_array.shape[0]:
        raise IndexError(f"okno [{start}, {end}) nie mieści się w chromosomie o długości {chrom_array.shape[0]}")
    return np.asarray(chrom_array[start:end], dtype=np.uint8)


def make_alt_window(ref_window: np.ndarray, alt_code: int, cfg: dict[str, Any]) -> np.ndarray:
    """Okno ALT: kopia okna REF ze zmienioną literą na `var_index`.

    Tworzymy je **w locie** i nie zapisujemy na dysk — różni się od REF dokładnie
    jednym bajtem, więc zapisywanie podwajałoby miejsce bez żadnego zysku (§7).
    """
    _, var_index = window_size(cfg)
    alt_window = np.array(ref_window, dtype=np.uint8, copy=True)
    alt_window[var_index] = alt_code
    return alt_window


def extract_windows(
    df: pd.DataFrame,
    genome: dict[str, np.ndarray],
    cfg: dict[str, Any],
) -> tuple[np.ndarray, np.ndarray]:
    """Buduje okna REF i litery ALT dla całej tabeli wariantów.

    Zwraca `(windows, alt)`: `windows` ma kształt `(N, window)` i typ `uint8`, `alt` kształt
    `(N,)`. Kolejność wierszy jest **dokładnie** taka jak w `df` — na tym opiera się późniejsze
    łączenie reprezentacji z etykietami, więc nie wolno tu nic sortować.

    Asercja `ref_window[var_index] == code(ref)` jest sprawdzana dla każdego wariantu:
    cichy błąd przesunięcia o jeden zepsułby cały projekt w sposób niewidoczny w wynikach.
    """
    window, var_index = window_size(cfg)
    n = len(df)
    windows = np.zeros((n, window), dtype=np.uint8)
    alt = np.zeros(n, dtype=np.uint8)

    if n == 0:
        return windows, alt

    pos_all = df["pos"].to_numpy(dtype=np.int64)
    ref_all = df["ref"].to_numpy()
    alt_all = df["alt"].to_numpy()
    offsets = np.arange(window)

    for chrom, idx in df.groupby("chrom", sort=False).indices.items():
        arr = genome[str(chrom)]
        pos = pos_all[idx]
        start = window_starts(pos, cfg)
        if (start < 0).any() or (start + window > arr.shape[0]).any():
            bad = int(np.argmax((start < 0) | (start + window > arr.shape[0])))
            raise IndexError(
                f"chr{chrom}: okno dla pozycji {pos[bad]} nie mieści się w chromosomie — "
                "te warianty powinny odpaść w filtrze F9"
            )
        block = arr[start[:, None] + offsets]
        windows[idx] = block
        alt[idx] = np.array([code_of(b) for b in alt_all[idx]], dtype=np.uint8)

        expected = np.array([code_of(b) for b in ref_all[idx]], dtype=np.uint8)
        got = block[:, var_index]
        if not np.array_equal(got, expected):
            bad = int(np.argmax(got != expected))
            raise AssertionError(
                f"chr{chrom} pozycja {pos[bad]}: w oknie na indeksie {var_index} jest kod "
                f"{got[bad]}, a REF to {ref_all[idx][bad]} (kod {expected[bad]})"
            )

    return windows, alt


def check_windows_against_table(
    windows: np.ndarray,
    df: pd.DataFrame,
    cfg: dict[str, Any],
) -> None:
    """Kontrola po zapisie: kształt i litera REF na `var_index` dla każdego wiersza."""
    window, var_index = window_size(cfg)
    if windows.shape != (len(df), window):
        raise AssertionError(f"kształt okien {windows.shape} != ({len(df)}, {window})")
    expected = np.array([code_of(b) for b in df["ref"].to_numpy()], dtype=np.uint8)
    if not np.array_equal(windows[:, var_index], expected):
        bad = int(np.argmax(windows[:, var_index] != expected))
        raise AssertionError(f"wiersz {bad}: okno nie zgadza się z literą REF z tabeli")


__all__ = [
    "check_windows_against_table",
    "extract_ref_window",
    "extract_windows",
    "make_alt_window",
    "valid_window_mask",
    "window_bounds",
    "window_is_valid",
    "window_size",
    "window_starts",
]
