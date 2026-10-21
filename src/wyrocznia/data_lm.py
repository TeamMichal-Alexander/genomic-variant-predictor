"""Okna genomu do pretrainingu, losowane w locie (TECHNICAL §9.1).

Jedno okno to `window + 1` = 513 kolejnych liter z genomu referencyjnego:
wejście `x = w[:512]`, cel `y = w[1:513]`. Model sam celu **nie przesuwa**
(`DNAGPT.forward`), więc przesunięcie o jedną literę robimy tutaj.

Przepis na jedno okno:

1. chromosom z prawdopodobieństwem ∝ długość, potem jednostajny start;
2. okno z literą N odrzucamy i losujemy od nowa **chromosom i start**
   (samo ponowne losowanie startu faworyzowałoby chromosomy z dużą ilością N);
3. z prawdopodobieństwem `rc_prob` zamieniamy **całe okno 513** na odwrotny komplement,
   i dopiero potem dzielimy na `x` i `y`. Odwrotnie (najpierw podział, potem RC) cel
   byłby literą *poprzednią* na nici przeciwnej — strata dalej by spadała, więc błąd
   byłby niewidoczny.

Wszystkie losowania idą z jednego `np.random.Generator(seed)`. Jego stan da się zapisać
w checkpoincie (`state_dict`) — po wznowieniu sampler daje dalszy ciąg tej samej sekwencji.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import torch

from .genome import N_CODE, reverse_complement

#: Ile kolejnych odrzuceń przez N uznajemy za objaw zepsutego genomu (zamiast pętli bez końca).
MAX_TRIES = 1000


class LMSampler:
    """Źródło partii `(x, y)` do treningu modelu językowego DNA."""

    def __init__(
        self,
        genome: dict[str, np.ndarray],
        seed: int,
        window: int = 512,
        rc_prob: float = 0.5,
    ) -> None:
        """`genome`: chromosom → tablica kodów (może być mmap); `seed` ustala kolejność danych.

        Każdy chromosom musi mieć co najmniej `window + 1` liter — inaczej `ValueError`.
        """
        if not genome:
            raise ValueError("pusty genom")
        self.window = int(window)
        self.rc_prob = float(rc_prob)
        self._span = self.window + 1
        self._names = list(genome)
        self._arrays = [genome[c] for c in self._names]
        for name, arr in zip(self._names, self._arrays):
            if len(arr) < self._span:
                raise ValueError(f"chromosom {name} krótszy ({len(arr)}) niż okno {self._span}")
        # Wagi ∝ pełna długość tablicy (razem z N) — dosłownie wg §9.1 (design D2).
        lengths = np.array([len(a) for a in self._arrays], dtype=np.float64)
        self._p = lengths / lengths.sum()
        self._rng = np.random.default_rng(seed)

    @classmethod
    def from_config(
        cls, cfg: dict[str, Any], genome: dict[str, np.ndarray], seed: int
    ) -> "LMSampler":
        """Sampler z parametrami z configu; bierze tylko chromosomy z `data.chroms`."""
        chroms = [c for c in cfg["data"]["chroms"] if c in genome]
        return cls(
            {c: genome[c] for c in chroms},
            seed=seed,
            window=int(cfg["data"]["window"]),
            rc_prob=float(cfg["train"]["rc_prob"]),
        )

    def _draw(self) -> tuple[np.ndarray, tuple[str, int, bool]]:
        """Jedno okno `window + 1` bez N oraz jego pochodzenie `(chrom, start, rc)`."""
        for _ in range(MAX_TRIES):
            k = int(self._rng.choice(len(self._arrays), p=self._p))
            arr = self._arrays[k]
            start = int(self._rng.integers(0, len(arr) - self._span + 1))
            w = np.asarray(arr[start : start + self._span])
            if (w == N_CODE).any():
                continue  # losujemy od nowa chromosom i start (design D3)
            # Rzut losujemy zawsze, także przy rc_prob = 0 — kolejność losowań nie zależy od parametru.
            rc = bool(self._rng.random() < self.rc_prob)
            if rc:
                w = reverse_complement(w)  # na całym oknie, przed podziałem na x i y
            return w, (self._names[k], start, rc)
        raise RuntimeError(f"{MAX_TRIES} kolejnych okien z literą N — czy genom jest poprawnie zakodowany?")

    def _batch_with_meta(
        self, n: int
    ) -> tuple[torch.Tensor, torch.Tensor, list[tuple[str, int, bool]]]:
        """Jak `batch`, ale zwraca też pochodzenie każdego okna (na potrzeby testów)."""
        windows, meta = zip(*(self._draw() for _ in range(n)))
        w = torch.from_numpy(np.stack(windows).astype(np.int64))
        return w[:, :-1], w[:, 1:], list(meta)

    def batch(self, n: int) -> tuple[torch.Tensor, torch.Tensor]:
        """Partia `n` okien: `x`, `y` o kształcie `(n, window)`, `int64`, na CPU."""
        x, y, _ = self._batch_with_meta(n)
        return x, y

    def state_dict(self) -> dict[str, Any]:
        """Stan generatora losowego — do zapisu w checkpoincie (§9.4)."""
        return self._rng.bit_generator.state

    def load_state_dict(self, state: dict[str, Any]) -> None:
        """Przywraca stan zapisany przez `state_dict`."""
        self._rng.bit_generator.state = state


def make_val_set(
    genome: dict[str, np.ndarray], n: int, seed: int, window: int = 512
) -> tuple[torch.Tensor, torch.Tensor]:
    """Stały zbiór walidacyjny: `n` okien z własnego ziarna, **bez** odwrotnego komplementu.

    Nie zależy od ziarna treningu, więc przebiegi `pre_s0…pre_s2` mają ten sam zbiór
    i ich krzywe `val_loss` są porównywalne (design D6).
    """
    return LMSampler(genome, seed=seed, window=window, rc_prob=0.0).batch(n)


def val_set_from_config(
    cfg: dict[str, Any], genome: dict[str, np.ndarray]
) -> tuple[torch.Tensor, torch.Tensor]:
    """Zbiór walidacyjny z configu: `train.val_windows` okien z `train.val_seed`."""
    chroms = [c for c in cfg["data"]["chroms"] if c in genome]
    return make_val_set(
        {c: genome[c] for c in chroms},
        n=int(cfg["train"]["val_windows"]),
        seed=int(cfg["train"]["val_seed"]),
        window=int(cfg["data"]["window"]),
    )
