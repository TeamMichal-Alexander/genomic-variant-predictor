"""Testy samplera okien do pretrainingu (TECHNICAL §9.1, spec `lm-data-sampling`).

Genom testowy budujemy z **losowych** liter ACGT, a nie z `synthetic.make_genome`: wzorzec
`ACGT…` jest własnym odwrotnym komplementem (RC(`ACGT`) = `ACGT`), więc test augmentacji
nie odróżniłby okna odwróconego od zwykłego (design D7).
"""

from __future__ import annotations

import copy

import numpy as np
import pytest
import torch

from wyrocznia.data_lm import LMSampler, make_val_set, val_set_from_config
from wyrocznia.genome import N_CODE, reverse_complement

#: Małe okno, żeby testy statystyczne (≥ 10 000 okien) trwały ułamek sekundy.
W = 32
SPAN = W + 1

#: Długości chromosomów w proporcji 1 : 2 : 4.
LENGTHS = {"1": 1000, "2": 2000, "X": 4000}


def random_chrom(length: int, seed: int) -> np.ndarray:
    """Losowe litery A/C/G/T (kody 0–3) z ustalonego ziarna."""
    return np.random.default_rng(seed).integers(0, 4, size=length).astype(np.uint8)


@pytest.fixture
def clean_genome() -> dict[str, np.ndarray]:
    """Genom bez N, chromosomy o długościach 1 : 2 : 4."""
    return {c: random_chrom(n, seed=i) for i, (c, n) in enumerate(LENGTHS.items())}


@pytest.fixture
def n_genome() -> dict[str, np.ndarray]:
    """Genom z blokami N (na początku, w środku, na końcu) — jak w prawdziwych chromosomach."""
    g = {c: random_chrom(n, seed=10 + i) for i, (c, n) in enumerate(LENGTHS.items())}
    for arr in g.values():
        arr[:50] = N_CODE
        arr[len(arr) // 2 : len(arr) // 2 + 40] = N_CODE
        arr[-30:] = N_CODE
    return g


def window_of(meta: tuple[str, int, bool], genome: dict[str, np.ndarray]) -> np.ndarray:
    """Okno, które sampler powinien był zwrócić dla metadanych `(chrom, start, rc)`."""
    chrom, start, rc = meta
    w = genome[chrom][start : start + SPAN]
    return reverse_complement(w) if rc else w


# --- kształt, typ, przesunięcie celu -------------------------------------------


def test_batch_shape_dtype_device(clean_genome):
    x, y = LMSampler(clean_genome, seed=0, window=W).batch(8)
    assert x.shape == y.shape == (8, W)
    assert x.dtype == y.dtype == torch.int64
    assert x.device.type == y.device.type == "cpu"


@pytest.mark.parametrize("rc_prob", [0.0, 0.5, 1.0])
def test_target_is_shifted_by_one(clean_genome, rc_prob):
    """`y[t] = x[t+1]` także dla okien odwróconych — RC robimy przed podziałem (D4)."""
    x, y = LMSampler(clean_genome, seed=0, window=W, rc_prob=rc_prob).batch(64)
    assert torch.equal(y[:, :-1], x[:, 1:])


# --- pochodzenie okien -------------------------------------------------------------


def test_windows_come_from_genome(clean_genome):
    x, y, meta = LMSampler(clean_genome, seed=0, window=W)._batch_with_meta(200)
    assert any(rc for _, _, rc in meta) and not all(rc for _, _, rc in meta)
    for i, m in enumerate(meta):
        full = torch.cat([x[i], y[i, -1:]]).numpy()
        assert np.array_equal(full, window_of(m, clean_genome))


# --- litery N ----------------------------------------------------------------------


def test_no_n_in_batches(n_genome):
    s = LMSampler(n_genome, seed=0, window=W)
    for _ in range(20):
        x, y = s.batch(64)
        assert (x != N_CODE).all() and (y != N_CODE).all()


def test_all_n_genome_raises():
    genome = {"1": np.full(500, N_CODE, dtype=np.uint8)}
    with pytest.raises(RuntimeError, match="N"):
        LMSampler(genome, seed=0, window=W).batch(1)


# --- rozkład -----------------------------------------------------------------------


def within(observed: float, p: float, n: int, k: float = 5.0) -> bool:
    """Czy częstość `observed` mieści się w ±kσ wokół `p` (σ rozkładu dwumianowego)."""
    return abs(observed - p) <= k * np.sqrt(p * (1 - p) / n)


def test_chrom_frequency_proportional_to_length(clean_genome):
    n = 10_000
    _, _, meta = LMSampler(clean_genome, seed=0, window=W)._batch_with_meta(n)
    total = sum(LENGTHS.values())
    for c, length in LENGTHS.items():
        freq = sum(m[0] == c for m in meta) / n
        assert within(freq, length / total, n), (c, freq)


def test_rc_fraction_about_half(clean_genome):
    n = 10_000
    _, _, meta = LMSampler(clean_genome, seed=0, window=W, rc_prob=0.5)._batch_with_meta(n)
    assert within(sum(m[2] for m in meta) / n, 0.5, n)


@pytest.mark.parametrize("rc_prob, expected", [(0.0, False), (1.0, True)])
def test_rc_prob_extremes(clean_genome, rc_prob, expected):
    _, _, meta = LMSampler(clean_genome, seed=0, window=W, rc_prob=rc_prob)._batch_with_meta(500)
    assert all(m[2] is expected for m in meta)


def test_window_at_chromosome_end():
    """Chromosom długości dokładnie `window + 1` ma tylko jeden możliwy start: 0."""
    genome = {"1": random_chrom(SPAN, seed=0)}
    _, _, meta = LMSampler(genome, seed=0, window=W)._batch_with_meta(50)
    assert all(start == 0 for _, start, _ in meta)


def test_chrom_shorter_than_window_rejected():
    with pytest.raises(ValueError, match="krótszy"):
        LMSampler({"1": random_chrom(W, seed=0)}, seed=0, window=W)


# --- powtarzalność i stan ------------------------------------------------------


def test_same_seed_same_batches(clean_genome):
    a = LMSampler(clean_genome, seed=7, window=W)
    b = LMSampler(clean_genome, seed=7, window=W)
    for n in (4, 16, 1):
        xa, ya = a.batch(n)
        xb, yb = b.batch(n)
        assert torch.equal(xa, xb) and torch.equal(ya, yb)


def test_different_seeds_differ(clean_genome):
    x0, _ = LMSampler(clean_genome, seed=0, window=W).batch(8)
    x1, _ = LMSampler(clean_genome, seed=1, window=W).batch(8)
    assert not torch.equal(x0, x1)


def test_resume_from_state(clean_genome):
    a = LMSampler(clean_genome, seed=0, window=W)
    a.batch(16)
    state = copy.deepcopy(a.state_dict())
    p2, p3 = a.batch(16), a.batch(16)

    b = LMSampler(clean_genome, seed=99, window=W)
    b.load_state_dict(state)
    q2, q3 = b.batch(16), b.batch(16)
    for p, q in ((p2, q2), (p3, q3)):
        assert torch.equal(p[0], q[0]) and torch.equal(p[1], q[1])


# --- zbiór walidacyjny ---------------------------------------------------------


def test_val_set_is_fixed(clean_genome):
    x1, y1 = make_val_set(clean_genome, n=100, seed=12345, window=W)
    x2, y2 = make_val_set(clean_genome, n=100, seed=12345, window=W)
    assert x1.shape == (100, W)
    assert torch.equal(x1, x2) and torch.equal(y1, y2)


def test_val_set_has_no_rc_and_matches_genome(clean_genome):
    """Walidacja = sampler z `rc_prob = 0`: dosłowne wycinki genomu, żadnego odwracania."""
    x, y = make_val_set(clean_genome, n=100, seed=12345, window=W)
    xr, yr, meta = LMSampler(clean_genome, seed=12345, window=W, rc_prob=0.0)._batch_with_meta(100)
    assert torch.equal(x, xr) and torch.equal(y, yr)
    assert not any(rc for _, _, rc in meta)
    for i, m in enumerate(meta):
        assert np.array_equal(torch.cat([x[i], y[i, -1:]]).numpy(), window_of(m, clean_genome))


def test_val_set_from_config(cfg):
    cfg = copy.deepcopy(cfg)
    cfg["train"]["val_windows"] = 50
    window = cfg["data"]["window"]
    genome = {"1": random_chrom(3000, seed=0), "X": random_chrom(2000, seed=1)}
    x, y = val_set_from_config(cfg, genome)
    xe, ye = make_val_set(genome, n=50, seed=cfg["train"]["val_seed"], window=window)
    assert x.shape == (50, window)
    assert torch.equal(x, xe) and torch.equal(y, ye)


# --- config ----------------------------------------------------------------------


def test_from_config_uses_config_values(cfg):
    genome = {"1": random_chrom(3000, seed=0)}
    s = LMSampler.from_config(cfg, genome, seed=0)
    assert s.window == cfg["data"]["window"]
    assert s.rc_prob == cfg["train"]["rc_prob"]
    x, _ = s.batch(2)
    assert x.shape == (2, cfg["data"]["window"])


def test_from_config_ignores_chroms_outside_list(cfg):
    assert "Y" not in cfg["data"]["chroms"]
    genome = {"1": random_chrom(3000, seed=0), "Y": random_chrom(30_000, seed=1)}
    _, _, meta = LMSampler.from_config(cfg, genome, seed=0)._batch_with_meta(500)
    assert {m[0] for m in meta} == {"1"}
