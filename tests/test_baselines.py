"""Testy cech baseline'ów (TECHNICAL §11.1–11.2; OpenSpec `e3-baselines`)."""

from __future__ import annotations

import itertools
from collections import Counter

import numpy as np
import pytest

from wyrocznia import baselines as B

LETTERS = "ACGT"
VAR = 256


def random_windows(n: int, seed: int = 0) -> tuple[np.ndarray, np.ndarray]:
    """Losowe okna 512 nt (bez N) i ALT różne od REF."""
    rng = np.random.default_rng(seed)
    w = rng.integers(0, 4, size=(n, 512), dtype=np.uint8)
    alt = ((w[:, VAR] + rng.integers(1, 4, size=n)) % 4).astype(np.uint8)
    return w, alt


# --- 2.1 trinukleotyd ----------------------------------------------------------------


def test_trinuc_one_hot():
    w, alt = random_windows(500)
    X = B.trinuc_features(w, alt)
    assert X.shape == (500, 192)
    assert (X.sum(axis=1) == 1).all()


def test_trinuc_known_context():
    w, _ = random_windows(1)
    w[0, VAR - 1 : VAR + 2] = [0, 1, 2]  # A C G
    X = B.trinuc_features(w, np.array([3], dtype=np.uint8))  # C>T
    names = B.trinuc_feature_names()
    assert names[int(np.flatnonzero(X[0])[0])] == "A[C>T]G"


def test_trinuc_all_contexts_reachable():
    rows, alts = [], []
    for before, ref, after in itertools.product(range(4), repeat=3):
        for a in range(4):
            if a == ref:
                continue
            row = np.zeros(512, dtype=np.uint8)
            row[VAR - 1 : VAR + 2] = [before, ref, after]
            rows.append(row), alts.append(a)
    X = B.trinuc_features(np.array(rows), np.array(alts, dtype=np.uint8))
    assert X.shape == (192, 192)
    assert (X.sum(axis=0) == 1).all()
    assert len(set(B.trinuc_feature_names())) == 192


def test_trinuc_alt_equal_ref_raises():
    w, alt = random_windows(3)
    alt[1] = w[1, VAR]
    with pytest.raises(ValueError):
        B.trinuc_features(w, alt)


# --- 2.2 k-mery ---------------------------------------------------------------------------


def naive_kmer_row(ref_window: np.ndarray, alt_code: int, flank: int, delta_k, comp_k) -> np.ndarray:
    """Niezależna implementacja na napisach: Counter na podciągach, kolumny leksykograficznie."""
    ref = "".join(LETTERS[c] for c in ref_window)
    alt = ref[:VAR] + LETTERS[alt_code] + ref[VAR + 1 :]
    lo, hi = VAR - flank, VAR + flank + 1
    out = []
    for k in range(delta_k[0], delta_k[1] + 1):
        cr = Counter(ref[lo:hi][i : i + k] for i in range(hi - lo - k + 1))
        ca = Counter(alt[lo:hi][i : i + k] for i in range(hi - lo - k + 1))
        out += [ca["".join(m)] - cr["".join(m)] for m in itertools.product(LETTERS, repeat=k)]
    for k in range(comp_k[0], comp_k[1] + 1):
        total = len(ref) - k + 1
        c = Counter(ref[i : i + k] for i in range(total))
        out += [c["".join(m)] / total for m in itertools.product(LETTERS, repeat=k)]
    return np.array(out)


@pytest.fixture
def kp(cfg):
    return B.baseline_params(cfg)


def test_kmer_column_count(kp):
    w, alt = random_windows(10)
    X = B.kmer_features(w, alt, **kp)
    assert X.shape == (10, 5780)
    names = B.kmer_feature_names(**{k: kp[k] for k in ("delta_k", "comp_k")})
    assert len(names) == 5780 and len(set(names)) == 5780


def test_kmer_matches_naive(kp):
    w, alt = random_windows(25, seed=3)
    X = B.kmer_features(w, alt, **kp).toarray()
    for i in range(len(w)):
        expected = naive_kmer_row(w[i], int(alt[i]), kp["local_flank"], kp["delta_k"], kp["comp_k"])
        np.testing.assert_allclose(X[i], expected, rtol=0, atol=1e-6)


def test_kmer_delta_properties(kp):
    w, alt = random_windows(50, seed=5)
    X = B.kmer_features(w, alt, **kp).toarray()
    start = 0
    for k in range(kp["delta_k"][0], kp["delta_k"][1] + 1):
        block = X[:, start : start + 4**k]
        assert (block.sum(axis=1) == 0).all()  # tyle samo k-merów w ALT i REF
        # niezerowych najwyżej 2k: k k-merów obejmujących wariant w REF i k w ALT
        assert ((block != 0).sum(axis=1) <= 2 * k).all()
        start += 4**k


def test_composition_sums_to_one(kp):
    w, alt = random_windows(20, seed=7)
    X = B.kmer_features(w, alt, **kp).toarray()
    start = sum(4**k for k in range(kp["delta_k"][0], kp["delta_k"][1] + 1))
    for k in range(kp["comp_k"][0], kp["comp_k"][1] + 1):
        np.testing.assert_allclose(X[:, start : start + 4**k].sum(axis=1), 1.0, atol=1e-5)
        start += 4**k


def test_known_kmer_name():
    names = B.kmer_feature_names(delta_k=(3, 3), comp_k=(1, 1))
    assert names[:2] == ["d3:AAA", "d3:AAC"] and names[-4:] == ["c1:A", "c1:C", "c1:G", "c1:T"]


def test_baseline_params_from_config(cfg):
    p = B.baseline_params(cfg)
    assert p == {"local_flank": 10, "delta_k": (3, 6), "comp_k": (1, 4)}
