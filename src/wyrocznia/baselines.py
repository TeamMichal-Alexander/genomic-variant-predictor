"""Cechy baseline'ów z samej sekwencji (TECHNICAL §11.1–11.2) — bez modelu językowego.

Po co: żeby wiedzieć, ile da się przewidzieć „tanimi” cechami. DNA-GPT ma sens tylko wtedy,
gdy jego reprezentacje wyraźnie przebijają te liczby.

- **Trinukleotyd (192 cechy):** typ zamiany (REF>ALT) i po jednej literze z każdej strony.
- **k-mery (5 780 cech):** jak zmienia się zestaw krótkich słów wokół wariantu (Δ ALT − REF) i
  jaki jest skład całego okna (częstości słów). Skład okna nie mówi nic o samej mutacji — opisuje
  region/gen; to celowo uczciwa konkurencja.

Kodowanie liter: A=0, C=1, G=2, T=3 (okna `S_main`/`T` nie zawierają N — filtr F9).
"""

from __future__ import annotations

import itertools
from typing import Any

import numpy as np
import scipy.sparse as sp

LETTERS = "ACGT"
#: Indeks wariantu w oknie 512 nt (§7).
VAR_INDEX = 256
#: Wiersze przetwarzane naraz — ogranicza pamięć (kody k-merów dla 37 tys. okien to setki MB).
CHUNK = 4096


def baseline_params(cfg: dict[str, Any]) -> dict[str, Any]:
    """Parametry k-merów z sekcji `baselines` configu (zakresy k włącznie)."""
    b = cfg["baselines"]
    return {
        "local_flank": int(b["local_flank"]),
        "delta_k": (int(b["delta_k"][0]), int(b["delta_k"][1])),
        "comp_k": (int(b["comp_k"][0]), int(b["comp_k"][1])),
    }


def _check_windows(windows: np.ndarray, alt: np.ndarray, var_index: int) -> tuple[np.ndarray, np.ndarray]:
    windows = np.asarray(windows)
    alt = np.asarray(alt)
    if windows.ndim != 2 or alt.shape != (windows.shape[0],):
        raise ValueError(f"oczekiwano okien (N, L) i ALT (N,), jest {windows.shape} i {alt.shape}")
    if windows.max(initial=0) > 3 or alt.max(initial=0) > 3:
        raise ValueError("okna i ALT muszą zawierać tylko A/C/G/T (kody 0–3)")
    if (windows[:, var_index] == alt).any():
        bad = int(np.flatnonzero(windows[:, var_index] == alt)[0])
        raise ValueError(f"ALT równe REF w wierszu {bad} — to nie jest wariant")
    return windows.astype(np.int64), alt.astype(np.int64)


# --- Baseline 0: trinukleotyd (§11.1) ------------------------------------------------------


def trinuc_feature_names() -> list[str]:
    """Nazwy 192 kolumn w kolejności indeksu, np. `A[C>T]G`."""
    names = []
    for before, after, ref in itertools.product(range(4), repeat=3):
        for a in (x for x in range(4) if x != ref):  # ALT rosnąco = ranga 0, 1, 2
            names.append(f"{LETTERS[before]}[{LETTERS[ref]}>{LETTERS[a]}]{LETTERS[after]}")
    return names


def trinuc_features(windows: np.ndarray, alt: np.ndarray, var_index: int = VAR_INDEX) -> np.ndarray:
    """One-hot (przed, REF, ALT, po) → (N, 192) uint8, dokładnie jedna jedynka w wierszu.

    Indeks = ((przed·4 + po)·4 + REF)·3 + rangaALT, gdzie rangaALT to pozycja ALT wśród
    trzech liter różnych od REF. Kontekst z nici + (jak w VCF), bez zwijania komplementarnych.
    """
    w, a = _check_windows(windows, alt, var_index)
    before, ref, after = w[:, var_index - 1], w[:, var_index], w[:, var_index + 1]
    alt_rank = a - (a > ref)  # pomijamy literę REF w numeracji
    idx = ((before * 4 + after) * 4 + ref) * 3 + alt_rank
    out = np.zeros((len(w), 192), dtype=np.uint8)
    out[np.arange(len(w)), idx] = 1
    return out


# --- Baseline 1: k-mery (§11.2) ---------------------------------------------------------------


def kmer_feature_names(delta_k: tuple[int, int] = (3, 6), comp_k: tuple[int, int] = (1, 4)) -> list[str]:
    """Nazwy kolumn: `d<k>:<kmer>` (Δ lokalne), potem `c<k>:<kmer>` (skład okna); kmery leksykograficznie."""
    names = []
    for prefix, (k0, k1) in (("d", delta_k), ("c", comp_k)):
        for k in range(k0, k1 + 1):
            names += [f"{prefix}{k}:" + "".join(m) for m in itertools.product(LETTERS, repeat=k)]
    return names


def _kmer_codes(seq: np.ndarray, k: int) -> np.ndarray:
    """Kod czwórkowy każdego k-meru: (N, L) → (N, L − k + 1); `ACG` = 0·16 + 1·4 + 2 = 6."""
    n_pos = seq.shape[1] - k + 1
    codes = np.zeros((seq.shape[0], n_pos), dtype=np.int64)
    for j in range(k):
        codes = codes * 4 + seq[:, j : j + n_pos]
    return codes


def _delta_block(ref_reg: np.ndarray, alt_reg: np.ndarray, k: int, flank: int) -> sp.csr_matrix:
    """Δ liczby k-merów ALT − REF w odcinku wokół wariantu, jako macierz rzadka (N, 4^k).

    Zmienić się mogą tylko k-mery obejmujące wariant (startujące na pozycjach flank−k+1 … flank
    odcinka), więc tylko je liczymy: +1 dla k-merów ALT, −1 dla REF. Takie same k-mery w obu
    oknach znoszą się przy sumowaniu duplikatów (COO → CSR).
    """
    n = ref_reg.shape[0]
    first = max(0, flank - k + 1)
    last = min(flank, ref_reg.shape[1] - k)  # włącznie
    ref_c = _kmer_codes(ref_reg, k)[:, first : last + 1]
    alt_c = _kmer_codes(alt_reg, k)[:, first : last + 1]
    m = ref_c.shape[1]
    rows = np.repeat(np.arange(n), m)
    data = np.concatenate([np.ones(n * m), -np.ones(n * m)]).astype(np.float32)
    coo = sp.coo_matrix(
        (data, (np.concatenate([rows, rows]), np.concatenate([alt_c.ravel(), ref_c.ravel()]))),
        shape=(n, 4**k),
    )
    out = coo.tocsr()  # sumuje duplikaty
    out.eliminate_zeros()
    return out


def _composition_block(windows: np.ndarray, k: int) -> np.ndarray:
    """Częstości k-merów w całym oknie REF: (N, 4^k), każdy wiersz sumuje się do 1."""
    n = windows.shape[0]
    codes = _kmer_codes(windows, k)
    counts = np.bincount((np.arange(n)[:, None] * 4**k + codes).ravel(), minlength=n * 4**k)
    return (counts.reshape(n, 4**k) / codes.shape[1]).astype(np.float32)


def kmer_features(
    windows: np.ndarray,
    alt: np.ndarray,
    local_flank: int = 10,
    delta_k: tuple[int, int] = (3, 6),
    comp_k: tuple[int, int] = (1, 4),
    var_index: int = VAR_INDEX,
) -> sp.csr_matrix:
    """Δ k-merów lokalnie (k z `delta_k`) + skład okna (k z `comp_k`) → CSR float32.

    Domyślnie (§11.2): odcinek 21 nt (pozycje 246–266), Δ dla k = 3…6 (5 440 kolumn) i skład
    całego okna dla k = 1…4 (340 kolumn) = 5 780 kolumn; nazwy w `kmer_feature_names`.
    """
    w, a = _check_windows(windows, alt, var_index)
    lo, hi = var_index - local_flank, var_index + local_flank + 1
    parts = []
    for start in range(0, len(w), CHUNK):
        wc, ac = w[start : start + CHUNK], a[start : start + CHUNK]
        ref_reg = wc[:, lo:hi]
        alt_reg = ref_reg.copy()
        alt_reg[:, local_flank] = ac  # okno ALT różni się od REF tylko na pozycji wariantu
        blocks = [_delta_block(ref_reg, alt_reg, k, local_flank) for k in range(delta_k[0], delta_k[1] + 1)]
        blocks += [sp.csr_matrix(_composition_block(wc, k)) for k in range(comp_k[0], comp_k[1] + 1)]
        parts.append(sp.hstack(blocks, format="csr", dtype=np.float32))
    return sp.vstack(parts, format="csr", dtype=np.float32)
