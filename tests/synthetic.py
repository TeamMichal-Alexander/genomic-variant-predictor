"""Przyrząd testowy: mały sztuczny genom i generator wierszy ClinVar VCF.

Trzymamy to w jednym miejscu, żeby testy filtrów, okien i przecieku sprawdzały
ten sam materiał — inaczej łatwo o sytuację, w której dwa testy „zgadzają się"
z dwoma różnymi wyobrażeniami o danych.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

from wyrocznia.genome import encode

#: Długość każdego sztucznego chromosomu.
CHROM_LEN = 2000

#: Blok liter N w chromosomie — do testowania filtru F9 i okien.
N_START, N_END = 1500, 1511

#: Pozycje bezpieczne dla okna 512 nt: całe okno mieści się i nie łapie bloku N.
SAFE_POS_MIN, SAFE_POS_MAX = 257, 1245

MISSENSE = "SO:0001583|missense_variant"

VCF_HEADER = (
    "##fileformat=VCFv4.1\n"
    "##fileDate=2023-01-07\n"
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="Clinical significance">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def base_at_pos(pos: int) -> str:
    """Litera stojąca na pozycji `pos` (1-based) w sztucznym genomie."""
    if N_START <= pos < N_END:
        return "N"
    return "ACGT"[(pos - 1) % 4]


def wrong_base_at_pos(pos: int) -> str:
    """Litera, której na pozycji `pos` **nie ma** — do testowania filtru F8."""
    actual = base_at_pos(pos)
    return next(b for b in "ACGT" if b != actual)


def other_base(base: str) -> str:
    """Dowolna inna litera niż `base` — przydaje się jako ALT."""
    return next(b for b in "ACGT" if b != base)


def make_chrom(with_n: bool = True) -> np.ndarray:
    """Jeden sztuczny chromosom jako tablica kodów; `with_n=False` daje chromosom bez N."""
    if with_n:
        seq = "".join(base_at_pos(p) for p in range(1, CHROM_LEN + 1))
    else:
        seq = "".join("ACGT"[(p - 1) % 4] for p in range(1, CHROM_LEN + 1))
    return encode(seq.encode())


#: Chromosom bez ani jednej litery N — potrzebny, by testować *samą* krawędź chromosomu
#: w oderwaniu od bloku N (inaczej oba powody odrzucenia okna zlewają się w jeden).
CLEAN_CHROM = "2"


def make_genome(chroms: tuple[str, ...] = ("1", "2", "X")) -> dict[str, np.ndarray]:
    """Genom ze wskazanych chromosomów, każdy długości `CHROM_LEN`.

    Chromosomy `1` i `X` mają blok N na pozycjach `N_START`…`N_END`; chromosom
    `CLEAN_CHROM` (`"2"`) jest bez N.
    """
    return {c: make_chrom(with_n=c != CLEAN_CHROM) for c in chroms}


def vcf_row(
    variation_id: int,
    chrom: str = "1",
    pos: int = 1000,
    ref: str | None = None,
    alt: str = "C",
    clnvc: str = "single_nucleotide_variant",
    origin: str | None = "1",
    mc: str | None = MISSENSE,
    geneinfo: str | None = "GENA:111",
    clnsig: str = "Pathogenic",
    clnrevstat: str = "criteria_provided,_single_submitter",
) -> str:
    """Jeden wiersz VCF. `None` w polu INFO oznacza, że pola w ogóle nie ma.

    Domyślne wartości przechodzą wszystkie filtry, więc test łamie dokładnie to,
    co poda jawnie.
    """
    if ref is None:
        ref = base_at_pos(pos)
    info = [
        f"ALLELEID={variation_id + 900000}",
        f"CLNSIG={clnsig}",
        f"CLNREVSTAT={clnrevstat}",
        f"CLNVC={clnvc}",
    ]
    if mc is not None:
        info.append(f"MC={mc}")
    if origin is not None:
        info.append(f"ORIGIN={origin}")
    if geneinfo is not None:
        info.append(f"GENEINFO={geneinfo}")
    return f"{chrom}\t{pos}\t{variation_id}\t{ref}\t{alt}\t.\t.\t{';'.join(info)}\n"


def write_vcf(path: Path, rows: list[str], gzipped: bool = False) -> Path:
    """Zapisuje ręczny VCF (z nagłówkiem) na dysk; opcjonalnie spakowany gzipem."""
    text = VCF_HEADER + "".join(rows)
    if gzipped:
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return path


# --- zbiory wariantów do testów metryk (E3) ----------------------------------


def make_variant_scores(
    n: int = 2000,
    n_genes: int = 300,
    p_frac: float = 0.15,
    signal: float = 0.0,
    perfect: bool = False,
    seed: int = 0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sztuczne (etykiety, wyniki, geny) o strukturze podobnej do `S_main`.

    Wielkości genów mają długi ogon jak w prawdziwych danych (mediana kilka, pojedyncze geny
    po kilkadziesiąt wariantów): każdy gen dostaje 1 wariant, resztę rozdzielamy z wagami ~ 1/√rangi.
    `signal` przesuwa wyniki P w górę (0 = brak sygnału); `perfect=True` daje idealny rozdział
    (wszystkie P powyżej wszystkich B).
    """
    if n < n_genes:
        raise ValueError("n musi być ≥ n_genes (każdy gen ma co najmniej 1 wariant)")
    rng = np.random.default_rng(seed)
    weights = 1.0 / np.sqrt(np.arange(1, n_genes + 1))
    extra = rng.multinomial(n - n_genes, weights / weights.sum())
    sizes = 1 + extra
    genes = np.repeat(np.array([f"G{i:05d}" for i in range(n_genes)]), sizes)
    y = (rng.random(n) < p_frac).astype(int)
    y[:2] = [0, 1]  # zawsze obie klasy
    if perfect:
        score = y + 0.5 * rng.random(n)
    else:
        score = signal * y + rng.normal(size=n)
    return y, score, genes


def make_probe_data(
    n: int = 1500,
    n_genes: int = 250,
    d: int = 8,
    signal: float = 0.0,
    n_folds: int = 5,
    seed: int = 0,
) -> dict[str, np.ndarray]:
    """Sztuczne dane do sondy: cechy `X` (n × d), etykiety, geny, foldy rozłączne genowo, ID.

    Geny dostają foldy po kolei (gen i → fold i mod n_folds), więc żaden gen nie jest w dwóch
    foldach — jak w `S_main`. Sygnał siedzi tylko w cesze 0: `X[:, 0] += signal * y`.
    """
    y, _, genes = make_variant_scores(n=n, n_genes=n_genes, seed=seed)
    rng = np.random.default_rng(seed + 1000)
    gene_names, gene_idx = np.unique(genes, return_inverse=True)
    gene_fold = rng.permutation(len(gene_names)) % n_folds
    X = rng.normal(size=(n, d))
    X[:, 0] += signal * y
    return {
        "X": X,
        "y": y,
        "genes": genes,
        "folds": gene_fold[gene_idx.ravel()],
        "ids": np.arange(100_000, 100_000 + n),
    }
