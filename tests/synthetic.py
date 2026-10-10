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
