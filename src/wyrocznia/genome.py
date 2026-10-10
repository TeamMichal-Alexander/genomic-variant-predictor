"""Genom GRCh38: kodowanie FASTA → tablice uint8 i odczyt pozycji (TECHNICAL §5).

Słownik stały w całym projekcie: A=0, C=1, G=2, T=3, N (i każdy inny znak) = 4.
Małe litery traktujemy jak wielkie. Indeks 0 w tablicy = pozycja 1 w pliku VCF.
"""

from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Iterator

import numpy as np

#: Kody liter DNA (TECHNICAL §5).
BASE_TO_CODE: dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}
CODE_TO_BASE: dict[int, str] = {0: "A", 1: "C", 2: "G", 3: "T", 4: "N"}
N_CODE = 4

#: Tablica przekodowująca bajt → kod. Wszystko nieznane (w tym 'N') ląduje na 4.
LUT = np.full(256, N_CODE, dtype=np.uint8)
for _i, _b in enumerate(b"ACGT"):
    LUT[_b] = _i
    LUT[_b + 32] = _i  # małe litery 'a'..'t'


def encode(seq_bytes: bytes) -> np.ndarray:
    """Zamienia bajty sekwencji DNA na tablicę kodów (uint8)."""
    return LUT[np.frombuffer(seq_bytes, dtype=np.uint8)]


def code_of(base: str) -> int:
    """Kod jednej litery DNA; nieznane znaki → 4 (N)."""
    if len(base) != 1:
        raise ValueError(f"oczekiwano jednej litery, otrzymano {base!r}")
    return int(LUT[ord(base) & 0xFF])


def decode(codes: np.ndarray) -> str:
    """Tablica kodów → napis (do podglądu i testów)."""
    return "".join(CODE_TO_BASE[int(c)] for c in np.asarray(codes).ravel())


def base_at(chrom_array: np.ndarray, pos: int) -> int:
    """Kod litery na pozycji `pos` podanej **1-based** (jak w VCF).

    Jedyne miejsce w projekcie, które przelicza konwencję VCF (1-based)
    na indeks tablicy (0-based) — reszta kodu woła tę funkcję.
    """
    if pos < 1 or pos > len(chrom_array):
        raise IndexError(f"pozycja {pos} poza chromosomem o długości {len(chrom_array)}")
    return int(chrom_array[pos - 1])


def bases_at(chrom_array: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """Kody liter na pozycjach **1-based** (wektorowa wersja `base_at`).

    Pozycje poza chromosomem dają `N_CODE` zamiast wyjątku — filtry (F8) i tak je
    odrzucą, a dzięki temu da się sprawdzić całą grupę wariantów jednym wywołaniem.
    """
    pos = np.asarray(pos)
    out = np.full(pos.shape, N_CODE, dtype=np.uint8)
    inside = (pos >= 1) & (pos <= chrom_array.shape[0])
    out[inside] = chrom_array[pos[inside] - 1]
    return out


def reverse_complement(codes: np.ndarray) -> np.ndarray:
    """Odwrotny komplement: A↔T, C↔G, odwrócona kolejność; N zostaje N."""
    table = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
    return table[np.asarray(codes)[::-1]]


@dataclass
class ChromStats:
    """Podsumowanie jednego zakodowanego chromosomu."""

    name: str
    length: int
    n_count: int

    @property
    def n_frac(self) -> float:
        return self.n_count / self.length if self.length else 0.0


def _normalize_name(header: str) -> str:
    """Nazwa chromosomu = pierwsze słowo nagłówka, bez '>' i bez przedrostka 'chr'."""
    name = header[1:].split()[0] if header.startswith(">") else header.split()[0]
    return name[3:] if name.lower().startswith("chr") else name


def _open_maybe_gzip(path: Path) -> IO[bytes]:
    """Otwiera plik FASTA zwykły albo spakowany gzipem (po rozszerzeniu)."""
    if path.suffix == ".gz":
        return gzip.open(path, "rb")
    return open(path, "rb")


def iter_fasta(path: str | Path) -> Iterator[tuple[str, Iterator[bytes]]]:
    """Strumieniowo czyta FASTA: dla każdego rekordu (nazwa, generator linii sekwencji).

    Linie oddajemy porcjami, bo pojedynczy chromosom ma do ~250 mln liter
    i nie chcemy trzymać całego pliku w pamięci. Generatora linii nie trzeba
    wyczerpywać — niedoczytany rekord domykamy sami przed następnym.
    """
    path = Path(path)
    with _open_maybe_gzip(path) as fh:
        header: bytes | None = None
        for raw in fh:
            if raw.startswith(b">"):
                header = raw
                break

        while header is not None:
            name = _normalize_name(header.decode("ascii", "replace").strip())
            header = None

            def seq_lines() -> Iterator[bytes]:
                # Czyta linie sekwencji do kolejnego nagłówka; sam nagłówek
                # odkłada do `header`, żeby pętla zewnętrzna wiedziała, co dalej.
                nonlocal header
                for line in fh:
                    if line.startswith(b">"):
                        header = line
                        return
                    yield line.strip()

            lines = seq_lines()
            yield name, lines
            for _ in lines:  # domknij rekord, jeśli odbiorca go pominął
                pass


def _finalize_chrom(tmp_path: Path, out_path: Path, length: int, chunk: int = 1 << 24) -> None:
    """Przepisuje surowe bajty z pliku tymczasowego do pliku .npy (porcjami)."""
    src = np.memmap(tmp_path, dtype=np.uint8, mode="r", shape=(length,))
    dst = np.lib.format.open_memmap(out_path, mode="w+", dtype=np.uint8, shape=(length,))
    for start in range(0, length, chunk):
        end = min(start + chunk, length)
        dst[start:end] = src[start:end]
    dst.flush()
    del dst, src
    tmp_path.unlink()


def count_n(chrom_array: np.ndarray, chunk: int = 1 << 24) -> int:
    """Liczba liter N w tablicy, czytanej porcjami (działa też na mmap)."""
    total = 0
    for start in range(0, len(chrom_array), chunk):
        total += int(np.count_nonzero(chrom_array[start : start + chunk] == N_CODE))
    return total


def encode_fasta_to_npy(
    fasta_path: str | Path,
    out_dir: str | Path,
    chroms: list[str],
    verbose: bool = True,
    skip_existing: bool = False,
) -> dict[str, ChromStats]:
    """Koduje wybrane chromosomy z FASTA do `out_dir/<chrom>.npy` (uint8).

    Zostawiamy tylko chromosomy z listy `chroms` (u nas 1–22 i X); Y, MT
    i sekwencje nieumieszczone pomijamy (TECHNICAL §5). Zapis idzie przez
    plik tymczasowy, bo długości chromosomu nie znamy przed końcem rekordu.
    `skip_existing=True` pozwala dokończyć przerwane kodowanie bez powtarzania
    już zapisanych chromosomów.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    wanted = set(chroms)
    stats: dict[str, ChromStats] = {}

    for name, seq_lines in iter_fasta(fasta_path):
        if name not in wanted:
            continue
        out_path = out_dir / f"{name}.npy"
        if skip_existing and out_path.exists():
            arr = np.load(out_path, mmap_mode="r")
            stats[name] = ChromStats(name=name, length=int(arr.shape[0]), n_count=count_n(arr))
            if verbose:
                print(f"  {name:>2}  pomijam (już zakodowany, {stats[name].length:,} nt)")
            continue
        tmp_path = out_dir / f".{name}.u8.tmp"
        length = 0
        n_count = 0
        with open(tmp_path, "wb") as tmp:
            for line in seq_lines:
                if not line:
                    continue
                codes = encode(line)
                tmp.write(codes.tobytes())
                length += codes.size
                n_count += int(np.count_nonzero(codes == N_CODE))
        if length == 0:
            tmp_path.unlink()
            continue
        _finalize_chrom(tmp_path, out_path, length)
        stats[name] = ChromStats(name=name, length=length, n_count=n_count)
        if verbose:
            s = stats[name]
            print(f"  {name:>2}  {s.length:>12,} nt   N: {s.n_frac:6.2%}")

    missing = sorted(wanted - set(stats))
    if missing:
        raise RuntimeError(
            f"W pliku FASTA brakuje chromosomów: {', '.join(missing)}. "
            "Czy to zestaw podstawowy (primary assembly) z Ensembl?"
        )
    return stats


def load_chrom(genome_dir: str | Path, chrom: str) -> np.ndarray:
    """Czyta zakodowany chromosom bez wczytywania go do pamięci (mmap)."""
    path = Path(genome_dir) / f"{chrom}.npy"
    if not path.exists():
        raise FileNotFoundError(f"brak {path} — uruchom scripts/01_prepare_genome.py")
    return np.load(path, mmap_mode="r")


def load_genome(genome_dir: str | Path, chroms: list[str]) -> dict[str, np.ndarray]:
    """Słownik chromosom → tablica (mmap) dla wszystkich chromosomów z configu."""
    return {c: load_chrom(genome_dir, c) for c in chroms}
