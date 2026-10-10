"""Testy kodowania genomu (TECHNICAL §5, §17)."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pytest

from wyrocznia.genome import (
    BASE_TO_CODE,
    N_CODE,
    base_at,
    code_of,
    count_n,
    decode,
    encode,
    encode_fasta_to_npy,
    iter_fasta,
    load_chrom,
    reverse_complement,
)

#: Długość chromosomu 1 w GRCh38 — kontrola z §5.
CHR1_LENGTH = 248_956_422

REPO_ROOT = Path(__file__).resolve().parents[1]
GENOME_DIR = REPO_ROOT / "data" / "genome"


# --- kodowanie liter ---------------------------------------------------------


def test_encode_acgtn():
    assert encode(b"ACGTN").tolist() == [0, 1, 2, 3, 4]


def test_encode_lowercase_like_uppercase():
    # Genom Ensembl ma fragmenty zapisane małymi literami (maskowanie powtórzeń).
    assert encode(b"acgtn").tolist() == encode(b"ACGTN").tolist()


def test_encode_unknown_chars_become_n():
    # Kody IUPAC (R, Y, ...) i znaki śmieciowe traktujemy jak N.
    assert encode(b"RYKMWS-*").tolist() == [N_CODE] * 8


def test_encode_dtype_and_length():
    arr = encode(b"ACGT" * 10)
    assert arr.dtype == np.uint8
    assert arr.size == 40


def test_code_of_and_decode_roundtrip():
    assert BASE_TO_CODE == {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}
    for base, code in BASE_TO_CODE.items():
        assert code_of(base) == code
    assert decode(encode(b"ACGTNA")) == "ACGTNA"
    assert code_of("g") == 2
    with pytest.raises(ValueError):
        code_of("AC")


def test_reverse_complement():
    # A↔T, C↔G, odwrócona kolejność; N zostaje N (TECHNICAL §9.1).
    assert decode(reverse_complement(encode(b"AACGTN"))) == "NACGTT"
    seq = encode(b"ACGTTGCAN")
    assert decode(reverse_complement(reverse_complement(seq))) == decode(seq)


# --- konwencja pozycji (VCF 1-based vs tablica 0-based) ----------------------


def test_base_at_is_one_based():
    arr = encode(b"ACGT")
    assert base_at(arr, 1) == code_of("A")
    assert base_at(arr, 4) == code_of("T")


def test_base_at_rejects_out_of_range():
    arr = encode(b"ACGT")
    for pos in (0, -1, 5):
        with pytest.raises(IndexError):
            base_at(arr, pos)


def test_count_n_counts_in_chunks():
    arr = encode(b"ACNNGTNA")
    assert count_n(arr) == 3
    assert count_n(arr, chunk=3) == 3


# --- parsowanie FASTA i zapis .npy ------------------------------------------


@pytest.fixture
def mini_fasta(tmp_path: Path) -> Path:
    """Mały FASTA (gzip) w stylu Ensembl: nagłówek z opisem, sekwencja łamana na linie."""
    text = (
        ">1 dna:chromosome chromosome:GRCh38:1:1:20:1 REF\n"
        "ACGTacgtNN\n"
        "ACGTACGTAC\n"
        ">2 dna:chromosome chromosome:GRCh38:2:1:8:1 REF\n"
        "ACGTACGT\n"
        ">MT dna:chromosome chromosome:GRCh38:MT:1:4:1 REF\n"
        "AAAA\n"
    )
    path = tmp_path / "mini.fa.gz"
    with gzip.open(path, "wt") as f:
        f.write(text)
    return path


def test_iter_fasta_reads_all_records(mini_fasta: Path):
    records = {name: b"".join(lines) for name, lines in iter_fasta(mini_fasta)}
    assert list(records) == ["1", "2", "MT"]
    assert records["1"] == b"ACGTacgtNNACGTACGTAC"
    assert records["2"] == b"ACGTACGT"


def test_iter_fasta_allows_skipping_records(mini_fasta: Path):
    # Pomijamy sekwencję chromosomu 1 bez czytania — parser musi sam domknąć rekord.
    names = []
    for name, lines in iter_fasta(mini_fasta):
        names.append(name)
        if name == "2":
            assert b"".join(lines) == b"ACGTACGT"
    assert names == ["1", "2", "MT"]


def test_iter_fasta_strips_chr_prefix(tmp_path: Path):
    path = tmp_path / "ucsc.fa"
    path.write_text(">chr7 opis\nACGT\n")
    assert [name for name, _ in iter_fasta(path)] == ["7"]


def test_encode_fasta_to_npy_writes_only_wanted_chroms(mini_fasta: Path, tmp_path: Path):
    out = tmp_path / "genome"
    stats = encode_fasta_to_npy(mini_fasta, out, ["1", "2"], verbose=False)

    assert sorted(p.name for p in out.glob("*.npy")) == ["1.npy", "2.npy"]  # MT pominięty
    assert stats["1"].length == 20
    assert stats["1"].n_count == 2
    assert stats["1"].n_frac == pytest.approx(0.1)

    arr = load_chrom(out, "1")
    assert decode(arr) == "ACGTACGTNNACGTACGTAC"  # małe litery zapisane jak wielkie
    assert arr.dtype == np.uint8
    assert not list(out.glob(".*tmp"))  # plik tymczasowy sprzątnięty


def test_encode_fasta_to_npy_raises_on_missing_chrom(mini_fasta: Path, tmp_path: Path):
    with pytest.raises(RuntimeError, match="brakuje chromosomów"):
        encode_fasta_to_npy(mini_fasta, tmp_path / "g", ["1", "X"], verbose=False)


def test_encode_fasta_to_npy_skip_existing(mini_fasta: Path, tmp_path: Path):
    out = tmp_path / "genome"
    encode_fasta_to_npy(mini_fasta, out, ["1"], verbose=False)
    before = (out / "1.npy").stat().st_mtime_ns

    stats = encode_fasta_to_npy(mini_fasta, out, ["1"], verbose=False, skip_existing=True)
    assert (out / "1.npy").stat().st_mtime_ns == before  # plik nietknięty
    assert stats["1"].length == 20 and stats["1"].n_count == 2


def test_load_chrom_missing_file(tmp_path: Path):
    with pytest.raises(FileNotFoundError, match="01_prepare_genome"):
        load_chrom(tmp_path, "1")


# --- kontrola na prawdziwym genomie (jeśli jest na dysku) -------------------


@pytest.mark.skipif(
    not (GENOME_DIR / "1.npy").exists(),
    reason="brak data/genome/1.npy — uruchom scripts/01_prepare_genome.py",
)
def test_real_chr1_length_and_n_fraction():
    arr = load_chrom(GENOME_DIR, "1")
    assert arr.shape[0] == CHR1_LENGTH
    assert count_n(arr) / arr.shape[0] < 0.10
