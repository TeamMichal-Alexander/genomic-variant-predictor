#!/usr/bin/env python
"""Kodowanie genomu GRCh38 do tablic uint8 (TECHNICAL §5).

Wejście:  data/raw/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
Wyjście:  data/genome/<chrom>.npy  (A=0, C=1, G=2, T=3, N=4) + meta.json

Przykład:
    python scripts/01_prepare_genome.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia.genome import encode_fasta_to_npy  # noqa: E402
from wyrocznia.utils import load_config, resolve_path, sha256_file, write_meta  # noqa: E402

#: Kontrola poprawności: długość chr1 w GRCh38 (TECHNICAL §5).
CHR1_LENGTH = 248_956_422


def find_fasta(raw_dir: Path, manifest_path: Path) -> Path:
    """Szuka pliku FASTA: najpierw po nazwie z manifestu, potem po wzorcu nazwy."""
    if manifest_path.exists():
        with open(manifest_path, "r", encoding="utf-8") as f:
            name = (json.load(f).get("genome") or {}).get("file")
        if name and (raw_dir / name).exists():
            return raw_dir / name
    candidates = sorted(raw_dir.glob("*.dna.primary_assembly.fa*")) or sorted(raw_dir.glob("*.fa.gz"))
    if not candidates:
        raise SystemExit(
            f"Nie znalazłem genomu w {raw_dir}. Uruchom scripts/00_download.sh "
            "albo wskaż plik przez --fasta."
        )
    return candidates[0]


def check_manifest_sha(manifest_path: Path, fasta: Path) -> None:
    """Porównuje SHA-256 pliku z wartością w manifeście (jeśli jest wpisana)."""
    if not manifest_path.exists():
        return
    with open(manifest_path, "r", encoding="utf-8") as f:
        expected = (json.load(f).get("genome") or {}).get("sha256")
    if not expected:
        print("Uwaga: manifest nie ma SHA-256 genomu — pomijam kontrolę "
              "(uzupełni ją scripts/00_download.sh).")
        return
    print("Liczę SHA-256 genomu (chwilę to potrwa)...")
    actual = sha256_file(fasta)
    if actual != expected:
        raise SystemExit(
            f"SHA-256 genomu nie zgadza się z manifestem!\n  manifest: {expected}\n  plik:     {actual}"
        )
    print("SHA-256 zgodne z manifestem.")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--fasta", default=None, help="ścieżka do FASTA (domyślnie z manifestu / data/raw)")
    ap.add_argument("--skip-existing", action="store_true", help="nie koduj ponownie gotowych chromosomów")
    ap.add_argument("--skip-sha", action="store_true", help="pomiń kontrolę SHA-256 (szybciej przy testach)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    chroms: list[str] = cfg["data"]["chroms"]
    raw_dir = resolve_path(cfg, "raw")
    genome_dir = resolve_path(cfg, "genome")
    manifest_path = resolve_path(cfg, "manifest")

    fasta = Path(args.fasta) if args.fasta else find_fasta(raw_dir, manifest_path)
    print(f"FASTA:  {fasta}")
    print(f"Wyjście: {genome_dir}")
    if not args.skip_sha:
        check_manifest_sha(manifest_path, fasta)

    print(f"Koduję {len(chroms)} chromosomów (1–22, X); Y, MT i sekwencje nieumieszczone pomijam:")
    stats = encode_fasta_to_npy(fasta, genome_dir, chroms, skip_existing=args.skip_existing)

    total = sum(s.length for s in stats.values())
    total_n = sum(s.n_count for s in stats.values())
    print(f"\nRazem: {total:,} nt, N: {total_n / total:.2%}")

    # Kontrola poprawności z §5 — zła długość chr1 oznacza inny zestaw genomu.
    if "1" in stats and stats["1"].length != CHR1_LENGTH:
        print(
            f"UWAGA: długość chr1 = {stats['1'].length:,}, oczekiwano {CHR1_LENGTH:,}. "
            "To prawdopodobnie inny zestaw niż GRCh38 primary assembly — zapisz to w dzienniku."
        )

    write_meta(
        genome_dir,
        cfg,
        extra={
            "script": "01_prepare_genome.py",
            "fasta": str(fasta),
            "chrom_lengths": {k: v.length for k, v in stats.items()},
            "chrom_n_fraction": {k: round(v.n_frac, 6) for k, v in stats.items()},
            "total_length": total,
        },
    )
    print(f"Zapisano {genome_dir / 'meta.json'}")


if __name__ == "__main__":
    main()
