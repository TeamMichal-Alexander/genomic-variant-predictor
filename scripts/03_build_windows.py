#!/usr/bin/env python
"""Wycinanie okien DNA 512 nt dla zbiorów S_main i T (TECHNICAL §7).

Wejście:  data/processed/{S_main,T_ids}.parquet, data/genome/*.npy
Wyjście:  data/processed/windows_S.npy, alt_S.npy, windows_T.npy, alt_T.npy + meta.json

Zapisujemy tylko okna REF i same litery ALT. Pełne okno ALT powstaje w locie podczas
ekstrakcji reprezentacji — różni się od REF dokładnie jednym bajtem, więc zapisywanie
go podwajałoby miejsce bez żadnego zysku.

Przykład:
    python scripts/03_build_windows.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia.genome import decode, load_genome  # noqa: E402
from wyrocznia.utils import load_config, resolve_path, write_meta  # noqa: E402
from wyrocznia.windows import check_windows_against_table, extract_windows, window_size  # noqa: E402


def build_for_set(
    name: str,
    table_path: Path,
    genome: dict[str, np.ndarray],
    cfg: dict,
    out_dir: Path,
    suffix: str,
) -> dict[str, object]:
    """Buduje i zapisuje okna dla jednego zbioru wariantów."""
    if not table_path.exists():
        raise SystemExit(f"Brak {table_path} — uruchom najpierw scripts/02_build_variants.py")

    df = pd.read_parquet(table_path)
    print(f"\n{name}: {len(df):,} wariantów z {table_path.name}")

    windows, alt = extract_windows(df, genome, cfg)
    # Kontrola po złożeniu tablicy: kształt i litera REF na pozycji wariantu.
    check_windows_against_table(windows, df, cfg)

    windows_path = out_dir / f"windows_{suffix}.npy"
    alt_path = out_dir / f"alt_{suffix}.npy"
    np.save(windows_path, windows)
    np.save(alt_path, alt)

    size_mb = (windows.nbytes + alt.nbytes) / 1024**2
    print(f"  {windows_path.name}: {windows.shape}  {alt_path.name}: {alt.shape}  ({size_mb:.1f} MB)")

    _, var_index = window_size(cfg)
    if len(df):
        row = 0
        print(
            f"  kontrola wiersza {row}: chr{df['chrom'].iloc[row]}:{df['pos'].iloc[row]} "
            f"REF={df['ref'].iloc[row]} ALT={df['alt'].iloc[row]} → okno "
            f"...{decode(windows[row, var_index - 3 : var_index])}"
            f"[{decode(windows[row, var_index : var_index + 1])}]"
            f"{decode(windows[row, var_index + 1 : var_index + 4])}..."
        )
    return {"n": int(len(df)), "windows": str(windows_path.name), "shape": list(windows.shape)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    processed_dir = resolve_path(cfg, "processed")
    genome_dir = resolve_path(cfg, "genome")

    window, var_index = window_size(cfg)
    print(f"Okno {window} nt, wariant na indeksie {var_index}")
    print("Wczytuję genom (mmap)...")
    genome = load_genome(genome_dir, cfg["data"]["chroms"])

    stats = {
        "S_main": build_for_set("S_main", processed_dir / "S_main.parquet", genome, cfg, processed_dir, "S"),
        "T": build_for_set("T", processed_dir / "T_ids.parquet", genome, cfg, processed_dir, "T"),
    }

    write_meta(processed_dir / "windows_meta", cfg, extra={"script": "03_build_windows.py", "sets": stats})
    print("\nGotowe.")


if __name__ == "__main__":
    main()
