#!/usr/bin/env python
"""Prerejestracja oceny na zbiorze T (OpenSpec e4-prereg, TECHNICAL §13.3).

Składa `results/prereg.json` i `results/prereg.md` z deklaracji w sekcji `prereg` konfiguracji
i z wyników walidacji krzyżowej na S_main (warstwa z reguły D3, C = moda z foldów i seedów).
Nie czyta niczego ze zbioru T. Istniejącej prerejestracji nie nadpisuje.

Przykłady:
    python scripts/07g_prereg.py --config configs/default.yaml --dry-run   # podgląd, bez zapisu
    python scripts/07g_prereg.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia import prereg as PR  # noqa: E402
from wyrocznia.utils import REPO_ROOT, load_config, write_meta  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--dry-run", action="store_true", help="wypisz plan, niczego nie zapisuj")
    args = ap.parse_args()

    cfg = load_config(args.config)
    try:
        d, text = PR.run(cfg, REPO_ROOT, dry_run=args.dry_run)
    except FileExistsError as e:
        sys.exit(f"BŁĄD: {e}")
    print(text)
    if args.dry_run:
        print("(podgląd — nic nie zapisano)")
        return
    p = cfg["prereg"]
    write_meta(REPO_ROOT / p["meta_dir"], cfg, extra={"script": "07g_prereg.py"})
    print(f"Zapisano: {p['out_json']}, {p['out_md']}")


if __name__ == "__main__":
    main()
