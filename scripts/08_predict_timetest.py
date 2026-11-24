#!/usr/bin/env python
"""Predykcje dla zbioru T (OpenSpec e8-predict-t, TECHNICAL §13.4).

Etapy (każdy osobno, w tej kolejności):
  addendum   aneks do prerejestracji: parametry analiz wrażliwości, kontrole, zasady (bez hipotez)

Kolejne etapy (features, rehearsal, predict) dochodzą w następnych zadaniach planu.
Skrypt nie czyta etykiet T — korzysta tylko z okien, identyfikatorów i cech.

Przykłady:
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage addendum --dry-run
    python scripts/08_predict_timetest.py --config configs/default.yaml --stage addendum
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia import timetest as TT  # noqa: E402
from wyrocznia.utils import REPO_ROOT, load_config  # noqa: E402

STAGES = ("addendum",)


def stage_addendum(cfg: dict, dry_run: bool) -> None:
    try:
        _, text = TT.run_addendum(cfg, REPO_ROOT, dry_run=dry_run)
    except FileExistsError as e:
        sys.exit(f"BŁĄD: {e}")
    print(text)
    p = cfg["timetest"]
    print("(podgląd — nic nie zapisano)" if dry_run else f"Zapisano: {p['addendum_json']}, {p['addendum_md']}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--stage", required=True, choices=STAGES, help="etap do wykonania")
    ap.add_argument("--dry-run", action="store_true", help="tylko podgląd (etap addendum)")
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.stage == "addendum":
        stage_addendum(cfg, args.dry_run)


if __name__ == "__main__":
    main()
