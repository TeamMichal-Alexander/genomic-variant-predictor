#!/usr/bin/env python
"""Tabele do sprawozdania z plików wyników (OpenSpec e11-docs-release).

Składa `docs/sprawozdanie_tabele.md` wyłącznie z plików w `results/` — niczego nie liczy od nowa.
Po każdej zmianie wyników uruchom ponownie; test `tests/test_report.py` pilnuje aktualności.

Przykład:
    python scripts/12_report_tables.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia import report as RP  # noqa: E402
from wyrocznia.utils import REPO_ROOT  # noqa: E402


def main() -> None:
    out = RP.write(REPO_ROOT)
    print(f"Zapisano {out.relative_to(REPO_ROOT)} ({len(out.read_text(encoding='utf-8').splitlines())} wierszy)")


if __name__ == "__main__":
    main()
