"""Konfiguracja pytest: dodaje `src/` do ścieżki importów, żeby testy i skrypty
widziały pakiet `wyrocznia` bez instalowania go (pip install -e)."""

import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))
