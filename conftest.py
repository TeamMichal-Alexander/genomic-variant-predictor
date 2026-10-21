"""Konfiguracja pytest: dodaje `src/` do ścieżki importów, żeby testy i skrypty
widziały pakiet `wyrocznia` bez instalowania go (pip install -e)."""

import sys
from pathlib import Path

import pytest

SRC = Path(__file__).resolve().parent / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))


# --- testy wolne (marker `slow`) ---------------------------------------------
# Domyślnie pomijane, żeby `pytest -q` trwał sekundy. Uruchamiamy je świadomie:
# `pytest -q --slow` (np. pełne przeuczenie modelu przed treningiem próbnym).


def pytest_addoption(parser):
    parser.addoption("--slow", action="store_true", default=False, help="uruchom także testy oznaczone @pytest.mark.slow")


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: test wolny, uruchamiany tylko z opcją --slow")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--slow"):
        return
    skip_slow = pytest.mark.skip(reason="test wolny — uruchom z --slow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip_slow)
