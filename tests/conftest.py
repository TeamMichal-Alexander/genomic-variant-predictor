"""Wspólne fixture'y testów E1."""

from __future__ import annotations

from typing import Any

import numpy as np
import pytest

from synthetic import make_genome
from wyrocznia.utils import REPO_ROOT, load_config


@pytest.fixture
def cfg() -> dict[str, Any]:
    """Prawdziwy config projektu — testy mają sprawdzać ustawienia, których naprawdę używamy."""
    return load_config(REPO_ROOT / "configs" / "default.yaml")


@pytest.fixture
def genome() -> dict[str, np.ndarray]:
    """Sztuczny genom: chromosomy 1, 2 i X po 2000 nt, z blokiem N (patrz `synthetic`)."""
    return make_genome()
