"""Strażnik plomby: kto w ogóle *może* tknąć data/sealed/ (TECHNICAL §13.2).

Etykiety 2026 dla zbioru T są zaplombowane do momentu zacommitowania predykcji.
Ten test nie pozwala, by ścieżka `sealed` wyciekła do innych modułów — ani
ludzką pomyłką, ani przez asystenta AI. Celowo działa na poziomie tekstu plików:
nie da się go obejść "przypadkiem".
"""

from __future__ import annotations

import subprocess
from pathlib import Path

from wyrocznia.utils import REPO_ROOT

#: Jedyne pliki, w których słowo `sealed` jest dozwolone.
ALLOWED = {
    "02_build_variants.py",  # zapis etykiet
    "09_evaluate_timetest.py",  # odczyt po tagu predictions-sealed
}

SEARCH_DIRS = ("src", "scripts")
SUFFIXES = {".py", ".sh"}


def _code_files() -> list[Path]:
    files: list[Path] = []
    for d in SEARCH_DIRS:
        for path in sorted((REPO_ROOT / d).rglob("*")):
            if path.suffix in SUFFIXES and "__pycache__" not in path.parts:
                files.append(path)
    return files


def test_sealed_path_only_in_allowed_scripts():
    offenders = []
    for path in _code_files():
        if path.name in ALLOWED:
            continue
        text = path.read_text(encoding="utf-8", errors="replace").lower()
        if "sealed" in text:
            offenders.append(str(path.relative_to(REPO_ROOT)))
    assert not offenders, (
        "Słowo 'sealed' pojawiło się poza dozwolonymi skryptami: "
        f"{offenders}. Dozwolone: {sorted(ALLOWED)} (TECHNICAL §13.2)."
    )


def test_search_actually_covers_some_files():
    # Gdyby ktoś przeniósł kod, test powyżej przeszedłby "na pusto".
    assert len(_code_files()) >= 2


def test_sealed_directory_is_not_tracked_by_git():
    out = subprocess.run(
        ["git", "check-ignore", "-q", "data/sealed/T_labels_SEALED.parquet"],
        cwd=REPO_ROOT,
    )
    assert out.returncode == 0, "data/sealed/ musi być w .gitignore — plomba nie może trafić do repo"
