"""Narzędzia wspólne: urządzenie, ziarna losowości, config, meta.json (TECHNICAL §2, §18)."""

from __future__ import annotations

import json
import os
import platform
import random
import subprocess
import sys
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np
import torch
import yaml

# Korzeń repozytorium: .../src/wyrocznia/utils.py -> trzy poziomy w górę.
REPO_ROOT = Path(__file__).resolve().parents[2]


def get_device() -> str:
    """Najlepsze dostępne urządzenie: cuda → mps → cpu."""
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"  # MacBook (Apple Silicon)
    return "cpu"


def set_seed(seed: int) -> None:
    """Ustawia ziarno we wszystkich generatorach, których używamy."""
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    if torch.backends.mps.is_available():
        torch.mps.manual_seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)


def load_config(path: str | Path) -> dict[str, Any]:
    """Czyta plik YAML z parametrami (configs/default.yaml)."""
    with open(path, "r", encoding="utf-8") as f:
        cfg = yaml.safe_load(f)
    if not isinstance(cfg, dict):
        raise ValueError(f"{path}: oczekiwano słownika na najwyższym poziomie")
    return cfg


def resolve_path(cfg: dict[str, Any], key: str, root: Path | None = None) -> Path:
    """Ścieżka z sekcji `paths` configu, rozwinięta względem korzenia repo."""
    rel = cfg["paths"][key]
    base = REPO_ROOT if root is None else Path(root)
    p = Path(rel)
    return p if p.is_absolute() else base / p


def git_commit() -> str:
    """Skrót aktualnego commita (albo 'unknown', gdy nie ma gita/commitów)."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=True,
        )
        return out.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return "unknown"


def library_versions() -> dict[str, str]:
    """Wersje bibliotek istotnych dla powtarzalności wyniku."""
    versions = {"python": sys.version.split()[0], "numpy": np.__version__, "torch": torch.__version__}
    for name in ("pandas", "sklearn", "pyarrow"):
        try:
            versions[name] = __import__(name).__version__
        except ImportError:
            versions[name] = "brak"
    return versions


def write_meta(out_dir: str | Path, cfg: dict[str, Any], extra: dict[str, Any] | None = None) -> Path:
    """Zapisuje `meta.json` obok wyników: config, commit, data, urządzenie, wersje (§18)."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    meta: dict[str, Any] = {
        "date": date.today().isoformat(),
        "git_commit": git_commit(),
        "device": get_device(),
        "platform": platform.platform(),
        "libraries": library_versions(),
        "config": cfg,
    }
    if extra:
        meta.update(extra)
    path = out_dir / "meta.json"
    with open(path, "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=2, ensure_ascii=False)
    return path


def sha256_file(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """Suma SHA-256 pliku, czytana strumieniowo (pliki mają po kilka GB)."""
    import hashlib

    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(chunk_size):
            h.update(chunk)
    return h.hexdigest()


def read_vcf_file_date(path: str | Path) -> str | None:
    """Data wydania z nagłówka VCF (`##fileDate=20230107`) jako `YYYY-MM-DD`.

    Potrzebna do `MANIFEST.json`: tylko ona mówi, które wydanie ClinVar
    naprawdę mamy na dysku (TECHNICAL §4).
    """
    import gzip

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:  # type: ignore[operator]
        for line in f:
            if not line.startswith("##"):
                break
            if line.startswith("##fileDate="):
                raw = line.strip().split("=", 1)[1]
                digits = raw.replace("-", "")
                if len(digits) == 8 and digits.isdigit():
                    return f"{digits[:4]}-{digits[4:6]}-{digits[6:]}"
                return raw
    return None


def df_to_markdown(df: Any, floatfmt: str = "{:.4g}") -> str:
    """Tabela `DataFrame` jako markdown, bez zależności od `tabulate`.

    `DataFrame.to_markdown()` wymaga biblioteki `tabulate`, której nie ma
    w `requirements.txt` — a raportów jakości nie warto okupować nową zależnością (§2).
    """
    columns = [str(c) for c in df.columns]

    def fmt(value: Any) -> str:
        if value is None:
            return ""
        if isinstance(value, float):
            return "" if value != value else floatfmt.format(value)  # NaN → pusto
        return str(value)

    rows = [[fmt(v) for v in record] for record in df.itertuples(index=False, name=None)]
    widths = [max(len(columns[i]), *(len(r[i]) for r in rows)) if rows else len(columns[i]) for i in range(len(columns))]

    header = "| " + " | ".join(c.ljust(w) for c, w in zip(columns, widths)) + " |"
    divider = "|" + "|".join("-" * (w + 2) for w in widths) + "|"
    body = ["| " + " | ".join(v.ljust(w) for v, w in zip(row, widths)) + " |" for row in rows]
    return "\n".join([header, divider, *body])


def _prefer_gz(paths: list[Path]) -> Path | None:
    """Z kilku plików tego samego wydania wybiera spakowany i najnowszy z nazwy.

    Spakowany ma pierwszeństwo, bo tylko on daje się sprawdzić (`gzip -t`, md5).
    """
    if not paths:
        return None
    gz = [p for p in paths if p.name.endswith(".gz")]
    return sorted(gz or paths)[-1]


def find_clinvar_files(raw_dir: str | Path, archive_year: int | str) -> tuple[Path | None, Path | None]:
    """Rozdziela pliki ClinVar w katalogu na wydanie **archiwalne** i **bieżące**.

    Oba wydania leżą w tym samym katalogu i nazywają się tak samo
    (`clinvar_<YYYYMMDD>.vcf.gz`), więc rozróżnia je tylko rok z configu.
    Rok nigdy nie jest wpisany w kodzie: bieżące wydanie to po prostu każdy
    plik ClinVar, który nie jest archiwalnym — dzięki temu skrypt nie przestanie
    działać w kolejnym roku kalendarzowym.

    Zwraca `(archiwalne, bieżące)`; brakujące pozycje jako `None`.
    """
    raw = Path(raw_dir)
    if not raw.is_dir():
        return None, None
    files = [
        p
        for p in sorted(raw.iterdir())
        if p.name.startswith("clinvar_") and p.name.endswith((".vcf", ".vcf.gz"))
    ]
    prefix = f"clinvar_{archive_year}"
    archive = _prefer_gz([p for p in files if p.name.startswith(prefix)])
    current = _prefer_gz([p for p in files if not p.name.startswith(prefix)])
    return archive, current


def record_download(manifest_path: str | Path, key: str, file_path: str | Path) -> dict[str, Any]:
    """Wpisuje do manifestu nazwę pliku, datę, SHA-256 (i `fileDate` dla VCF).

    Manifest commitujemy, dane nie — to on jest dowodem, na jakich plikach
    policzono wyniki (TECHNICAL §4).
    """
    manifest_path, file_path = Path(manifest_path), Path(file_path)
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    entry = dict(manifest.get(key) or {})
    entry["file"] = file_path.name
    entry["downloaded"] = date.today().isoformat()
    entry["sha256"] = sha256_file(file_path)
    if file_path.name.endswith((".vcf", ".vcf.gz")):
        entry["fileDate"] = read_vcf_file_date(file_path)
    manifest[key] = entry

    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
        f.write("\n")
    return entry
