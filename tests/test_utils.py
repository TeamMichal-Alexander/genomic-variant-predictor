"""Testy narzędzi wspólnych: urządzenie, ziarna, config, manifest (TECHNICAL §2, §18)."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pytest
import torch

from wyrocznia.utils import (
    REPO_ROOT,
    find_clinvar_files,
    get_device,
    load_config,
    read_vcf_file_date,
    record_download,
    resolve_path,
    set_seed,
    sha256_file,
    write_meta,
)

CONFIG_PATH = REPO_ROOT / "configs" / "default.yaml"


def test_get_device_returns_known_backend():
    assert get_device() in {"cuda", "mps", "cpu"}


def test_set_seed_makes_draws_reproducible():
    set_seed(0)
    a = (np.random.rand(5), torch.rand(5))
    set_seed(0)
    b = (np.random.rand(5), torch.rand(5))
    assert np.allclose(a[0], b[0])
    assert torch.allclose(a[1], b[1])


def test_default_config_has_values_from_technical():
    cfg = load_config(CONFIG_PATH)
    assert cfg["data"]["window"] == 512
    assert cfg["data"]["var_index"] == 256
    assert len(cfg["data"]["chroms"]) == 23  # 1–22 i X
    assert cfg["data"]["clinvar_archive_year"] == 2023  # wydanie do testu czasowego (§4)
    assert cfg["model"]["n_layer"] == 6 and cfg["model"]["d_model"] == 256
    assert cfg["model"]["vocab_size"] == 5
    assert cfg["train"]["steps"] == 16000 and cfg["train"]["batch_size"] == 64
    assert cfg["train"]["seeds"] == [0, 1, 2]


def test_load_config_rejects_non_mapping(tmp_path: Path):
    bad = tmp_path / "bad.yaml"
    bad.write_text("- a\n- b\n")
    with pytest.raises(ValueError):
        load_config(bad)


def test_resolve_path_is_relative_to_repo_root():
    cfg = load_config(CONFIG_PATH)
    assert resolve_path(cfg, "genome") == REPO_ROOT / "data" / "genome"
    assert resolve_path(cfg, "genome", root=Path("/x")) == Path("/x/data/genome")


def test_sha256_file(tmp_path: Path):
    p = tmp_path / "a.txt"
    p.write_bytes(b"abc")
    # Znana suma SHA-256 napisu "abc".
    assert sha256_file(p) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_read_vcf_file_date(tmp_path: Path):
    p = tmp_path / "clinvar.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write("##fileformat=VCFv4.1\n##fileDate=20230107\n#CHROM\tPOS\n1\t100\n")
    assert read_vcf_file_date(p) == "2023-01-07"


def test_read_vcf_file_date_missing_header(tmp_path: Path):
    p = tmp_path / "plain.vcf"
    p.write_text("##fileformat=VCFv4.1\n#CHROM\tPOS\n")
    assert read_vcf_file_date(p) is None


def test_find_clinvar_files_splits_archive_and_current(tmp_path: Path):
    for name in ("clinvar_20230107.vcf.gz", "clinvar_20261004.vcf.gz"):
        (tmp_path / name).write_bytes(b"")
    archive, current = find_clinvar_files(tmp_path, 2023)
    assert archive.name == "clinvar_20230107.vcf.gz"
    assert current.name == "clinvar_20261004.vcf.gz"


def test_find_clinvar_files_follows_config_year(tmp_path: Path):
    # §4 przewiduje zapasowe wydanie ze stycznia 2022 — po zmianie roku w configu
    # ten sam katalog musi dać inny podział, bez dotykania kodu.
    for name in ("clinvar_20220130.vcf.gz", "clinvar_20261004.vcf.gz"):
        (tmp_path / name).write_bytes(b"")
    archive, current = find_clinvar_files(tmp_path, 2022)
    assert archive.name == "clinvar_20220130.vcf.gz"
    assert current.name == "clinvar_20261004.vcf.gz"
    # Przy roku 2023 archiwum nie istnieje, a plik z 2022 staje się "nie-archiwalnym".
    archive_2023, _ = find_clinvar_files(tmp_path, 2023)
    assert archive_2023 is None


def test_find_clinvar_files_ignores_md5_and_prefers_gz(tmp_path: Path):
    (tmp_path / "clinvar_20230107.vcf.gz").write_bytes(b"")
    (tmp_path / "clinvar_20230107.vcf").write_bytes(b"")
    (tmp_path / "clinvar_20230107.vcf.gz.md5").write_text("abc  plik\n")
    archive, current = find_clinvar_files(tmp_path, 2023)
    # Spakowany ma pierwszeństwo — tylko jego da się sprawdzić (gzip -t, md5).
    assert archive.name == "clinvar_20230107.vcf.gz"
    assert current is None


def test_find_clinvar_files_falls_back_to_unpacked(tmp_path: Path):
    (tmp_path / "clinvar_20261004.vcf").write_bytes(b"")
    archive, current = find_clinvar_files(tmp_path, 2023)
    assert archive is None
    assert current.name == "clinvar_20261004.vcf"


def test_find_clinvar_files_on_empty_or_missing_dir(tmp_path: Path):
    assert find_clinvar_files(tmp_path, 2023) == (None, None)
    assert find_clinvar_files(tmp_path / "nie-ma", 2023) == (None, None)


def test_record_download_fills_manifest(tmp_path: Path):
    manifest = tmp_path / "MANIFEST.json"
    manifest.write_text(json.dumps({"clinvar_old": {"url": "http://x", "sha256": None}}))
    vcf = tmp_path / "clinvar_20230107.vcf.gz"
    with gzip.open(vcf, "wt") as f:
        f.write("##fileDate=20230107\n#CHROM\n")

    entry = record_download(manifest, "clinvar_old", vcf)
    assert entry["file"] == "clinvar_20230107.vcf.gz"
    assert entry["fileDate"] == "2023-01-07"
    assert entry["sha256"] == sha256_file(vcf)
    assert entry["url"] == "http://x"  # pola wpisane ręcznie zostają

    saved = json.loads(manifest.read_text())
    assert saved["clinvar_old"] == entry


def test_record_download_reads_date_from_unpacked_vcf(tmp_path: Path):
    # Dane mogą przyjść rozpakowane (np. z przeglądarki) — datę wydania
    # musimy odczytać tak samo jak z .vcf.gz.
    manifest = tmp_path / "MANIFEST.json"
    manifest.write_text(json.dumps({}))
    vcf = tmp_path / "clinvar_20261004.vcf"
    vcf.write_text("##fileDate=2026-10-04\n#CHROM\n1\t100\n")

    entry = record_download(manifest, "clinvar_new", vcf)
    assert entry["fileDate"] == "2026-10-04"


def test_write_meta_contains_config_and_commit(tmp_path: Path):
    cfg = load_config(CONFIG_PATH)
    path = write_meta(tmp_path / "out", cfg, extra={"script": "test"})
    meta = json.loads(path.read_text())
    assert meta["config"]["data"]["window"] == 512
    assert meta["script"] == "test"
    assert set(meta) >= {"date", "git_commit", "device", "platform", "libraries", "config"}
