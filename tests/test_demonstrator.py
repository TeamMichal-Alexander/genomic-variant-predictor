"""Testy demonstratora `docs/demonstrator.html`.

Strona ma wszystkie dane osadzone w bloku ``<script id="demo-data" type="application/json">``.
Test odtwarza te dane z plików w ``results/`` (i sekwencje z ``data/genome/``, jeśli genom jest
na dysku) i sprawdza zgodność — czyli że nikt nie zmienił liczb na stronie ręcznie, bez źródła.
Do tego kilka kontroli samodzielności pliku (offline, bez zasobów z sieci).
"""

from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "demonstrator.html"
LETTERS = "ACGTN"


@pytest.fixture(scope="module")
def data() -> dict:
    m = re.search(
        r'<script id="demo-data" type="application/json">(.*?)</script>',
        PAGE.read_text(encoding="utf-8"),
        re.S,
    )
    assert m, "brak bloku demo-data w demonstrator.html"
    return json.loads(m.group(1))


def test_no_external_resources() -> None:
    html = PAGE.read_text(encoding="utf-8")
    assert not re.search(r'\b(?:src|href)\s*=\s*["\']https?://', html), "strona ma działać offline"
    assert "@import" not in html


def test_variants_match_selected_csv(data: dict) -> None:
    with (ROOT / "results" / "mutagenesis" / "selected.csv").open(encoding="utf-8") as fh:
        sel = {int(r["variation_id"]): r for r in csv.DictReader(fh)}
    assert len(data["variants"]) == len(sel) == 20
    for v in data["variants"]:
        r = sel[v["id"]]
        assert (v["gene"], v["chrom"], v["pos"]) == (r["gene"], r["chrom"], int(r["pos"]))
        assert (v["ref"], v["alt"], v["category"]) == (r["ref"], r["alt"], r["category"])
        assert v["label2026"] == int(r["label_2026"])
        assert v["score"] == pytest.approx(float(r["score_main"]), abs=5e-5)


def test_delta_maps_match_parquet(data: dict) -> None:
    delta = pd.read_parquet(ROOT / "results" / "mutagenesis" / "delta_scores.parquet")
    letter_idx = {letter: i for i, letter in enumerate("ACGT")}
    checked = 0
    for v in data["variants"]:
        offsets = {off: i for i, off in enumerate(v["offsets"])}
        assert 0 not in offsets, "offset 0 to sam wariant — nie podlega zamianie"
        for group in ("pre", "rand"):
            sub = delta[(delta.variation_id == v["id"]) & (delta.group == group)]
            assert len(sub) == 300  # 100 pozycji × 3 zamiany
            for row in sub.itertuples():
                got = v[group][offsets[row.offset]][letter_idx[row.letter]]
                assert got == pytest.approx(row.delta_score, abs=5e-6)
                checked += 1
    assert checked == 12_000


def test_scores_match_predictions(data: dict) -> None:
    pred = pd.read_parquet(
        ROOT / "results" / "timetest" / "predictions.parquet",
        columns=["variation_id", "score_main"],
    ).set_index("variation_id")["score_main"]
    for v in data["variants"]:
        assert v["score"] == pytest.approx(pred.loc[v["id"]], abs=5e-4)


def test_histogram_matches_predictions(data: dict) -> None:
    pred = pd.read_parquet(
        ROOT / "results" / "timetest" / "predictions.parquet", columns=["score_main"]
    )
    h = data["hist"]
    counts, _ = np.histogram(pred["score_main"].to_numpy(), bins=h["bins"], range=(h["lo"], h["hi"]))
    assert h["counts"] == counts.tolist()
    assert h["n"] == len(pred) == 7_303


def test_layer_curves_match_t2(data: dict) -> None:
    t2 = pd.read_csv(ROOT / "results" / "tables" / "T2_probe.csv")
    down = t2[t2["pool"] == "down"]
    for key, prefix in [("pre", "pre_s"), ("rand", "rand_s")]:
        for layer, got in enumerate(data["layers"][key]):
            sub = down[(down["features"].str.startswith(prefix)) & (down["layer"] == layer)]
            assert len(sub) == 3  # trzy ziarna
            assert got == pytest.approx(sub["auc"].mean(), abs=5e-5)
    for key, feats in [("trinuc", "baseline_trinuc"), ("kmer", "baseline_kmer")]:
        assert data["layers"][key] == pytest.approx(
            float(t2.loc[t2["features"] == feats, "auc"].iloc[0]), abs=5e-5
        )


def test_sequences_match_genome(data: dict) -> None:
    genome_dir = ROOT / "data" / "genome"
    if not any(genome_dir.glob("*.npy")):
        pytest.skip("brak genomu na dysku (data/ nie jest w Git)")
    flank = data["flank"]
    for v in data["variants"]:
        g = np.load(genome_dir / f"{v['chrom']}.npy", mmap_mode="r")
        i = v["pos"] - 1  # VCF 1-based -> 0-based
        seq = "".join(LETTERS[b] for b in g[i - flank : i + flank + 1])
        assert v["seq"] == seq
        assert seq[flank] == v["ref"]
