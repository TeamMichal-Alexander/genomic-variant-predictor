"""Audyt przecieku: S_main ∩ T oraz rozłączność genowa foldów (TECHNICAL §13.4, §17).

Testy działają dwutorowo:

* na danych **syntetycznych** — zawsze, sprawdzają samą logikę audytu (również to, że
  audyt potrafi wykryć przeciek, a nie tylko go nie znaleźć);
* na danych **prawdziwych** — jeśli `data/processed/` istnieje; to one domykają warunek
  z §13.4 przed etapem E5.
"""

from __future__ import annotations

import pandas as pd
import pytest

from wyrocznia.clinvar import leakage_report
from wyrocznia.utils import REPO_ROOT

PROCESSED = REPO_ROOT / "data" / "processed"
S_MAIN_PATH = PROCESSED / "S_main.parquet"
T_IDS_PATH = PROCESSED / "T_ids.parquet"

real_data = pytest.mark.skipif(
    not (S_MAIN_PATH.exists() and T_IDS_PATH.exists()),
    reason="brak data/processed/*.parquet — uruchom scripts/02_build_variants.py",
)


# --- logika audytu na danych syntetycznych ----------------------------------


def frames(
    s_ids: list[int],
    s_genes: list[str],
    t_ids: list[int],
    t_genes: list[str],
    folds: list[int] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    s_main = pd.DataFrame({"variation_id": s_ids, "gene": s_genes})
    if folds is not None:
        s_main["fold"] = folds
    return s_main, pd.DataFrame({"variation_id": t_ids, "gene": t_genes})


def test_clean_split_has_no_leakage():
    s_main, t_ids = frames([1, 2, 3], ["A", "A", "B"], [10, 11], ["C", "D"], folds=[0, 0, 1])
    report = leakage_report(s_main, t_ids)
    assert report == {"shared_ids": [], "shared_genes": [], "genes_in_multiple_folds": []}


def test_detects_shared_variation_id():
    s_main, t_ids = frames([1, 2], ["A", "B"], [2, 10], ["C", "D"], folds=[0, 1])
    assert leakage_report(s_main, t_ids)["shared_ids"] == [2]


def test_detects_shared_gene():
    s_main, t_ids = frames([1, 2], ["A", "B"], [10, 11], ["B", "C"], folds=[0, 1])
    assert leakage_report(s_main, t_ids)["shared_genes"] == ["B"]


def test_detects_gene_split_between_folds():
    # Gen "A" trafił do dwóch foldów — walidacja krzyżowa przestaje być rozłączna genowo.
    s_main, t_ids = frames([1, 2, 3], ["A", "A", "B"], [10], ["C"], folds=[0, 1, 1])
    assert leakage_report(s_main, t_ids)["genes_in_multiple_folds"] == ["A"]


def test_detects_several_problems_at_once():
    s_main, t_ids = frames([1, 2, 3], ["A", "A", "B"], [3, 10], ["B", "C"], folds=[0, 1, 0])
    report = leakage_report(s_main, t_ids)
    assert report["shared_ids"] == [3]
    assert report["shared_genes"] == ["B"]
    assert report["genes_in_multiple_folds"] == ["A"]


def test_works_without_fold_column():
    s_main, t_ids = frames([1], ["A"], [2], ["B"])
    assert leakage_report(s_main, t_ids)["genes_in_multiple_folds"] == []


def test_works_on_empty_frames():
    s_main, t_ids = frames([], [], [], [], folds=[])
    report = leakage_report(s_main, t_ids)
    assert all(not v for v in report.values())


# --- prawdziwe zbiory -------------------------------------------------------


@pytest.fixture
def real_sets() -> tuple[pd.DataFrame, pd.DataFrame]:
    return pd.read_parquet(S_MAIN_PATH), pd.read_parquet(T_IDS_PATH)


@real_data
def test_real_sets_have_no_leakage(real_sets):
    s_main, t_ids = real_sets
    report = leakage_report(s_main, t_ids)
    assert report["shared_ids"] == [], f"wspólne warianty S_main ∩ T: {report['shared_ids'][:10]}"
    assert report["shared_genes"] == [], f"wspólne geny S_main ∩ T: {report['shared_genes'][:10]}"
    assert report["genes_in_multiple_folds"] == [], (
        f"geny rozdzielone między foldy: {report['genes_in_multiple_folds'][:10]}"
    )


@real_data
def test_real_s_main_columns_and_folds(real_sets, cfg):
    s_main, _ = real_sets
    assert list(s_main.columns) == [
        "variation_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "gene",
        "label",
        "stars",
        "fold",
    ]
    assert set(s_main["fold"]) == set(range(int(cfg["data"]["n_folds"])))
    assert s_main["fold"].notna().all()
    assert set(s_main["label"].unique()) <= {0, 1}
    assert (s_main["stars"] >= int(cfg["data"]["min_stars"])).all()


@real_data
def test_real_t_ids_carry_no_labels(real_sets):
    _, t_ids = real_sets
    # Plomba: w T_ids nie może być niczego, co ujawnia klasyfikację z 2026 roku.
    assert list(t_ids.columns) == ["variation_id", "chrom", "pos", "ref", "alt", "gene"]
    forbidden = {"label", "label_2026", "var_class", "stars_2026"}
    assert not forbidden & set(t_ids.columns)


@real_data
def test_real_sets_have_unique_variants(real_sets):
    s_main, t_ids = real_sets
    assert s_main["variation_id"].is_unique
    assert t_ids["variation_id"].is_unique
    # F10 zostawia jeden rekord na zmianę (chrom, pos, ref, alt).
    assert not s_main.duplicated(subset=["chrom", "pos", "ref", "alt"]).any()


@real_data
def test_real_folds_are_roughly_balanced(real_sets):
    s_main, _ = real_sets
    sizes = s_main["fold"].value_counts()
    # Podział po genach nie da idealnie równych foldów, ale żaden nie powinien
    # być pusty ani wielokrotnie większy od pozostałych.
    assert sizes.min() > 0
    assert sizes.max() / sizes.min() < 3
