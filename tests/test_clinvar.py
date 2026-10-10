"""Testy parsera ClinVar, normalizacji etykiet i filtrów F1–F10 (TECHNICAL §6, §17).

Każdy filtr ma w ręcznym VCF własny wiersz, który łamie **dokładnie jedną** regułę —
dzięki temu niepowodzenie testu wskazuje konkretny filtr, a nie „coś w potoku".
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd
import pytest

from wyrocznia.clinvar import (
    FILTER_ORDER,
    Funnel,
    apply_filters,
    check_row,
    iter_vcf_records,
    label_from_class,
    normalize_clnsig,
    parse_and_filter,
    parse_clinvar_vcf,
    parse_info,
    ref_match_fraction,
    stars_from_revstat,
)
from synthetic import (
    CHROM_LEN,
    MISSENSE,
    N_END,
    N_START,
    base_at_pos,
    vcf_row,
    write_vcf,
    wrong_base_at_pos,
)
from wyrocznia.genome import code_of, decode

# --- przyrząd testowy: patrz tests/synthetic.py ------------------------------

# --- parse_info -------------------------------------------------------------


def test_parse_info_keeps_only_needed_keys():
    info = "ALLELEID=1;CLNSIG=Pathogenic;CLNVC=single_nucleotide_variant;GENEINFO=BRCA1:672;RS=123"
    out = parse_info(info)
    assert out == {"CLNSIG": "Pathogenic", "CLNVC": "single_nucleotide_variant", "GENEINFO": "BRCA1:672"}
    assert "ALLELEID" not in out and "RS" not in out


def test_parse_info_handles_flags_without_value():
    # Pola typu flaga (bez '=') nie mogą wywalić parsera.
    assert parse_info("SOMATIC;CLNSIG=Benign") == {"CLNSIG": "Benign"}


def test_parse_info_empty_string():
    assert parse_info("") == {}


# --- normalizacja CLNSIG ----------------------------------------------------


@pytest.mark.parametrize(
    "value,expected",
    [
        ("Pathogenic", "P"),
        ("Likely_pathogenic", "P"),
        ("Pathogenic/Likely_pathogenic", "P"),
        ("Benign", "B"),
        ("Likely_benign", "B"),
        ("Benign/Likely_benign", "B"),
        ("Uncertain_significance", "VUS"),
    ],
)
def test_normalize_clnsig_known_classes(value: str, expected: str):
    assert normalize_clnsig(value) == expected


@pytest.mark.parametrize(
    "value,expected",
    [
        ("Pathogenic|other", "P"),
        ("Pathogenic|drug_response", "P"),
        ("Uncertain_significance|_drug_response", "VUS"),
    ],
)
def test_normalize_clnsig_truncates_at_pipe(value: str, expected: str):
    # §6.3: liczy się tylko część przed pierwszym '|'.
    assert normalize_clnsig(value) == expected


@pytest.mark.parametrize(
    "value",
    [
        "Conflicting_interpretations_of_pathogenicity",  # słownictwo 2023
        "Conflicting_classifications_of_pathogenicity",  # słownictwo 2026
        "risk_factor",
        "drug_response",
        "not_provided",
        "other",
        "association",
        "Affects",
        "Pathogenic,_low_penetrance",
        "Likely_risk_allele",
        "Uncertain_significance/Uncertain_risk_allele",
        "",
        None,
    ],
)
def test_normalize_clnsig_rejects_ambiguous(value):
    assert normalize_clnsig(value) is None


def test_label_from_class():
    assert label_from_class("P") == 1
    assert label_from_class("B") == 0
    assert label_from_class("VUS") is None
    assert label_from_class(None) is None


# --- gwiazdki ---------------------------------------------------------------


@pytest.mark.parametrize(
    "value,stars",
    [
        ("practice_guideline", 4),
        ("reviewed_by_expert_panel", 3),
        ("criteria_provided,_multiple_submitters,_no_conflicts", 2),
        ("criteria_provided,_single_submitter", 1),
        ("criteria_provided,_conflicting_interpretations", 1),
        ("criteria_provided,_conflicting_classifications", 1),
        ("no_assertion_criteria_provided", 0),
        ("no_assertion_provided", 0),
        ("no_classification_provided", 0),
        ("no_classification_for_the_single_variant", 0),
        ("no_classifications_from_unflagged_records", 0),
        ("no_interpretation_for_the_single_variant", 0),
        ("", 0),
        (None, 0),
    ],
)
def test_stars_from_revstat_table(value, stars: int):
    assert stars_from_revstat(value) == stars


def test_stars_from_revstat_unknown_warns_and_collects(caplog):
    unknown: set[str] = set()
    with caplog.at_level(logging.WARNING):
        assert stars_from_revstat("completely_new_clinvar_wording", unknown) == 0
    assert unknown == {"completely_new_clinvar_wording"}
    assert "completely_new_clinvar_wording" in caplog.text


# --- parser VCF -------------------------------------------------------------


def test_iter_vcf_records_skips_headers(tmp_path: Path):
    path = write_vcf(tmp_path / "a.vcf", [vcf_row(1), vcf_row(2)])
    recs = list(iter_vcf_records(path))
    assert len(recs) == 2
    assert recs[0]["variation_id"] == 1
    assert recs[0]["chrom"] == "1"
    assert recs[0]["pos"] == 1000
    assert recs[0]["CLNSIG"] == "Pathogenic"
    assert recs[0]["GENEINFO"] == "GENA:111"


def test_parse_clinvar_vcf_columns_and_types(tmp_path: Path):
    path = write_vcf(tmp_path / "a.vcf", [vcf_row(1)])
    df = parse_clinvar_vcf(path)
    assert list(df.columns) == ["variation_id", "chrom", "pos", "ref", "alt", "CLNREVSTAT", "CLNSIG", "CLNVC", "GENEINFO", "MC", "ORIGIN"]
    assert df["variation_id"].dtype == "int64"
    assert df["pos"].dtype == "int64"


def test_parse_clinvar_vcf_missing_info_fields_are_empty(tmp_path: Path):
    path = write_vcf(tmp_path / "a.vcf", [vcf_row(1, mc=None, origin=None, geneinfo=None)])
    df = parse_clinvar_vcf(path)
    assert df.loc[0, "MC"] == ""
    assert df.loc[0, "ORIGIN"] == ""
    assert df.loc[0, "GENEINFO"] == ""


def test_parse_clinvar_vcf_gzip_equals_plain(tmp_path: Path):
    rows = [vcf_row(1), vcf_row(2, pos=1004)]
    plain = parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows))
    packed = parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf.gz", rows, gzipped=True))
    pd.testing.assert_frame_equal(plain, packed)


def test_parse_clinvar_vcf_max_records(tmp_path: Path):
    path = write_vcf(tmp_path / "a.vcf", [vcf_row(i, pos=1000 + 4 * i) for i in range(10)])
    assert len(parse_clinvar_vcf(path, max_records=3)) == 3


def test_parse_clinvar_vcf_empty_file(tmp_path: Path):
    path = write_vcf(tmp_path / "a.vcf", [])
    assert len(parse_clinvar_vcf(path)) == 0


# --- filtry F1–F7 pojedynczo (check_row) ------------------------------------


def _rec(**kwargs) -> dict:
    """Rekord w postaci, jaką zwraca parser (z domyślnymi wartościami przechodzącymi filtry)."""
    rec = {
        "variation_id": 1,
        "chrom": "1",
        "pos": 1000,
        "ref": base_at_pos(1000),
        "alt": "C",
        "CLNVC": "single_nucleotide_variant",
        "ORIGIN": "1",
        "MC": MISSENSE,
        "GENEINFO": "GENA:111",
        "CLNSIG": "Pathogenic",
        "CLNREVSTAT": "criteria_provided,_single_submitter",
    }
    rec.update(kwargs)
    return rec


def _check(cfg, **kwargs):
    return check_row(_rec(**kwargs), set(cfg["data"]["chroms"]), int(cfg["data"]["min_stars"]))


def test_check_row_passes_clean_variant(cfg):
    failed, derived = _check(cfg)
    assert failed is None
    assert derived == {"gene": "GENA", "var_class": "P", "label": 1, "stars": 1}


@pytest.mark.parametrize("chrom", ["Y", "MT", "KI270728.1", "23"])
def test_f1_rejects_other_chromosomes(cfg, chrom: str):
    assert _check(cfg, chrom=chrom)[0] == "F1_chrom"


@pytest.mark.parametrize("chrom", ["1", "22", "X"])
def test_f1_accepts_configured_chromosomes(cfg, chrom: str):
    assert _check(cfg, chrom=chrom)[0] is None


@pytest.mark.parametrize(
    "kwargs",
    [
        {"CLNVC": "Deletion"},
        {"CLNVC": "Duplication"},
        {"ref": "G", "alt": "GCCT"},
        {"ref": "GG", "alt": "C"},
        {"alt": "N"},
        {"ref": "N"},
        {"alt": "-"},
    ],
)
def test_f2_rejects_non_snv(cfg, kwargs: dict):
    assert _check(cfg, **kwargs)[0] == "F2_snv"


def test_f3_accepts_germline_bit(cfg):
    for origin in ("1", "17", "33", "5"):  # wszystkie mają ustawiony bit 1
        assert _check(cfg, ORIGIN=origin)[0] is None


@pytest.mark.parametrize("origin", ["0", "2", "4", "16", "32"])
def test_f3_rejects_non_germline(cfg, origin: str):
    assert _check(cfg, ORIGIN=origin)[0] == "F3_germline"


def test_f3_missing_origin_is_counted_separately(cfg):
    failed, derived = _check(cfg, ORIGIN="")
    assert failed == "F3_germline"
    assert derived.get("origin_missing") is True


def test_f3_unparsable_origin_counted_as_missing(cfg, caplog):
    with caplog.at_level(logging.WARNING):
        failed, derived = _check(cfg, ORIGIN="abc")
    assert failed == "F3_germline"
    assert derived.get("origin_missing") is True
    assert "ORIGIN" in caplog.text


def test_f4_accepts_missense(cfg):
    assert _check(cfg, MC="SO:0001583|missense_variant")[0] is None
    assert _check(cfg, MC="SO:0001819|synonymous_variant,SO:0001583|missense_variant")[0] is None


@pytest.mark.parametrize(
    "mc",
    [
        "SO:0001627|intron_variant",
        "SO:0001819|synonymous_variant",
        "",
        "SO:0001583|missense_variant,SO:0001574|splice_donor_variant",
        "SO:0001583|missense_variant,SO:0001575|splice_acceptor_variant",
    ],
)
def test_f4_rejects_non_missense_and_splice(cfg, mc: str):
    # Warianty na granicy splicingu szkodzą innym mechanizmem — §6.2 każe je wyłączyć.
    assert _check(cfg, MC=mc)[0] == "F4_missense"


def test_f5_accepts_single_gene(cfg):
    failed, derived = _check(cfg, GENEINFO="BRCA1:672")
    assert failed is None
    assert derived["gene"] == "BRCA1"


@pytest.mark.parametrize("geneinfo", ["BRCA1:672|NBR2:10230", ""])
def test_f5_rejects_multi_gene_or_empty(cfg, geneinfo: str):
    assert _check(cfg, GENEINFO=geneinfo)[0] == "F5_single_gene"


@pytest.mark.parametrize(
    "clnsig",
    ["Conflicting_classifications_of_pathogenicity", "risk_factor", "not_provided", "", "Pathogenic,_low_penetrance"],
)
def test_f6_rejects_variants_without_class(cfg, clnsig: str):
    assert _check(cfg, CLNSIG=clnsig)[0] == "F6_class"


def test_f6_accepts_vus(cfg):
    failed, derived = _check(cfg, CLNSIG="Uncertain_significance")
    assert failed is None
    assert derived["var_class"] == "VUS"
    assert derived["label"] is None


def test_f7_rejects_zero_stars(cfg):
    failed, derived = _check(cfg, CLNREVSTAT="no_assertion_criteria_provided")
    assert failed == "F7_stars"
    assert derived["stars"] == 0
    # Klasa została ustalona wcześniej — F6 przeszedł, dopiero F7 odrzucił.
    assert derived["var_class"] == "P"


def test_filter_order_is_respected(cfg):
    # Wiersz łamie F1 i F6 naraz; musi zostać policzony na pierwszym filtrze.
    assert _check(cfg, chrom="Y", CLNSIG="risk_factor")[0] == "F1_chrom"
    # Wiersz łamie F4 i F7; liczy się F4.
    assert _check(cfg, MC="", CLNREVSTAT="no_assertion_provided")[0] == "F4_missense"


# --- filtry F8–F10 (genom i duplikaty) --------------------------------------


def test_f8_rejects_ref_mismatch(tmp_path: Path, genome, cfg):
    rows = [vcf_row(1, pos=1000), vcf_row(2, pos=1004, ref=wrong_base_at_pos(1004))]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert list(df["variation_id"]) == [1]
    assert funnel.counts()["F8_ref_match"][1] == 1


def test_f9_rejects_window_before_chromosome_start(tmp_path: Path, genome, cfg):
    # pos = 100 → start = 100 - 1 - 256 < 0
    rows = [vcf_row(1, pos=100)]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert df.empty
    assert funnel.counts()["F9_window"][1] == 1


def test_f9_rejects_window_past_chromosome_end(tmp_path: Path, genome, cfg):
    # pos = 1900 → start + 512 > 2000
    rows = [vcf_row(1, pos=1900)]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert df.empty
    assert funnel.counts()["F9_window"][1] == 1


def test_f9_rejects_window_containing_n(tmp_path: Path, genome, cfg):
    # pos = 1600 → okno [1343, 1855) obejmuje blok N na 1500–1510
    rows = [vcf_row(1, pos=1600)]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert df.empty
    assert funnel.counts()["F9_window"][1] == 1


def test_f10_keeps_first_of_consistent_duplicates(tmp_path: Path, genome, cfg):
    rows = [
        vcf_row(10, pos=1008, clnsig="Benign"),
        vcf_row(11, pos=1008, clnsig="Likely_benign"),  # ta sama klasa B, inne ID
    ]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert list(df["variation_id"]) == [10]
    assert funnel.counts()["F10_duplicates"][1] == 1
    assert "powtorzone: 1" in dict((s.name, s.note) for s in funnel.steps)["F10_duplicates"]


def test_f10_drops_all_conflicting_duplicates(tmp_path: Path, genome, cfg):
    rows = [
        vcf_row(20, pos=1012, clnsig="Benign"),
        vcf_row(21, pos=1012, clnsig="Pathogenic"),
    ]
    df, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert df.empty
    assert funnel.counts()["F10_duplicates"][1] == 2
    assert "sprzeczne: 2" in dict((s.name, s.note) for s in funnel.steps)["F10_duplicates"]


def test_f10_keeps_different_alt_at_same_position(tmp_path: Path, genome, cfg):
    # Ta sama pozycja, ale inna litera ALT = inna zmiana, nie duplikat.
    ref = base_at_pos(1016)
    alts = [b for b in "ACGT" if b != ref][:2]
    rows = [vcf_row(30, pos=1016, alt=alts[0]), vcf_row(31, pos=1016, alt=alts[1])]
    df, _ = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert sorted(df["variation_id"]) == [30, 31]


# --- lejek ------------------------------------------------------------------


def test_funnel_has_all_filters_in_order():
    funnel = Funnel.from_drops("test", 100, {"F1_chrom": 10, "F8_ref_match": 5})
    names = [s.name for s in funnel.steps]
    assert names == ["wejscie", *FILTER_ORDER]
    counts = funnel.counts()
    assert counts["wejscie"] == (100, 0)
    assert counts["F1_chrom"] == (90, 10)
    assert counts["F7_stars"] == (90, 0)  # nic nie odpadło, liczba się nie zmienia
    assert counts["F8_ref_match"] == (85, 5)
    assert funnel.kept == 85


def test_funnel_to_csv_roundtrip(tmp_path: Path):
    funnel = Funnel.from_drops("2023", 10, {"F2_snv": 3}, notes={"F2_snv": "uwaga"})
    path = tmp_path / "funnel.csv"
    funnel.to_csv(path)
    out = pd.read_csv(path)
    assert list(out.columns) == ["krok", "pozostalo", "odrzucono", "uwagi"]
    assert out.loc[out["krok"] == "F2_snv", "odrzucono"].item() == 3


def test_funnel_records_missing_origin_count(tmp_path: Path, genome, cfg):
    rows = [vcf_row(1, origin=None), vcf_row(2, pos=1004, origin=None), vcf_row(3, pos=1008, origin="2")]
    _, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    note = dict((s.name, s.note) for s in funnel.steps)["F3_germline"]
    assert "brak pola ORIGIN: 2" in note
    assert funnel.counts()["F3_germline"][1] == 3  # 2 bez pola + 1 somatyczny


# --- pełny przebieg i równoważność obu ścieżek ------------------------------


def all_filter_rows() -> list[str]:
    """VCF, w którym każdy filtr ma swój wiersz łamiący dokładnie jedną regułę."""
    return [
        vcf_row(1, pos=1000),  # przechodzi, P
        vcf_row(2, pos=1004, clnsig="Benign"),  # przechodzi, B
        vcf_row(3, pos=1020, clnsig="Uncertain_significance"),  # przechodzi, VUS
        vcf_row(101, chrom="Y"),  # F1
        vcf_row(102, clnvc="Deletion"),  # F2
        vcf_row(103, ref="G", alt="GCCT"),  # F2
        vcf_row(104, origin=None),  # F3 (brak pola)
        vcf_row(105, origin="2"),  # F3 (somatyczny)
        vcf_row(106, mc="SO:0001627|intron_variant"),  # F4
        vcf_row(107, mc="SO:0001583|missense_variant,SO:0001574|splice_donor_variant"),  # F4
        vcf_row(108, geneinfo="BRCA1:672|NBR2:10230"),  # F5
        vcf_row(109, geneinfo=None),  # F5
        vcf_row(110, clnsig="Conflicting_classifications_of_pathogenicity"),  # F6
        vcf_row(111, clnrevstat="no_assertion_criteria_provided"),  # F7
        vcf_row(112, pos=1024, ref=wrong_base_at_pos(1024)),  # F8
        vcf_row(113, pos=100),  # F9 (początek chromosomu)
        vcf_row(114, pos=1900),  # F9 (koniec chromosomu)
        vcf_row(115, pos=1600),  # F9 (N w oknie)
        vcf_row(116, pos=1028, clnsig="Benign"),  # F10 — zgodny duplikat (zostaje)
        vcf_row(117, pos=1028, clnsig="Likely_benign"),  # F10 — zgodny duplikat (odpada)
        vcf_row(118, pos=1032, clnsig="Benign"),  # F10 — sprzeczny (odpada)
        vcf_row(119, pos=1032, clnsig="Pathogenic"),  # F10 — sprzeczny (odpada)
    ]


def test_full_funnel_on_handwritten_vcf(tmp_path: Path, genome, cfg):
    path = write_vcf(tmp_path / "all.vcf", all_filter_rows())
    df, funnel = apply_filters(parse_clinvar_vcf(path), genome, cfg, label="test")
    counts = funnel.counts()

    assert counts["wejscie"][0] == 22
    assert counts["F1_chrom"][1] == 1
    assert counts["F2_snv"][1] == 2
    assert counts["F3_germline"][1] == 2
    assert counts["F4_missense"][1] == 2
    assert counts["F5_single_gene"][1] == 2
    assert counts["F6_class"][1] == 1
    assert counts["F7_stars"][1] == 1
    assert counts["F8_ref_match"][1] == 1
    assert counts["F9_window"][1] == 3
    assert counts["F10_duplicates"][1] == 3  # 1 powtórzony + 2 sprzeczne

    assert sorted(df["variation_id"]) == [1, 2, 3, 116]
    assert set(df["gene"]) == {"GENA"}
    assert dict(zip(df["variation_id"], df["var_class"])) == {1: "P", 2: "B", 3: "VUS", 116: "B"}


def test_filtered_columns_and_types(tmp_path: Path, genome, cfg):
    path = write_vcf(tmp_path / "a.vcf", [vcf_row(1), vcf_row(3, pos=1020, clnsig="Uncertain_significance")])
    df, _ = apply_filters(parse_clinvar_vcf(path), genome, cfg)
    assert list(df.columns) == ["variation_id", "chrom", "pos", "ref", "alt", "gene", "var_class", "label", "stars"]
    assert df["variation_id"].dtype == "int64"
    assert df["stars"].dtype == "int64"
    assert str(df["label"].dtype) == "Int64"  # VUS musi mieć brak etykiety, nie 0
    assert df.loc[df["variation_id"] == 3, "label"].isna().all()


def test_both_paths_agree(tmp_path: Path, genome, cfg):
    """Ścieżka strumieniowa i tabelaryczna muszą dać identyczny wynik (patrz docstring modułu)."""
    path = write_vcf(tmp_path / "all.vcf.gz", all_filter_rows(), gzipped=True)

    df_table, funnel_table = apply_filters(parse_clinvar_vcf(path), genome, cfg, label="x")
    df_stream, funnel_stream = parse_and_filter(path, genome, cfg, label="x")

    pd.testing.assert_frame_equal(df_table, df_stream)
    assert funnel_table.counts() == funnel_stream.counts()
    assert [s.note for s in funnel_table.steps] == [s.note for s in funnel_stream.steps]


def test_both_paths_agree_on_empty_input(tmp_path: Path, genome, cfg):
    path = write_vcf(tmp_path / "empty.vcf", [])
    df_table, funnel_table = apply_filters(parse_clinvar_vcf(path), genome, cfg)
    df_stream, funnel_stream = parse_and_filter(path, genome, cfg)
    assert df_table.empty and df_stream.empty
    assert funnel_table.counts() == funnel_stream.counts()


def test_ref_match_fraction_from_funnel():
    # Do F8 wchodzi 100 wariantów (tyle zostało po F7), 4 odpadają na niezgodności REF.
    funnel = Funnel.from_drops("x", 500, {"F1_chrom": 400, "F8_ref_match": 4})
    assert funnel.counts()["F7_stars"][0] == 100
    assert ref_match_fraction(funnel) == pytest.approx(0.96)


def test_ref_match_fraction_is_nan_without_variants():
    import math

    funnel = Funnel.from_drops("x", 0, {})
    assert math.isnan(ref_match_fraction(funnel))


def test_ref_match_fraction_matches_real_funnel(tmp_path: Path, genome, cfg):
    # Trzy warianty zgodne z genomem, jeden z celowo złą literą REF → 75%.
    rows = [
        vcf_row(1, pos=1000),
        vcf_row(2, pos=1004),
        vcf_row(3, pos=1008),
        vcf_row(4, pos=1012, ref=wrong_base_at_pos(1012)),
    ]
    _, funnel = apply_filters(parse_clinvar_vcf(write_vcf(tmp_path / "a.vcf", rows)), genome, cfg)
    assert ref_match_fraction(funnel) == pytest.approx(0.75)


def test_genome_fixture_matches_expectations(genome):
    # Kontrola samego przyrządu testowego: gdyby sztuczny genom był zły,
    # testy F8/F9 sprawdzałyby coś innego, niż myślimy.
    arr = genome["1"]
    assert arr.shape[0] == CHROM_LEN
    assert decode(arr[:4]) == "ACGT"
    assert arr[1000 - 1] == code_of(base_at_pos(1000))
    assert decode(arr[N_START - 1 : N_END - 1]) == "N" * (N_END - N_START)
