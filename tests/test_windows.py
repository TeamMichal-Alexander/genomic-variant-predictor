"""Testy okien DNA: granice, para REF/ALT, krawędzie chromosomu, N (TECHNICAL §7, §17)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from synthetic import CHROM_LEN, CLEAN_CHROM, N_END, N_START, base_at_pos, other_base
from wyrocznia.genome import code_of, decode
from wyrocznia.windows import (
    check_windows_against_table,
    extract_ref_window,
    extract_windows,
    make_alt_window,
    valid_window_mask,
    window_bounds,
    window_is_valid,
    window_size,
    window_starts,
)


def variants_frame(positions: list[int], chrom: str = "1") -> pd.DataFrame:
    """Tabela wariantów w kształcie, jaki daje `clinvar.apply_filters`."""
    return pd.DataFrame(
        {
            "variation_id": list(range(1, len(positions) + 1)),
            "chrom": [chrom] * len(positions),
            "pos": positions,
            "ref": [base_at_pos(p) for p in positions],
            "alt": [other_base(base_at_pos(p)) for p in positions],
            "gene": ["GENA"] * len(positions),
            "label": [1] * len(positions),
        }
    )


# --- granice okna -----------------------------------------------------------


def test_window_size_comes_from_config(cfg):
    assert window_size(cfg) == (512, 256)


def test_window_bounds_places_variant_at_var_index(cfg):
    # §7: start = (pos - 1) - 256, end = start + 512.
    start, end = window_bounds(1000, cfg)
    assert (start, end) == (743, 1255)
    assert end - start == 512
    # Wariant (pozycja 1000, czyli indeks 999) ma w oknie indeks 256.
    assert 999 - start == 256


def test_window_bounds_matches_vectorized_version(cfg):
    positions = np.array([300, 1000, 1700])
    starts = window_starts(positions, cfg)
    assert list(starts) == [window_bounds(int(p), cfg)[0] for p in positions]


def test_window_bounds_can_be_negative(cfg):
    # Sama funkcja nie ocenia poprawności — to zadanie `valid_window_mask`.
    start, _ = window_bounds(10, cfg)
    assert start < 0


# --- poprawność okna (treść filtru F9) --------------------------------------


def test_window_is_valid_for_safe_position(genome, cfg):
    assert window_is_valid(genome["1"], 1000, cfg) is True


def test_window_is_invalid_near_chromosome_start(genome, cfg):
    # pos = 256 → start = -1
    assert window_is_valid(genome["1"], 256, cfg) is False
    assert window_is_valid(genome["1"], 257, cfg) is True  # pierwsza dobra pozycja


def test_window_is_invalid_near_chromosome_end(genome, cfg):
    # Na chromosomie z blokiem N nie da się sprawdzić *samej* krawędzi — okno sięgające
    # końca chromosomu łapie też blok N. Dlatego krawędź badamy na chromosomie bez N.
    window, var_index = window_size(cfg)
    arr = genome[CLEAN_CHROM]
    last_ok = CHROM_LEN - (window - var_index) + 1  # ostatnia pozycja z pełnym oknem
    assert window_is_valid(arr, last_ok, cfg) is True
    assert window_is_valid(arr, last_ok + 1, cfg) is False


def test_window_is_invalid_when_it_contains_n(genome, cfg):
    # pos = 1600 → okno [1343, 1855) obejmuje blok N na 1500–1510.
    assert window_is_valid(genome["1"], 1600, cfg) is False


def test_window_valid_mask_is_vectorized(genome, cfg):
    positions = np.array([100, 1000, 1600, 1900, 1200])
    mask = valid_window_mask(genome["1"], positions, cfg)
    assert list(mask) == [False, True, False, False, True]


def test_window_valid_mask_respects_candidates(genome, cfg):
    positions = np.array([1000, 1200])
    candidates = np.array([True, False])
    mask = valid_window_mask(genome["1"], positions, cfg, candidates=candidates)
    # Druga pozycja jest poprawna, ale wykluczona wcześniej (np. przez F8).
    assert list(mask) == [True, False]


def test_window_valid_mask_on_empty_input(genome, cfg):
    mask = valid_window_mask(genome["1"], np.array([], dtype=np.int64), cfg)
    assert mask.shape == (0,)


# --- wycinanie okna REF -----------------------------------------------------


def test_extract_ref_window_content_and_position(genome, cfg):
    _, var_index = window_size(cfg)
    win = extract_ref_window(genome["1"], 1000, cfg)
    assert win.shape == (512,)
    assert win.dtype == np.uint8
    assert win[var_index] == code_of(base_at_pos(1000))
    # Pierwsza litera okna to pozycja 744 (1-based).
    assert win[0] == code_of(base_at_pos(744))
    assert decode(win[:4]) == "".join(base_at_pos(p) for p in range(744, 748))


def test_extract_ref_window_rejects_out_of_range(genome, cfg):
    with pytest.raises(IndexError):
        extract_ref_window(genome["1"], 10, cfg)
    with pytest.raises(IndexError):
        extract_ref_window(genome["1"], CHROM_LEN, cfg)


# --- okno ALT ---------------------------------------------------------------


def test_make_alt_window_differs_only_at_var_index(genome, cfg):
    _, var_index = window_size(cfg)
    ref_win = extract_ref_window(genome["1"], 1000, cfg)
    alt_code = code_of(other_base(base_at_pos(1000)))
    alt_win = make_alt_window(ref_win, alt_code, cfg)

    assert alt_win[var_index] == alt_code
    differing = np.flatnonzero(ref_win != alt_win)
    assert list(differing) == [var_index]


def test_make_alt_window_does_not_modify_ref(genome, cfg):
    ref_win = extract_ref_window(genome["1"], 1000, cfg)
    before = ref_win.copy()
    make_alt_window(ref_win, code_of("A"), cfg)
    assert np.array_equal(ref_win, before)


def test_make_alt_window_keeps_dtype(genome, cfg):
    ref_win = extract_ref_window(genome["1"], 1000, cfg)
    assert make_alt_window(ref_win, code_of("A"), cfg).dtype == np.uint8


# --- okna dla całej tabeli --------------------------------------------------


def test_extract_windows_shapes_and_dtypes(genome, cfg):
    df = variants_frame([1000, 1004, 1008])
    windows, alt = extract_windows(df, genome, cfg)
    assert windows.shape == (3, 512)
    assert alt.shape == (3,)
    assert windows.dtype == np.uint8 and alt.dtype == np.uint8


def test_extract_windows_row_order_matches_table(genome, cfg):
    _, var_index = window_size(cfg)
    # Kolejność celowo nieposortowana — funkcja nie ma prawa nic przestawiać.
    positions = [1200, 1000, 1100, 300]
    df = variants_frame(positions)
    windows, alt = extract_windows(df, genome, cfg)
    for i, pos in enumerate(positions):
        assert windows[i, var_index] == code_of(base_at_pos(pos))
        assert alt[i] == code_of(other_base(base_at_pos(pos)))


def test_extract_windows_spans_multiple_chromosomes(genome, cfg):
    _, var_index = window_size(cfg)
    df = pd.concat(
        [variants_frame([1000, 1004], chrom="1"), variants_frame([1008], chrom="X")],
        ignore_index=True,
    )
    windows, _ = extract_windows(df, genome, cfg)
    assert windows.shape == (3, 512)
    assert windows[2, var_index] == code_of(base_at_pos(1008))


def test_extract_windows_detects_ref_mismatch(genome, cfg):
    df = variants_frame([1000])
    df.loc[0, "ref"] = other_base(base_at_pos(1000))  # celowo zła litera
    with pytest.raises(AssertionError, match="REF"):
        extract_windows(df, genome, cfg)


def test_extract_windows_rejects_variant_that_should_have_failed_f9(genome, cfg):
    df = variants_frame([100])  # okno wychodzi przed początek chromosomu
    with pytest.raises(IndexError, match="F9"):
        extract_windows(df, genome, cfg)


def test_extract_windows_on_empty_table(genome, cfg):
    df = variants_frame([])
    windows, alt = extract_windows(df, genome, cfg)
    assert windows.shape == (0, 512)
    assert alt.shape == (0,)


def test_window_contains_actual_genome_slice(genome, cfg):
    # Pełna kontrola treści: okno musi być dosłownym wycinkiem genomu.
    df = variants_frame([1000])
    windows, _ = extract_windows(df, genome, cfg)
    start, end = window_bounds(1000, cfg)
    assert np.array_equal(windows[0], genome["1"][start:end])


# --- kontrola po zapisie ----------------------------------------------------


def test_check_windows_against_table_accepts_correct(genome, cfg):
    df = variants_frame([1000, 1004])
    windows, _ = extract_windows(df, genome, cfg)
    check_windows_against_table(windows, df, cfg)  # nie rzuca


def test_check_windows_against_table_detects_wrong_shape(genome, cfg):
    df = variants_frame([1000, 1004])
    windows, _ = extract_windows(df, genome, cfg)
    with pytest.raises(AssertionError, match="kształt"):
        check_windows_against_table(windows[:1], df, cfg)


def test_check_windows_against_table_detects_shifted_window(genome, cfg):
    # Klasyczny cichy błąd: przesunięcie o jeden. Musi zostać wyłapany.
    _, var_index = window_size(cfg)
    df = variants_frame([1000, 1004])
    windows, _ = extract_windows(df, genome, cfg)
    shifted = np.roll(windows, 1, axis=1)
    if np.array_equal(shifted[:, var_index], windows[:, var_index]):
        pytest.skip("przesunięcie nie zmieniło litery na pozycji wariantu")
    with pytest.raises(AssertionError):
        check_windows_against_table(shifted, df, cfg)


def test_n_block_position_in_fixture(genome, cfg):
    # Kontrola przyrządu: blok N musi leżeć tam, gdzie zakładają testy F9...
    assert decode(genome["1"][N_START - 1 : N_END - 1]) == "N" * (N_END - N_START)
    # ...a chromosom "czysty" nie może mieć ani jednej litery N.
    assert "N" not in decode(genome[CLEAN_CHROM])
