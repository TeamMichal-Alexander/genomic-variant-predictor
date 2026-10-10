"""ClinVar: parsowanie VCF, normalizacja etykiet, filtry F1–F10 (TECHNICAL §6).

Parser piszemy sami, bez `pysam`/`cyvcf2` — projekt ma działać identycznie na macOS,
Windows i w Colab (§2).

Moduł daje dwie równoważne drogi przetwarzania:

* **tabelaryczną** — `parse_clinvar_vcf()` + `apply_filters()`, dokładnie jak w §6.1–§6.2;
  czytelna i wygodna w testach;
* **strumieniową** — `parse_and_filter()`, która stosuje filtry F1–F7 już w trakcie czytania
  pliku. Dla wydania z 4,6 mln rekordów to jedyna droga wykonalna pamięciowo: naiwna tabela
  z sześcioma polami INFO jako napisami Pythona zajęłaby kilkadziesiąt GB.

Oba przebiegi muszą dawać **identyczne** tabele i identyczne lejki — pilnuje tego
`tests/test_clinvar.py::test_both_paths_agree`. Jest to możliwe, bo filtry F1–F7 są
predykatami jednego wiersza, więc kolejność ich stosowania nie zależy od tego, czy
pracujemy na strumieniu, czy na gotowej tabeli.
"""

from __future__ import annotations

import gzip
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO, Any, Iterator

import numpy as np
import pandas as pd

from .genome import bases_at, code_of
from .windows import valid_window_mask, window_bounds

log = logging.getLogger(__name__)

#: Pola INFO, które są nam potrzebne (§6.1). Resztę pomijamy już na etapie parsowania.
KEYS = frozenset({"CLNSIG", "CLNREVSTAT", "CLNVC", "MC", "ORIGIN", "GENEINFO"})

#: Kolumny tabeli wariantów zwracanej przez parser.
RAW_COLUMNS = ["variation_id", "chrom", "pos", "ref", "alt", *sorted(KEYS)]

#: Normalizacja CLNSIG → klasa (§6.3). Dopasowanie jest dokładne, po obcięciu części po `|`.
CLNSIG_TO_CLASS: dict[str, str] = {
    "Pathogenic": "P",
    "Likely_pathogenic": "P",
    "Pathogenic/Likely_pathogenic": "P",
    "Benign": "B",
    "Likely_benign": "B",
    "Benign/Likely_benign": "B",
    "Uncertain_significance": "VUS",
}

#: Etykieta liczbowa dla klas jednoznacznych (VUS nie ma etykiety).
CLASS_TO_LABEL: dict[str, int] = {"B": 0, "P": 1}

#: Gwiazdki z CLNREVSTAT — dopasowanie dokładne (§6.3).
REVSTAT_STARS_EXACT: dict[str, int] = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
}

#: Gwiazdki z CLNREVSTAT — dopasowanie po przedrostku. ClinVar zmienia słownictwo między
#: wydaniami (2023: `conflicting_interpretations`, 2026: `conflicting_classifications`),
#: więc rodziny wartości łapiemy przedrostkiem, a nie listą.
REVSTAT_STARS_PREFIX: tuple[tuple[str, int], ...] = (
    ("criteria_provided,_conflicting_", 1),
    ("no_assertion", 0),
    ("no_classification", 0),
    ("no_interpretation", 0),
)

#: Kolejność filtrów (§6.2). Lejek zawsze ma kroki w tej kolejności.
FILTER_ORDER: tuple[str, ...] = (
    "F1_chrom",
    "F2_snv",
    "F3_germline",
    "F4_missense",
    "F5_single_gene",
    "F6_class",
    "F7_stars",
    "F8_ref_match",
    "F9_window",
    "F10_duplicates",
)

#: Filtry stosowane na pojedynczym wierszu (bez genomu i bez kontekstu innych wierszy).
ROW_FILTERS: tuple[str, ...] = FILTER_ORDER[:7]

_ACGT = frozenset("ACGT")


# --- parsowanie --------------------------------------------------------------


def parse_info(s: str) -> dict[str, str]:
    """Wyciąga z kolumny INFO tylko klucze z `KEYS` (§6.1)."""
    out: dict[str, str] = {}
    for kv in s.split(";"):
        k, _, v = kv.partition("=")
        if k in KEYS:
            out[k] = v
    return out


def normalize_clnsig(value: str | None) -> str | None:
    """CLNSIG → `"B"` / `"P"` / `"VUS"`, albo `None` gdy klasa nie jest jednoznaczna (§6.3).

    Bierzemy część przed pierwszym `|` (np. `Uncertain_significance|_drug_response`
    to nadal VUS), a potem dopasowujemy dokładnie. Konflikty, `risk_factor`,
    `drug_response` i warianty `*low_penetrance*` nie dają klasy — odpadną w F6.
    """
    if not value:
        return None
    return CLNSIG_TO_CLASS.get(value.split("|", 1)[0])


def label_from_class(var_class: str | None) -> int | None:
    """Klasa → etykieta: P = 1, B = 0, VUS i brak klasy = `None`."""
    return CLASS_TO_LABEL.get(var_class) if var_class else None


def stars_from_revstat(value: str | None, unknown: set[str] | None = None) -> int:
    """CLNREVSTAT → liczba gwiazdek 0–4 (§6.3).

    Nieznana wartość daje 0 gwiazdek **i ostrzeżenie w logu** — ClinVar dodaje nowe
    określenia review status między wydaniami i nie chcemy, by takie warianty po cichu
    wypadły przez F7 jako „zerowe”. Zbiór `unknown` (jeśli podany) zbiera napotkane
    nieznane wartości, żeby skrypt mógł je zaraportować.
    """
    if not value:
        return 0
    if value in REVSTAT_STARS_EXACT:
        return REVSTAT_STARS_EXACT[value]
    for prefix, stars in REVSTAT_STARS_PREFIX:
        if value.startswith(prefix):
            return stars
    if unknown is not None:
        unknown.add(value)
    log.warning("Nieznana wartość CLNREVSTAT: %r — przyjmuję 0 gwiazdek", value)
    return 0


def _open_vcf(path: Path) -> IO[str]:
    """Otwiera VCF spakowany gzipem albo zwykły."""
    if path.suffix == ".gz":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def iter_vcf_records(path: str | Path) -> Iterator[dict[str, Any]]:
    """Strumieniowo oddaje wiersze danych VCF jako słowniki (bez linii `##` i `#CHROM`).

    Klucz `variation_id` to kolumna ID z VCF, czyli ClinVar VariationID — stabilny
    identyfikator łączący wydania 2023 i 2026 (§6.1).
    """
    path = Path(path)
    with _open_vcf(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            rec: dict[str, Any] = {
                "variation_id": int(parts[2]),
                "chrom": parts[0],
                "pos": int(parts[1]),
                "ref": parts[3],
                "alt": parts[4],
            }
            info = parse_info(parts[7])
            for key in KEYS:
                rec[key] = info.get(key, "")
            yield rec


def parse_clinvar_vcf(path: str | Path, max_records: int | None = None) -> pd.DataFrame:
    """Czyta cały VCF do `DataFrame` (§6.1).

    Dla pełnych wydań ClinVar (miliony rekordów) używaj `parse_and_filter()` — ta funkcja
    trzyma wszystko w pamięci i służy do testów oraz eksploracji małych plików.
    """
    records = []
    for i, rec in enumerate(iter_vcf_records(path)):
        if max_records is not None and i >= max_records:
            break
        records.append(rec)
    df = pd.DataFrame(records, columns=RAW_COLUMNS)
    return df.astype({"variation_id": "int64", "pos": "int64"}) if len(df) else df


# --- lejek -------------------------------------------------------------------


@dataclass
class FunnelStep:
    """Jeden krok lejka: ile zostało i ile odpadło."""

    name: str
    kept: int
    dropped: int
    note: str = ""


@dataclass
class Funnel:
    """Lejek filtrów — ile rekordów zostaje po każdym kroku F1–F10 (§6.2, tabela T1)."""

    label: str
    steps: list[FunnelStep] = field(default_factory=list)

    def add(self, name: str, kept: int, dropped: int, note: str = "") -> None:
        self.steps.append(FunnelStep(name, kept, dropped, note))

    @classmethod
    def from_drops(
        cls,
        label: str,
        total: int,
        drops: dict[str, int],
        notes: dict[str, str] | None = None,
    ) -> "Funnel":
        """Składa lejek z liczby wejściowej i liczby odrzuceń na każdym filtrze.

        Ta droga jest używana przez ścieżkę strumieniową; ścieżka tabelaryczna dolicza
        kroki po kolei. Wynik musi być identyczny, dlatego jedna i druga liczą
        „pozostało” jako wejście minus odrzucenia narastająco.
        """
        notes = notes or {}
        funnel = cls(label)
        funnel.add("wejscie", total, 0)
        kept = total
        for name in FILTER_ORDER:
            dropped = drops.get(name, 0)
            kept -= dropped
            funnel.add(name, kept, dropped, notes.get(name, ""))
        return funnel

    @property
    def kept(self) -> int:
        """Ile rekordów zostało po ostatnim kroku."""
        return self.steps[-1].kept if self.steps else 0

    def to_frame(self) -> pd.DataFrame:
        return pd.DataFrame(
            [{"krok": s.name, "pozostalo": s.kept, "odrzucono": s.dropped, "uwagi": s.note} for s in self.steps]
        )

    def to_csv(self, path: str | Path) -> None:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        self.to_frame().to_csv(path, index=False)

    def counts(self) -> dict[str, tuple[int, int]]:
        """Słownik `krok -> (pozostało, odrzucono)` — wygodny do porównań w testach."""
        return {s.name: (s.kept, s.dropped) for s in self.steps}


# --- filtry F1–F7 (jeden wiersz) ---------------------------------------------


def check_row(
    rec: dict[str, Any],
    chroms: set[str],
    min_stars: int,
    unknown_revstat: set[str] | None = None,
) -> tuple[str | None, dict[str, Any]]:
    """Sprawdza filtry F1–F7 dla jednego rekordu (§6.2).

    Zwraca `(nazwa pierwszego niespełnionego filtru albo None, pola pochodne)`.
    Pola pochodne (`gene`, `var_class`, `label`, `stars`) liczymy po drodze, bo i tak
    są potrzebne do F5–F7 — a potem trafiają do tabeli wynikowej.

    To jedyne miejsce, w którym zapisana jest kolejność i treść filtrów wierszowych;
    obie ścieżki przetwarzania wołają tę samą funkcję, więc nie mogą się rozjechać.
    """
    derived: dict[str, Any] = {"gene": "", "var_class": None, "label": None, "stars": 0}

    # F1 — chromosomy 1–22 i X (lista z configu).
    if rec["chrom"] not in chroms:
        return "F1_chrom", derived

    # F2 — pojedyncza podmiana litery.
    ref, alt = rec["ref"], rec["alt"]
    if rec["CLNVC"] != "single_nucleotide_variant" or len(ref) != 1 or len(alt) != 1:
        return "F2_snv", derived
    if ref not in _ACGT or alt not in _ACGT:
        return "F2_snv", derived

    # F3 — wariant dziedziczny: bit 1 pola ORIGIN. Brak pola liczymy osobno.
    origin = rec["ORIGIN"]
    if not origin:
        return "F3_germline", {**derived, "origin_missing": True}
    try:
        origin_value = int(origin)
    except ValueError:
        log.warning("Nieparsowalne ORIGIN=%r (variation_id=%s)", origin, rec["variation_id"])
        return "F3_germline", {**derived, "origin_missing": True}
    if origin_value & 1 != 1:
        return "F3_germline", derived

    # F4 — missense, ale nie na granicy splicingu (inny mechanizm szkodliwości).
    mc = rec["MC"]
    if "missense_variant" not in mc or "splice" in mc:
        return "F4_missense", derived

    # F5 — dokładnie jeden gen.
    geneinfo = rec["GENEINFO"]
    if not geneinfo or "|" in geneinfo:
        return "F5_single_gene", derived
    derived["gene"] = geneinfo.split(":")[0]

    # F6 — klasyfikacja sprowadzalna do B / P / VUS.
    var_class = normalize_clnsig(rec["CLNSIG"])
    if var_class is None:
        return "F6_class", derived
    derived["var_class"] = var_class
    derived["label"] = label_from_class(var_class)

    # F7 — minimalna wiarygodność klasyfikacji.
    stars = stars_from_revstat(rec["CLNREVSTAT"], unknown_revstat)
    derived["stars"] = stars
    if stars < min_stars:
        return "F7_stars", derived

    return None, derived


# --- filtry F8–F10 (wymagają genomu / kontekstu) -----------------------------

#: Kolumny tabeli po przejściu filtrów.
FILTERED_COLUMNS = ["variation_id", "chrom", "pos", "ref", "alt", "gene", "var_class", "label", "stars"]


def _apply_genome_filters(
    df: pd.DataFrame,
    genome: dict[str, np.ndarray],
    cfg: dict[str, Any],
) -> tuple[pd.DataFrame, int, int]:
    """F8 (zgodność REF z genomem) i F9 (okno w chromosomie i bez N).

    Pracujemy chromosom po chromosomie i wektorowo: dla jednego chromosomu otwieramy
    tablicę raz, a potem sprawdzamy wszystkie jego warianty naraz. Otwieranie `mmap`
    osobno dla każdego wariantu byłoby o rzędy wielkości wolniejsze.

    Konwencję pozycji (VCF 1-based) zna `genome.bases_at`, a regułę okna
    `windows.valid_window_mask` — tutaj tylko je składamy w kolejności F8 → F9,
    żeby liczniki lejka odpowiadały kolejności z §6.2.
    """
    if df.empty:
        return df, 0, 0

    keep_ref = np.zeros(len(df), dtype=bool)
    keep_win = np.zeros(len(df), dtype=bool)
    pos_all = df["pos"].to_numpy(dtype=np.int64)
    ref_all = df["ref"].to_numpy()

    for chrom, idx in df.groupby("chrom", sort=False).indices.items():
        arr = genome[str(chrom)]
        pos = pos_all[idx]
        ref_codes = np.array([code_of(b) for b in ref_all[idx]], dtype=np.uint8)

        ref_ok = bases_at(arr, pos) == ref_codes
        keep_ref[idx] = ref_ok
        # Okna liczymy tylko dla wariantów, które przeszły F8 — reszta i tak odpadła.
        keep_win[idx] = valid_window_mask(arr, pos, cfg, candidates=ref_ok)

    dropped_ref = int((~keep_ref).sum())
    df = df[keep_ref]
    kept_win = keep_win[keep_ref]
    dropped_win = int((~kept_win).sum())
    return df[kept_win], dropped_ref, dropped_win


def _apply_duplicate_filter(df: pd.DataFrame) -> tuple[pd.DataFrame, int, str]:
    """F10 — ta sama zmiana `(chrom, pos, ref, alt)` pod różnymi `variation_id`.

    Zgodne klasy → zostaje pierwszy rekord. Sprzeczne klasy → odrzucamy wszystkie
    takie rekordy, bo nie wiemy, która klasyfikacja jest prawdziwa.
    """
    if df.empty:
        return df, 0, ""

    key = ["chrom", "pos", "ref", "alt"]
    n_classes = df.groupby(key, sort=False)["var_class"].transform("nunique")
    conflicting = n_classes > 1
    n_conflicting = int(conflicting.sum())

    df = df[~conflicting]
    before = len(df)
    df = df.drop_duplicates(subset=key, keep="first")
    n_dupes = before - len(df)

    note = f"sprzeczne: {n_conflicting}, powtorzone: {n_dupes}"
    return df, n_conflicting + n_dupes, note


def _finalize(df: pd.DataFrame) -> pd.DataFrame:
    """Ustala kolumny, typy i kolejność wierszy tabeli wynikowej."""
    if df.empty:
        out = pd.DataFrame(columns=FILTERED_COLUMNS)
        return out.astype({"variation_id": "int64", "pos": "int64", "stars": "int64"})
    out = df[FILTERED_COLUMNS].copy()
    out["label"] = out["label"].astype("Int64")
    return out.astype({"variation_id": "int64", "pos": "int64", "stars": "int64"}).reset_index(drop=True)


# --- ścieżka tabelaryczna ----------------------------------------------------


def apply_filters(
    df: pd.DataFrame,
    genome: dict[str, np.ndarray],
    cfg: dict[str, Any],
    label: str = "",
) -> tuple[pd.DataFrame, Funnel]:
    """Filtry F1–F10 na gotowej tabeli (§6.2) → `(tabela, lejek)`."""
    chroms = set(cfg["data"]["chroms"])
    min_stars = int(cfg["data"]["min_stars"])

    total = len(df)
    drops: dict[str, int] = {}
    notes: dict[str, str] = {}
    unknown_revstat: set[str] = set()
    origin_missing = 0

    rows: list[dict[str, Any]] = []
    for rec in df.to_dict("records"):
        failed, derived = check_row(rec, chroms, min_stars, unknown_revstat)
        if derived.pop("origin_missing", False):
            origin_missing += 1
        if failed is not None:
            drops[failed] = drops.get(failed, 0) + 1
            continue
        rows.append({**{k: rec[k] for k in ("variation_id", "chrom", "pos", "ref", "alt")}, **derived})

    notes["F3_germline"] = f"brak pola ORIGIN: {origin_missing}"
    kept = pd.DataFrame(rows, columns=FILTERED_COLUMNS) if rows else pd.DataFrame(columns=FILTERED_COLUMNS)

    kept, dropped_ref, dropped_win = _apply_genome_filters(kept, genome, cfg)
    drops["F8_ref_match"] = dropped_ref
    drops["F9_window"] = dropped_win

    kept, dropped_dup, dup_note = _apply_duplicate_filter(kept)
    drops["F10_duplicates"] = dropped_dup
    notes["F10_duplicates"] = dup_note

    if unknown_revstat:
        notes["F7_stars"] = f"nieznane CLNREVSTAT: {len(unknown_revstat)}"

    return _finalize(kept), Funnel.from_drops(label, total, drops, notes)


# --- ścieżka strumieniowa ----------------------------------------------------


def parse_and_filter(
    path: str | Path,
    genome: dict[str, np.ndarray],
    cfg: dict[str, Any],
    label: str = "",
    progress_every: int = 1_000_000,
) -> tuple[pd.DataFrame, Funnel]:
    """Czyta VCF i filtruje w jednym przejściu → `(tabela, lejek)`.

    Filtry F1–F7 stosujemy w trakcie czytania, więc w pamięci zostają tylko rekordy,
    które je przeszły (setki tysięcy, nie miliony). F8–F10 wymagają genomu albo
    kontekstu innych wierszy, więc idą na końcu — tak samo jak w `apply_filters()`.
    """
    chroms = set(cfg["data"]["chroms"])
    min_stars = int(cfg["data"]["min_stars"])

    total = 0
    drops: dict[str, int] = {}
    notes: dict[str, str] = {}
    unknown_revstat: set[str] = set()
    origin_missing = 0
    rows: list[dict[str, Any]] = []

    for rec in iter_vcf_records(path):
        total += 1
        if progress_every and total % progress_every == 0:
            log.info("%s: przeczytano %d rekordów, zostało %d", label or path, total, len(rows))
        failed, derived = check_row(rec, chroms, min_stars, unknown_revstat)
        if derived.pop("origin_missing", False):
            origin_missing += 1
        if failed is not None:
            drops[failed] = drops.get(failed, 0) + 1
            continue
        rows.append({**{k: rec[k] for k in ("variation_id", "chrom", "pos", "ref", "alt")}, **derived})

    notes["F3_germline"] = f"brak pola ORIGIN: {origin_missing}"
    kept = pd.DataFrame(rows, columns=FILTERED_COLUMNS) if rows else pd.DataFrame(columns=FILTERED_COLUMNS)

    kept, dropped_ref, dropped_win = _apply_genome_filters(kept, genome, cfg)
    drops["F8_ref_match"] = dropped_ref
    drops["F9_window"] = dropped_win

    kept, dropped_dup, dup_note = _apply_duplicate_filter(kept)
    drops["F10_duplicates"] = dropped_dup
    notes["F10_duplicates"] = dup_note

    if unknown_revstat:
        notes["F7_stars"] = f"nieznane CLNREVSTAT: {len(unknown_revstat)}"
        log.warning("Nieznane wartości CLNREVSTAT (%d): %s", len(unknown_revstat), sorted(unknown_revstat))

    return _finalize(kept), Funnel.from_drops(label, total, drops, notes)


def leakage_report(s_main: pd.DataFrame, t_ids: pd.DataFrame) -> dict[str, list]:
    """Audyt przecieku między zbiorem treningowym a testem czasowym (§13.4, §17).

    Zwraca trzy listy, które **muszą** być puste:

    * `shared_ids` — te same warianty w `S_main` i `T`;
    * `shared_genes` — ten sam gen po obu stronach (wniosek wymaga rozłączności genowej,
      bo warianty jednego genu nie są niezależne);
    * `genes_in_multiple_folds` — gen rozdzielony między foldy, co psułoby walidację krzyżową.

    Funkcja tylko raportuje; decyzję „przerwać czy nie" podejmuje wołający (test albo
    skrypt predykcji), żeby dało się ją użyć również do wypisania diagnostyki.
    """
    report: dict[str, list] = {
        "shared_ids": sorted(set(s_main["variation_id"]) & set(t_ids["variation_id"])),
        "shared_genes": sorted(set(s_main["gene"]) & set(t_ids["gene"])),
        "genes_in_multiple_folds": [],
    }
    if "fold" in s_main.columns and len(s_main):
        per_gene = s_main.groupby("gene")["fold"].nunique()
        report["genes_in_multiple_folds"] = sorted(per_gene[per_gene > 1].index)
    return report


def ref_match_fraction(funnel: Funnel) -> float:
    """Odsetek wariantów zgodnych z genomem — warunek punktu kontrolnego K1 (≥ ~95%).

    Liczymy go z lejka, a nie drugim przejściem po genomie: mianownikiem jest liczba
    wariantów wchodzących do F8 (czyli po F7), a licznikiem ta liczba minus odrzucenia
    w F8. Jedna droga obliczenia = brak ryzyka, że dwie się rozjadą.
    """
    counts = funnel.counts()
    entering_f8 = counts["F7_stars"][0]
    if entering_f8 == 0:
        return float("nan")
    return (entering_f8 - counts["F8_ref_match"][1]) / entering_f8


__all__ = [
    "CLASS_TO_LABEL",
    "CLNSIG_TO_CLASS",
    "FILTERED_COLUMNS",
    "FILTER_ORDER",
    "Funnel",
    "FunnelStep",
    "KEYS",
    "RAW_COLUMNS",
    "ROW_FILTERS",
    "apply_filters",
    "check_row",
    "iter_vcf_records",
    "label_from_class",
    "normalize_clnsig",
    "parse_and_filter",
    "parse_clinvar_vcf",
    "parse_info",
    "ref_match_fraction",
    "stars_from_revstat",
    "window_bounds",
]
