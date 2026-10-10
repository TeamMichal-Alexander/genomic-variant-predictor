#!/usr/bin/env python
"""Kontrola próbki wariantów względem ClinVar przez API NCBI (E-utilities).

**Co to robi.** Dla każdego wariantu z `manual_check_100.csv` pobiera z ClinVar aktualny
rekord i porównuje cztery kryteria z instrukcji K1: gen, typ missense, klasyfikację
oraz współrzędne GRCh38 wraz z allelami. Wyniki wpisuje do kolumn kontrolnych.

**Czym to jest, a czym nie jest.** To jest prawdziwe porównanie z **ClinVar jako źródłem** —
tym samym rekordem, który pokazuje strona wariantu (`esummary` zwraca dane tej samej bazy,
nie bazy pochodnej jak GeneCards). To **nie jest** kontrola ręczna: wykonuje ją narzędzie,
a nie człowiek. Plan przewiduje w K1 kontrolę ręczną, więc zespół musi świadomie zdecydować,
czy ten wynik przyjmuje i ile wariantów sprawdza dodatkowo oczami. Kolumna `sprawdzil`
zapisuje uczciwie, kto sprawdzał.

**Ograniczenie, o którym trzeba wiedzieć.** API zwraca klasyfikację **bieżącą (2026)**,
a nasza kolumna `klasa_2023` pochodzi z wydania archiwalnego. Zgodnie z instrukcją różnica
rodziny klas to reklasyfikacja, nie błąd — więc `klasyfikacja_zgodna` wyłapuje tu tylko
grube pomyłki (np. zupełnie inny gen). Poprawność samej etykiety z 2023 roku sprawdza
`scripts/qc_cross_check_sample.py` na pliku archiwalnym.

Przykład:
    python scripts/qc_verify_sample_clinvar.py --config configs/default.yaml
    python scripts/qc_verify_sample_clinvar.py --only-empty     # tylko nieuzupełnione wiersze
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from wyrocznia.utils import load_config, resolve_path  # noqa: E402

ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
ASSEMBLY = "GRCh38"
CHECKS = ("gen_zgodny", "missense_zgodny", "klasyfikacja_zgodna", "ref_zgodny")

#: Rodziny klasyfikacji — do rozstrzygania, czy doszło do reklasyfikacji (§6.3 + instrukcja K1).
P_FAMILY = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
B_FAMILY = {"Benign", "Likely benign", "Benign/Likely benign"}


def family_of(description: str) -> str:
    """Rodzina klasyfikacji: `P`, `B` albo `?` (konflikt, VUS, brak)."""
    head = description.split(";")[0].strip()
    if head in P_FAMILY or head.startswith(("Pathogenic", "Likely pathogenic")):
        return "P"
    if head in B_FAMILY or head.startswith(("Benign", "Likely benign")):
        return "B"
    return "?"


def fetch_batch(ids: list[int], retries: int = 3) -> dict[str, dict]:
    """Pobiera rekordy ClinVar dla paczki identyfikatorów."""
    params = urllib.parse.urlencode({"db": "clinvar", "id": ",".join(map(str, ids)), "retmode": "json"})
    url = f"{ESUMMARY}?{params}"
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                payload = json.load(resp)
            return {k: v for k, v in payload.get("result", {}).items() if k != "uids"}
        except Exception as exc:  # noqa: BLE001 — sieć bywa kapryśna, ponawiamy
            if attempt == retries - 1:
                raise
            print(f"  (próba {attempt + 1} nieudana: {exc}; ponawiam)")
            time.sleep(2.0 * (attempt + 1))
    return {}


def extract(record: dict) -> dict[str, object]:
    """Wyciąga z rekordu ClinVar tylko to, co sprawdzamy."""
    out: dict[str, object] = {
        "accession": record.get("accession_version", ""),
        "title": record.get("title", ""),
        "genes": [g.get("symbol", "") for g in record.get("genes", [])],
        "geneids": [str(g.get("geneid", "")) for g in record.get("genes", [])],
        "consequences": list(record.get("molecular_consequence_list", [])),
        "classification": (record.get("germline_classification") or {}).get("description", ""),
        "review_status": (record.get("germline_classification") or {}).get("review_status", ""),
        "chrom": "",
        "pos": None,
        "ref": "",
        "alt": "",
        "variant_type": "",
    }
    for vset in record.get("variation_set", []):
        out["variant_type"] = vset.get("variant_type", "")
        for loc in vset.get("variation_loc", []):
            if loc.get("assembly_name") == ASSEMBLY:
                out["chrom"] = loc.get("chr", "")
                out["pos"] = int(loc["start"]) if loc.get("start") else None
        # Allele bierzemy z canonical_spdi — pola ref/alt w variation_loc są puste.
        # Format: NC_000001.11:<pozycja 0-based>:<REF>:<ALT>.
        spdi = vset.get("canonical_spdi", "")
        parts = spdi.split(":")
        if len(parts) == 4:
            out["ref"], out["alt"] = parts[2], parts[3]
            if out["pos"] is None:
                out["pos"] = int(parts[1]) + 1
        if out["chrom"]:
            break
    return out


def verify_row(row, info: dict, our_geneid: str | None = None) -> dict[str, str]:
    """Porównuje jeden wiersz próbki z rekordem ClinVar → cztery werdykty i uwaga.

    Dwa przypadki wymagają osobnego traktowania, bo baza żyje:

    * **zmiana nazwy genu** — HGNC zmienia symbole (np. `SLC9A3R1` → `NHERF1`), ale
      NCBI GeneID zostaje. Jeśli symbol się różni, a GeneID z naszego pola `GENEINFO`
      zgadza się z GeneID w ClinVar, to **ten sam gen**, nie błąd;
    * **brak adnotacji w bieżącym rekordzie** — ClinVar może dziś nie podawać konsekwencji
      molekularnej, choć podawał ją w 2023. Brak danych nie jest sprzecznością, więc nie
      stawiamy „NIE"; oznaczamy, że potwierdzenie pochodzi z pliku archiwalnego, i kierujemy
      wiersz do sprawdzenia okiem.
    """
    genes = [g for g in info["genes"] if g]
    geneids = [g for g in info["geneids"] if g]
    gene_by_symbol = row.gene in genes
    gene_by_id = bool(our_geneid) and our_geneid in geneids
    gene_ok = gene_by_symbol or gene_by_id
    renamed = gene_by_id and not gene_by_symbol

    coords_ok = (
        str(info["chrom"]) == str(row.chrom)
        and info["pos"] == int(row.pos)
        and info["ref"] == row.ref
        and info["alt"] == row.alt
    )

    has_consequences = bool(info["consequences"])
    missense_now = any("missense" in c.lower() for c in info["consequences"])
    # Brak listy konsekwencji = brak danych w bieżącym rekordzie, nie zaprzeczenie.
    missense_ok = missense_now or not has_consequences
    missense_unknown = not has_consequences

    expected = "P" if str(row.klasa_2023).startswith("P") else "B"
    current = info["classification"]
    # Instrukcja K1: zmiana rodziny klas to reklasyfikacja, nie błąd. „NIE" dajemy tylko,
    # gdy rekord w ogóle nie ma klasyfikacji germline (nie da się z czym porównać).
    class_ok = bool(current)
    reclassified = class_ok and family_of(current) != expected

    problems, caveats = [], []
    if not gene_ok:
        problems.append(f"gen w ClinVar: {genes or '—'} {geneids or ''}, u nas {row.gene}:{our_geneid or '?'}")
    if has_consequences and not missense_now:
        problems.append(f"konsekwencja w ClinVar: {info['consequences']}")
    if not coords_ok:
        problems.append(
            f"GRCh38 w ClinVar: chr{info['chrom']}:{info['pos']} {info['ref']}>{info['alt']}, "
            f"u nas chr{row.chrom}:{row.pos} {row.ref}>{row.alt}"
        )
    if not class_ok:
        problems.append("rekord nie ma klasyfikacji germline")

    if renamed:
        caveats.append(f"zmiana nazwy genu: w ClinVar {genes[0]}, u nas {row.gene} (ten sam GeneID {our_geneid})")
    if missense_unknown:
        caveats.append("ClinVar nie podaje dziś konsekwencji molekularnej; missense potwierdzone "
                       "na pliku archiwalnym 2023 (patrz krzyzowa_kontrola_100.csv)")

    notes: list[str] = []
    if problems:
        notes.append(f"NIEZGODNOSC ({info['accession']}): " + "; ".join(problems))
    else:
        notes.append(
            f"Potwierdzono w ClinVar (API esummary, {info['accession']}): {genes[0] if genes else row.gene}; "
            f"GRCh38 chr{info['chrom']}:{info['pos']} {info['ref']}>{info['alt']}; {current}."
        )
    if reclassified:
        notes.append(f"Reklasyfikacja 2023->2026: {expected} -> {current}.")
    if caveats:
        notes.append("DO OKA CZLOWIEKA: " + "; ".join(caveats) + ".")

    return {
        "gen_zgodny": "TAK" if gene_ok else "NIE",
        "missense_zgodny": "TAK" if missense_ok else "NIE",
        "klasyfikacja_zgodna": "TAK" if class_ok else "NIE",
        "ref_zgodny": "TAK" if coords_ok else "NIE",
        "uwagi": " ".join(notes),
        "_reclassified": "TAK" if reclassified else "NIE",
        "_needs_human": "TAK" if (problems or caveats) else "NIE",
        "_clinvar_class": current,
        "_clinvar_genes": "|".join(genes),
        "_clinvar_consequences": "|".join(info["consequences"]),
        "_accession": str(info["accession"]),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--sample", default=None, help="CSV z próbką (domyślnie results/qc/manual_check_100.csv)")
    ap.add_argument("--batch", type=int, default=20, help="ile identyfikatorów na jedno zapytanie")
    ap.add_argument("--pause", type=float, default=0.5, help="przerwa między zapytaniami (limit NCBI: 3/s)")
    ap.add_argument("--only-empty", action="store_true", help="sprawdzaj tylko wiersze bez wypełnionych pól")
    ap.add_argument("--by", default="Claude Code (ClinVar API)", help="wpis do kolumny `sprawdzil`")
    args = ap.parse_args()

    cfg = load_config(args.config)
    qc_dir = resolve_path(cfg, "results") / "qc"
    sample_path = Path(args.sample) if args.sample else qc_dir / "manual_check_100.csv"
    sample = pd.read_csv(sample_path)

    # GeneID z naszego pola GENEINFO (np. "SLC9A3R1:9368") — pozwala rozpoznać zmianę
    # nazwy genu w ClinVar jako zmianę nazwy, a nie jako inny gen.
    our_geneids: dict[int, str] = {}
    cross_path = qc_dir / "krzyzowa_kontrola_100.csv"
    if cross_path.exists():
        cross = pd.read_csv(cross_path)
        for r in cross.itertuples(index=False):
            info = str(getattr(r, "geneinfo_zrodlo", "") or "")
            if ":" in info:
                our_geneids[int(r.variation_id)] = info.split(":", 1)[1].split("|")[0]
        print(f"GeneID z pliku archiwalnego: {len(our_geneids)} wariantów ({cross_path.name})")
    else:
        print(f"Uwaga: brak {cross_path.name} — zmiany nazw genów nie zostaną rozpoznane.")

    targets = sample
    if args.only_empty:
        targets = sample[sample[list(CHECKS)].isna().any(axis=1)]
    ids = [int(v) for v in targets["variation_id"]]
    print(f"Próbka: {sample_path.name} ({len(sample)} wariantów)")
    print(f"Do sprawdzenia w ClinVar: {len(ids)}")

    records: dict[str, dict] = {}
    for start in range(0, len(ids), args.batch):
        chunk = ids[start : start + args.batch]
        print(f"  pobieram {start + 1}–{start + len(chunk)} z {len(ids)}...")
        records.update(fetch_batch(chunk))
        if start + args.batch < len(ids):
            time.sleep(args.pause)

    missing = [i for i in ids if str(i) not in records]
    if missing:
        print(f"\nUWAGA: ClinVar nie zwrócił rekordów dla {len(missing)} identyfikatorów: {missing[:10]}")

    audit_rows = []
    for row in targets.itertuples(index=False):
        rec = records.get(str(row.variation_id))
        if rec is None:
            continue
        verdict = verify_row(row, extract(rec), our_geneids.get(int(row.variation_id)))
        idx = sample.index[sample["variation_id"] == row.variation_id]
        for column in CHECKS:
            sample.loc[idx, column] = verdict[column]
        sample.loc[idx, "uwagi"] = verdict["uwagi"]
        sample.loc[idx, "sprawdzil"] = args.by
        audit_rows.append({"variation_id": row.variation_id, "gene": row.gene, "klasa_2023": row.klasa_2023, **verdict})

    sample.to_csv(sample_path, index=False)
    audit = pd.DataFrame(audit_rows)
    audit_path = qc_dir / "clinvar_api_check.csv"
    audit.to_csv(audit_path, index=False)

    print(f"\nZapisano: {sample_path}\nŚlad kontroli: {audit_path}")
    print("\n=== WYNIK ===")
    for column in CHECKS:
        ok = int((sample[column] == "TAK").sum())
        bad = int((sample[column] == "NIE").sum())
        print(f"  {column:22} TAK: {ok:3}  NIE: {bad:3}  puste: {int(sample[column].isna().sum()):3}")

    n_human = int((audit["_needs_human"] == "TAK").sum()) if len(audit) else 0
    n_bad = int((sample[list(CHECKS)] == "NIE").any(axis=1).sum())
    n_full = int(sample[list(CHECKS)].notna().all(axis=1).sum())
    n_recl = int((audit["_reclassified"] == "TAK").sum()) if len(audit) else 0
    print(f"\n  wiersze z pełnymi czterema polami : {n_full}/{len(sample)}")
    print(f"  wiersze z choć jednym 'NIE'        : {n_bad}")
    print(f"  wykryte reklasyfikacje 2023→2026   : {n_recl}")
    print(f"  wiersze do sprawdzenia okiem        : {n_human}")

    if n_human and len(audit):
        print("\nWiersze wymagające uwagi człowieka:")
        for r in audit[audit["_needs_human"] == "TAK"].itertuples(index=False):
            print(f"  {r.variation_id} {r.gene}: {r.uwagi}")

    print(
        "\nUWAGA: to kontrola automatyczna wobec ClinVar, nie ręczna. Plan wymaga w K1\n"
        "kontroli ręcznej — zespół decyduje, czy ten wynik przyjmuje i ile wariantów\n"
        "sprawdza dodatkowo oczami. Kolumna `sprawdzil` mówi, kto sprawdzał."
    )


if __name__ == "__main__":
    main()
