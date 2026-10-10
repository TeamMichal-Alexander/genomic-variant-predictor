#!/usr/bin/env python
"""Niezależna kontrola krzyżowa próbki wariantów względem pliku ClinVar (punkt kontrolny K1).

**Po co to jest.** Ręczna kontrola 100 wariantów (`manual_check_100.csv`) sprawdza, czy nasze
dane zgadzają się ze **stroną** ClinVar. Ten skrypt sprawdza rzecz pokrewną, ale inną:
czy nasz parser poprawnie odczytał **plik**, z którego liczyliśmy zbiory. Odpowiada
na pytanie „czy kod nie przekłamał danych", a nie „czy ClinVar ma rację".

**Dlaczego to jest niezależne.** Skrypt celowo **nie importuje** `wyrocznia.clinvar`:
czyta surowe linie VCF i implementuje reguły z TECHNICAL §6.2/§6.3 od zera. Z kodu projektu
bierze wyłącznie obsługę ścieżek (config, wybór pliku wydania) — nic, co dotyczy parsowania
czy klasyfikacji. Gdyby wołał nasz parser, sprawdzałby kod sam ze sobą i nie znaczyłby nic.

Zgodność dwóch niezależnych implementacji tej samej specyfikacji jest mocnym dowodem,
że błędu nie ma — ale **nie zastępuje** kontroli ręcznej wymaganej przez K1.

Przykład:
    python scripts/qc_cross_check_sample.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

# Tylko obsługa ścieżek — żadnej logiki parsowania ani klasyfikacji.
from wyrocznia.utils import find_clinvar_files, load_config, resolve_path  # noqa: E402

# --- reguły przepisane z TECHNICAL §6.3 (nie importowane z kodu projektu) ----

P_VALUES = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
B_VALUES = {"Benign", "Likely_benign", "Benign/Likely_benign"}
STARS_EXACT = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
}
CONFLICTING_PREFIX = "criteria_provided,_conflicting_"

CHECKS = (
    "ref_pos_alt_zgodne",
    "gen_zgodny",
    "missense_zgodny",
    "klasa_zgodna",
    "gwiazdki_zgodne",
    "snv",
    "germline",
)


def stars_of(revstat: str) -> int:
    """Gwiazdki z CLNREVSTAT wg tabeli §6.3 — własna implementacja."""
    if revstat in STARS_EXACT:
        return STARS_EXACT[revstat]
    if revstat.startswith(CONFLICTING_PREFIX):
        return 1
    return 0


def class_of(clnsig: str) -> str:
    """Klasa B / P / '?' z CLNSIG wg §6.3 — własna implementacja."""
    head = clnsig.split("|", 1)[0]
    if head in P_VALUES:
        return "P"
    if head in B_VALUES:
        return "B"
    return "?"


def read_raw_records(vcf_path: Path, wanted: set[str]) -> dict[str, dict]:
    """Surowe linie VCF dla wskazanych VariationID — bez naszego parsera."""
    found: dict[str, dict] = {}
    with gzip.open(vcf_path, "rt") if vcf_path.suffix == ".gz" else open(vcf_path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in wanted:
                continue
            info: dict[str, str] = {}
            for kv in f[7].split(";"):
                key, _, value = kv.partition("=")
                info[key] = value
            found[f[2]] = {
                "chrom": f[0],
                "pos": int(f[1]),
                "ref": f[3],
                "alt": f[4],
                "geneinfo": info.get("GENEINFO", ""),
                "mc": info.get("MC", ""),
                "clnsig": info.get("CLNSIG", ""),
                "clnrevstat": info.get("CLNREVSTAT", ""),
                "origin": info.get("ORIGIN", ""),
                "clnvc": info.get("CLNVC", ""),
            }
            if len(found) == len(wanted):
                break
    return found


def check_sample(sample: pd.DataFrame, found: dict[str, dict]) -> pd.DataFrame:
    """Porównuje każdy wiersz próbki z surowym rekordem z pliku."""
    rows = []
    for r in sample.itertuples(index=False):
        vid = str(r.variation_id)
        src = found.get(vid)
        if src is None:
            rows.append({"variation_id": vid, "znaleziony": "NIE", "wszystko_zgodne": "NIE"})
            continue

        coords_ok = (
            src["chrom"] == str(r.chrom)
            and src["pos"] == int(r.pos)
            and src["ref"] == r.ref
            and src["alt"] == r.alt
        )
        gene_ok = "|" not in src["geneinfo"] and src["geneinfo"].split(":")[0] == r.gene
        mc_ok = "missense_variant" in src["mc"] and "splice" not in src["mc"]
        expected_class = "P" if str(r.klasa_2023).startswith("P") else "B"
        class_ok = class_of(src["clnsig"]) == expected_class
        stars_ok = stars_of(src["clnrevstat"]) == int(r.stars)
        snv_ok = src["clnvc"] == "single_nucleotide_variant" and len(src["ref"]) == len(src["alt"]) == 1
        germline_ok = src["origin"].isdigit() and int(src["origin"]) & 1 == 1

        verdicts = {
            "ref_pos_alt_zgodne": coords_ok,
            "gen_zgodny": gene_ok,
            "missense_zgodny": mc_ok,
            "klasa_zgodna": class_ok,
            "gwiazdki_zgodne": stars_ok,
            "snv": snv_ok,
            "germline": germline_ok,
        }
        rows.append(
            {
                "variation_id": vid,
                "znaleziony": "TAK",
                **{k: ("TAK" if v else "NIE") for k, v in verdicts.items()},
                "clnsig_zrodlo": src["clnsig"],
                "clnrevstat_zrodlo": src["clnrevstat"],
                "geneinfo_zrodlo": src["geneinfo"],
                "wszystko_zgodne": "TAK" if all(verdicts.values()) else "NIE",
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    ap.add_argument("--sample", default=None, help="CSV z próbką (domyślnie results/qc/manual_check_100.csv)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    qc_dir = resolve_path(cfg, "results") / "qc"
    sample_path = Path(args.sample) if args.sample else qc_dir / "manual_check_100.csv"
    if not sample_path.exists():
        raise SystemExit(f"Brak {sample_path} — uruchom scripts/02_build_variants.py")

    archive_path, _ = find_clinvar_files(resolve_path(cfg, "raw"), cfg["data"]["clinvar_archive_year"])
    if archive_path is None:
        raise SystemExit("Brak archiwalnego wydania ClinVar w data/raw — uruchom scripts/00_download.sh")

    sample = pd.read_csv(sample_path)
    print(f"Próbka:       {sample_path.name} ({len(sample)} wariantów)")
    print(f"Źródło:       {archive_path.name} (czytane surowo, bez wyrocznia.clinvar)")

    found = read_raw_records(archive_path, {str(v) for v in sample["variation_id"]})
    result = check_sample(sample, found)

    out_path = qc_dir / "krzyzowa_kontrola_100.csv"
    result.to_csv(out_path, index=False)

    n = len(sample)
    print(f"\nOdnalezionych w pliku:  {(result['znaleziony'] == 'TAK').sum()}/{n}\n")
    for column in CHECKS:
        ok = int((result[column] == "TAK").sum())
        print(f"  {column:20} {ok:3}/{n}  {'OK' if ok == n else '<<< NIEZGODNOSCI'}")

    n_ok = int((result["wszystko_zgodne"] == "TAK").sum())
    print(f"\nWszystkie kontrole zgodne: {n_ok}/{n}")
    print(f"Zapisano: {out_path}")

    if n_ok < n:
        print("\nNiezgodne rekordy:")
        print(result[result["wszystko_zgodne"] == "NIE"].to_string(index=False))
        raise SystemExit(1)

    print(
        "\nParser odczytał plik poprawnie dla całej próbki. To NIE zalicza K1 —\n"
        "punkt kontrolny wymaga ręcznej kontroli względem stron ClinVar\n"
        "(patrz results/qc/INSTRUKCJA_kontroli_100.md)."
    )


if __name__ == "__main__":
    main()
