#!/usr/bin/env python
"""Budowa zbiorów wariantów S_all, S_main i T + raport jakości (TECHNICAL §6.4).

To **jedyny** skrypt, który zapisuje etykiety 2026 do `data/sealed/` (§13.2). Nie czyta
ich z powrotem i nie pokazuje rozkładu klas w zbiorze T — wypisuje wyłącznie łączną
liczność. Odczyt plomby ma prawo wykonać tylko `09_evaluate_timetest.py`, po tagu
`predictions-sealed`.

Wejście:  data/raw/clinvar_<archiwalne>.vcf.gz, data/raw/clinvar_<biezace>.vcf.gz,
          data/genome/*.npy
Wyjście:  data/processed/{S_all,S_main,T_ids}.parquet, funnel_*.csv,
          data/sealed/T_labels_SEALED.parquet, results/qc/*, results/tables/T1_data.csv

Przykład:
    python scripts/02_build_variants.py --config configs/default.yaml
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sklearn.model_selection import StratifiedGroupKFold  # noqa: E402

from wyrocznia.clinvar import Funnel, parse_and_filter, ref_match_fraction  # noqa: E402
from wyrocznia.genome import load_genome  # noqa: E402
from wyrocznia.utils import (  # noqa: E402
    df_to_markdown,
    find_clinvar_files,
    load_config,
    resolve_path,
    set_seed,
    sha256_file,
    write_meta,
)

#: Warunek punktu kontrolnego K1 (plan, tabela punktów kontrolnych).
K1_REF_MATCH_THRESHOLD = 0.95


def build_t_set(vus_2023: pd.DataFrame, new_release: pd.DataFrame, min_stars: int) -> pd.DataFrame:
    """Zbiór T: wariant był VUS w 2023, a w 2026 ma klasę B/P z wystarczającą liczbą gwiazdek.

    Łączymy po `variation_id` **i** po współrzędnych `chrom, pos, ref, alt` (§6.4): sam
    identyfikator nie wystarcza, bo gdyby ClinVar zmienił wariantowi współrzędne, łączylibyśmy
    dwie różne rzeczy.
    """
    reclassified = (
        new_release[new_release["var_class"].isin(["B", "P"]) & (new_release["stars"] >= min_stars)]
        [["variation_id", "chrom", "pos", "ref", "alt", "label", "stars"]]
        .rename(columns={"label": "label_2026", "stars": "stars_2026"})
    )
    return vus_2023.merge(
        reclassified,
        on=["variation_id", "chrom", "pos", "ref", "alt"],
        how="inner",
    )


def assign_folds(df: pd.DataFrame, n_folds: int, fold_seed: int) -> pd.DataFrame:
    """Dokłada kolumnę `fold` 0…n-1, trzymając cały gen w jednym foldzie (§6.4).

    Warianty jednego genu nie są niezależne (ten sam kontekst, często ta sama choroba),
    więc podział losowy po wariantach zawyżałby wynik sondy.
    """
    df = df.reset_index(drop=True).copy()
    df["fold"] = -1
    splitter = StratifiedGroupKFold(n_splits=n_folds, shuffle=True, random_state=fold_seed)
    for k, (_, test_idx) in enumerate(splitter.split(df, df["label"], groups=df["gene"])):
        df.loc[test_idx, "fold"] = k
    if (df["fold"] < 0).any():
        raise RuntimeError("część wariantów nie dostała foldu — sprawdź StratifiedGroupKFold")
    return df


def class_counts(df: pd.DataFrame) -> dict[str, int]:
    """Liczności klas — używane dla S_all i S_main (nigdy dla T przed E5)."""
    counts = df["label"].value_counts().to_dict()
    return {"B": int(counts.get(0, 0)), "P": int(counts.get(1, 0)), "razem": int(len(df))}


def write_manual_check_sample(df: pd.DataFrame, cfg: dict, out_path: Path) -> int:
    """Losowa próbka wariantów z S_main do ręcznej kontroli przez zespół (E1, zadanie 6).

    Próbka pochodzi **wyłącznie** z `S_main`, więc nie ujawnia niczego o zbiorze T.
    Ziarno jest w configu, żeby każdy dostał tę samą setkę.
    """
    size = min(int(cfg["qc"]["sample_size"]), len(df))
    sample = df.sample(n=size, random_state=int(cfg["qc"]["sample_seed"])).copy()
    sample["klasa_2023"] = np.where(sample["label"] == 1, "P (chorobotworczy)", "B (lagodny)")
    sample["link_clinvar"] = [
        cfg["qc"]["clinvar_url"].format(variation_id=v) for v in sample["variation_id"]
    ]
    # Puste kolumny do wypełnienia ręcznie — po jednej na sprawdzaną rzecz.
    for column in ("sprawdzil", "gen_zgodny", "missense_zgodny", "klasyfikacja_zgodna", "ref_zgodny", "uwagi"):
        sample[column] = ""
    columns = [
        "variation_id",
        "chrom",
        "pos",
        "ref",
        "alt",
        "gene",
        "klasa_2023",
        "stars",
        "link_clinvar",
        "sprawdzil",
        "gen_zgodny",
        "missense_zgodny",
        "klasyfikacja_zgodna",
        "ref_zgodny",
        "uwagi",
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    sample[columns].to_csv(out_path, index=False)
    return size


def write_qc_report(
    path: Path,
    funnels: dict[str, Funnel],
    s_all: pd.DataFrame,
    s_main: pd.DataFrame,
    n_t: int,
    excluded: dict[str, int],
    sample_size: int,
) -> None:
    """Raport jakości danych (E1, zadanie 5).

    Podaje wyłącznie **łączną** liczność T — rozkład klas w T to informacja z przyszłości
    i nie wolno jej pokazać przed etapem E5.
    """
    lines: list[str] = [
        "# Raport jakości danych — etap E1",
        "",
        "Wygenerowany przez `scripts/02_build_variants.py`. Liczby pochodzą z jednego przebiegu",
        "na wydaniach ClinVar wpisanych do `data/MANIFEST.json`.",
        "",
        "> Uwaga: o zbiorze `T` podajemy **tylko łączną liczność**. Rozkład klas w `T` jest",
        "> zaplombowany do etapu E5 (TECHNICAL §13).",
        "",
    ]

    for label, funnel in funnels.items():
        frac = ref_match_fraction(funnel)
        lines += [
            f"## Lejek filtrów — wydanie {label}",
            "",
            df_to_markdown(funnel.to_frame()),
            "",
            f"Zgodność litery REF z genomem: **{frac:.2%}** "
            f"({'spełnia' if frac >= K1_REF_MATCH_THRESHOLD else 'NIE spełnia'} warunek K1 ≥ "
            f"{K1_REF_MATCH_THRESHOLD:.0%}).",
            "",
        ]

    s_all_counts, s_main_counts = class_counts(s_all), class_counts(s_main)
    lines += [
        "## Liczności zbiorów",
        "",
        "| Zbiór | B (łagodne) | P (chorobotwórcze) | Razem | Genów |",
        "|---|---|---|---|---|",
        f"| `S_all` | {s_all_counts['B']} | {s_all_counts['P']} | {s_all_counts['razem']} "
        f"| {s_all['gene'].nunique()} |",
        f"| `S_main` | {s_main_counts['B']} | {s_main_counts['P']} | {s_main_counts['razem']} "
        f"| {s_main['gene'].nunique()} |",
        f"| `T` | — (plomba) | — (plomba) | {n_t} | {excluded['genes']} |",
        "",
        f"Wykluczenie genów zbioru `T` z `S_all` usunęło **{excluded['variants']}** wariantów "
        f"i **{excluded['genes']}** genów. `S_main` to "
        f"{s_main_counts['razem'] / max(s_all_counts['razem'], 1):.1%} zbioru `S_all`.",
        "",
        "## Rozkład po chromosomach (`S_main`)",
        "",
    ]

    chrom_counts = s_main.groupby("chrom", sort=False).size().reset_index(name="wariantow")
    chrom_counts["udzial"] = (chrom_counts["wariantow"] / len(s_main)).map("{:.2%}".format)
    lines += [df_to_markdown(chrom_counts), ""]

    lines += ["## 20 najliczniejszych genów (`S_main`)", ""]
    top = s_main["gene"].value_counts().head(20).reset_index()
    top.columns = ["gen", "wariantow"]
    lines += [df_to_markdown(top), ""]

    lines += [
        "## Podział na foldy (`S_main`)",
        "",
        df_to_markdown(s_main.groupby("fold").agg(wariantow=("label", "size"), P=("label", "sum")).reset_index()),
        "",
        "## Kontrola ręczna",
        "",
        f"`results/qc/manual_check_100.csv` — {sample_size} losowych wariantów z `S_main` "
        "z odnośnikami do ClinVar. Każda osoba sprawdza swoją część i wypełnia puste kolumny "
        "(gen, typ missense, klasyfikacja, litera REF). Warunek K1 wymaga 100/100 zgodnych.",
        "",
    ]

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")


def write_t1_table(path: Path, funnels: dict[str, Funnel], sizes: dict[str, int]) -> None:
    """Tabela T1 do sprawozdania: lejki obu wydań + liczności zbiorów (§16)."""
    frames = []
    for label, funnel in funnels.items():
        frame = funnel.to_frame()
        frame.insert(0, "wydanie", label)
        frames.append(frame)
    for name, value in sizes.items():
        frames.append(pd.DataFrame([{"wydanie": "zbiory", "krok": name, "pozostalo": value, "odrzucono": 0, "uwagi": ""}]))
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.concat(frames, ignore_index=True).to_csv(path, index=False)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="configs/default.yaml", help="plik z parametrami (§18)")
    args = ap.parse_args()

    cfg = load_config(args.config)
    set_seed(int(cfg["data"]["fold_seed"]))

    raw_dir = resolve_path(cfg, "raw")
    processed_dir = resolve_path(cfg, "processed")
    sealed_dir = resolve_path(cfg, "sealed")
    genome_dir = resolve_path(cfg, "genome")
    results_dir = resolve_path(cfg, "results")
    manifest_path = resolve_path(cfg, "manifest")
    processed_dir.mkdir(parents=True, exist_ok=True)
    sealed_dir.mkdir(parents=True, exist_ok=True)

    archive_path, current_path = find_clinvar_files(raw_dir, cfg["data"]["clinvar_archive_year"])
    if archive_path is None or current_path is None:
        raise SystemExit(
            f"Brak wydań ClinVar w {raw_dir}. Uruchom scripts/00_download.sh "
            f"(archiwalne: {archive_path}, bieżące: {current_path})."
        )
    print(f"ClinVar archiwalny: {archive_path.name}")
    print(f"ClinVar bieżący:    {current_path.name}")

    print("Wczytuję genom (mmap)...")
    genome = load_genome(genome_dir, cfg["data"]["chroms"])
    min_stars = int(cfg["data"]["min_stars"])

    print("\nFiltruję wydanie archiwalne (F1–F10)...")
    old_df, old_funnel = parse_and_filter(archive_path, genome, cfg, label="archiwalne")
    print(f"  zostało {len(old_df):,} wariantów; zgodność REF: {ref_match_fraction(old_funnel):.2%}")

    print("Filtruję wydanie bieżące (F1–F10)...")
    new_df, new_funnel = parse_and_filter(current_path, genome, cfg, label="biezace")
    print(f"  zostało {len(new_df):,} wariantów; zgodność REF: {ref_match_fraction(new_funnel):.2%}")

    archive_year = cfg["data"]["clinvar_archive_year"]
    old_funnel.to_csv(processed_dir / f"funnel_{archive_year}.csv")
    new_funnel.to_csv(processed_dir / "funnel_biezace.csv")

    # --- S_all: warianty jednoznaczne z wydania archiwalnego -----------------
    s_all = old_df[old_df["var_class"].isin(["B", "P"])].copy()
    s_all["label"] = s_all["label"].astype("int64")
    s_all = s_all.drop(columns=["var_class"]).reset_index(drop=True)
    s_all.to_parquet(processed_dir / "S_all.parquet", index=False)
    print(f"\nS_all: {len(s_all):,} wariantów, {s_all['gene'].nunique():,} genów")

    # --- T: historyczne VUS przeklasyfikowane w wydaniu bieżącym -------------
    vus_old = old_df[old_df["var_class"] == "VUS"].drop(columns=["var_class", "label"])
    t_full = build_t_set(vus_old, new_df, min_stars)
    # Celowo wypisujemy TYLKO łączną liczność — bez podziału na klasy (§6.4).
    print(f"T (historyczne VUS → klasa jednoznaczna): {len(t_full):,} wariantów")

    t_ids = t_full[["variation_id", "chrom", "pos", "ref", "alt", "gene"]].reset_index(drop=True)
    t_ids.to_parquet(processed_dir / "T_ids.parquet", index=False)

    # --- plomba: etykiety 2026 ----------------------------------------------
    sealed_path = sealed_dir / "T_labels_SEALED.parquet"
    t_full[["variation_id", "label_2026", "stars_2026"]].astype(
        {"label_2026": "int64", "stars_2026": "int64"}
    ).reset_index(drop=True).to_parquet(sealed_path, index=False)
    sealed_sha = sha256_file(sealed_path)
    with open(manifest_path, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    manifest["sealed_labels_sha256"] = sealed_sha
    with open(manifest_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
        f.write("\n")
    print(f"Etykiety zaplombowane; SHA-256 w manifeście: {sealed_sha[:16]}...")

    if len(t_full) < int(cfg["data"]["min_t_size"]):
        print(
            f"\nUWAGA: T ma {len(t_full)} wariantów, mniej niż próg "
            f"{cfg['data']['min_t_size']}. Plan przewiduje wcześniejsze wydanie archiwalne "
            "(data.clinvar_archive_year) — decyzję zapisz w docs/dziennik.md PRZED ewaluacją."
        )

    # --- S_main: S_all bez genów obecnych w T --------------------------------
    t_genes = set(t_ids["gene"].unique())
    in_t_gene = s_all["gene"].isin(t_genes)
    excluded = {
        "variants": int(in_t_gene.sum()),
        "genes": int(s_all.loc[in_t_gene, "gene"].nunique()),
    }
    s_main = s_all[~in_t_gene].reset_index(drop=True)
    print(
        f"S_main: {len(s_main):,} wariantów, {s_main['gene'].nunique():,} genów "
        f"(wykluczono {excluded['variants']:,} wariantów z {excluded['genes']:,} genów zbioru T)"
    )

    fraction = len(s_main) / max(len(s_all), 1)
    if fraction < float(cfg["data"]["min_s_main_fraction"]):
        print(
            f"\nUWAGA: S_main to tylko {fraction:.1%} S_all (próg "
            f"{float(cfg['data']['min_s_main_fraction']):.0%}). Zapisz to w docs/dziennik.md; "
            "wariant bez wykluczenia genów policz jako analizę wrażliwości (§13.6)."
        )

    s_main = assign_folds(s_main, int(cfg["data"]["n_folds"]), int(cfg["data"]["fold_seed"]))
    s_main.to_parquet(processed_dir / "S_main.parquet", index=False)
    fold_sizes = s_main["fold"].value_counts().sort_index()
    print("Foldy: " + ", ".join(f"{k}: {int(v):,}" for k, v in fold_sizes.items()))

    # --- raport jakości, próbka i tabela T1 ----------------------------------
    qc_dir = results_dir / "qc"
    sample_size = write_manual_check_sample(s_main, cfg, qc_dir / "manual_check_100.csv")
    funnels = {str(archive_year): old_funnel, "biezace": new_funnel}
    write_qc_report(
        qc_dir / "data_report.md",
        funnels,
        s_all,
        s_main,
        n_t=len(t_ids),
        excluded=excluded,
        sample_size=sample_size,
    )
    write_t1_table(
        results_dir / "tables" / "T1_data.csv",
        funnels,
        {"S_all": len(s_all), "S_main": len(s_main), "T": len(t_ids), "geny_S_main": s_main["gene"].nunique()},
    )

    write_meta(
        processed_dir,
        cfg,
        extra={
            "script": "02_build_variants.py",
            "clinvar_archive": archive_path.name,
            "clinvar_current": current_path.name,
            "n_s_all": len(s_all),
            "n_s_main": len(s_main),
            "n_t": len(t_ids),
            "n_genes_s_main": int(s_main["gene"].nunique()),
            "excluded_by_t_genes": excluded,
            "ref_match_fraction": {k: float(ref_match_fraction(v)) for k, v in funnels.items()},
        },
    )
    print(f"\nGotowe. Raport: {qc_dir / 'data_report.md'}")
    print("Następny krok: python scripts/03_build_windows.py --config configs/default.yaml")


if __name__ == "__main__":
    main()
