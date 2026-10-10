# Raport jakości danych — etap E1

Wygenerowany przez `scripts/02_build_variants.py`. Liczby pochodzą z jednego przebiegu
na wydaniach ClinVar wpisanych do `data/MANIFEST.json`.

> Uwaga: o zbiorze `T` podajemy **tylko łączną liczność**. Rozkład klas w `T` jest
> zaplombowany do etapu E5 (TECHNICAL §13).

## Lejek filtrów — wydanie 2023

| krok           | pozostalo | odrzucono | uwagi                       |
|----------------|-----------|-----------|-----------------------------|
| wejscie        | 1577987   | 0         |                             |
| F1_chrom       | 1575037   | 2950      |                             |
| F2_snv         | 1411896   | 163141    |                             |
| F3_germline    | 1362852   | 49044     | brak pola ORIGIN: 2662      |
| F4_missense    | 623696    | 739156    |                             |
| F5_single_gene | 576323    | 47373     |                             |
| F6_class       | 540128    | 36195     |                             |
| F7_stars       | 525883    | 14245     |                             |
| F8_ref_match   | 525883    | 0         |                             |
| F9_window      | 525883    | 0         |                             |
| F10_duplicates | 525883    | 0         | sprzeczne: 0, powtorzone: 0 |

Zgodność litery REF z genomem: **100.00%** (spełnia warunek K1 ≥ 95%).

## Lejek filtrów — wydanie biezace

| krok           | pozostalo | odrzucono | uwagi                       |
|----------------|-----------|-----------|-----------------------------|
| wejscie        | 4588517   | 0         |                             |
| F1_chrom       | 4584633   | 3884      |                             |
| F2_snv         | 4260447   | 324186    |                             |
| F3_germline    | 3973936   | 286511    | brak pola ORIGIN: 1624      |
| F4_missense    | 2490771   | 1483165   |                             |
| F5_single_gene | 2216663   | 274108    |                             |
| F6_class       | 2105545   | 111118    |                             |
| F7_stars       | 2075953   | 29592     |                             |
| F8_ref_match   | 2075953   | 0         |                             |
| F9_window      | 2075953   | 0         |                             |
| F10_duplicates | 2075953   | 0         | sprzeczne: 0, powtorzone: 0 |

Zgodność litery REF z genomem: **100.00%** (spełnia warunek K1 ≥ 95%).

## Liczności zbiorów

| Zbiór | B (łagodne) | P (chorobotwórcze) | Razem | Genów |
|---|---|---|---|---|
| `S_all` | 53443 | 28136 | 81579 | 7602 |
| `S_main` | 31292 | 5601 | 36893 | 6478 |
| `T` | — (plomba) | — (plomba) | 7303 | 1124 |

Wykluczenie genów zbioru `T` z `S_all` usunęło **44686** wariantów i **1124** genów. `S_main` to 45.2% zbioru `S_all`.

## Rozkład po chromosomach (`S_main`)

| chrom | wariantow | udzial |
|-------|-----------|--------|
| 1     | 3731      | 10.11% |
| 2     | 2479      | 6.72%  |
| 3     | 2048      | 5.55%  |
| 4     | 1589      | 4.31%  |
| 5     | 1488      | 4.03%  |
| 6     | 1816      | 4.92%  |
| 7     | 1524      | 4.13%  |
| 8     | 1473      | 3.99%  |
| 9     | 1419      | 3.85%  |
| 10    | 1779      | 4.82%  |
| 11    | 2107      | 5.71%  |
| 12    | 2158      | 5.85%  |
| 13    | 521       | 1.41%  |
| 14    | 1155      | 3.13%  |
| 15    | 1421      | 3.85%  |
| 16    | 1663      | 4.51%  |
| 17    | 1977      | 5.36%  |
| 18    | 701       | 1.90%  |
| 19    | 2048      | 5.55%  |
| 20    | 1033      | 2.80%  |
| 21    | 403       | 1.09%  |
| 22    | 806       | 2.18%  |
| X     | 1554      | 4.21%  |

## 20 najliczniejszych genów (`S_main`)

| gen     | wariantow |
|---------|-----------|
| SYNE2   | 194       |
| RP1L1   | 176       |
| FLG     | 135       |
| PTPN11  | 119       |
| LAMA5   | 104       |
| SLC12A3 | 103       |
| SYNE1   | 95        |
| PCNT    | 93        |
| FAT4    | 91        |
| CDH23   | 85        |
| DNAH9   | 82        |
| FBN3    | 82        |
| TRIOBP  | 79        |
| FAT1    | 77        |
| HNF1B   | 76        |
| OTOG    | 74        |
| DCX     | 74        |
| G6PD    | 73        |
| HSPG2   | 71        |
| ASPM    | 69        |

## Podział na foldy (`S_main`)

| fold | wariantow | P    |
|------|-----------|------|
| 0    | 7381      | 1122 |
| 1    | 7379      | 1120 |
| 2    | 7377      | 1119 |
| 3    | 7377      | 1120 |
| 4    | 7379      | 1120 |

## Kontrola ręczna

`results/qc/manual_check_100.csv` — 100 losowych wariantów z `S_main` z odnośnikami do ClinVar. Każda osoba sprawdza swoją część i wypełnia puste kolumny (gen, typ missense, klasyfikacja, litera REF). Warunek K1 wymaga 100/100 zgodnych.
