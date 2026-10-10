# Raport niezależnej kontroli K1 – 10 października 2026

**Status: K1 NIEZALICZONY / wynik częściowy.** Nie wolno nadać taga `data-v1` na podstawie poniższego wyniku.

## Podsumowanie

- Próba: 100 wariantów (84 B, 16 P).
- Kontrola wszystkich czterech kryteriów bezpośrednio w ClinVar: **12/100**.
- Pomocnicze informacje ze źródeł wtórnych: **23** warianty (w tym 4 z czterema wstępnymi „TAK”, ale bez zaliczenia do K1).
- Bez potwierdzonych pól: **65** wariantów.
- Puste komórki kontroli: **283/400**.
- Potwierdzone „NIE”: **0**; nie należy tego interpretować jako 100/100 zgodnych.

## Rekordy potwierdzone bezpośrednio w NCBI ClinVar

| Wiersz CSV | Variation ID | Gen | Klasa 2023 | Bieżąca klasa / uwagi | Źródło |
|---:|---:|---|---|---|---|
| 6 | 224872 | TGFB2 | P (chorobotworczy) | P/LP (TGFB2) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/224872/) |
| 9 | 707756 | PGAP1 | B (lagodny) | Benign/Likely benign (PGAP1) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/707756/) |
| 11 | 988032 | APRT | P (chorobotworczy) | Likely pathogenic (APRT) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/988032/) |
| 13 | 402664 | DNAH14 | B (lagodny) | Benign (DNAH14) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/402664/) |
| 17 | 1682802 | ATP5F1D | B (lagodny) | Conflicting classifications: Uncertain significance + Benign (ATP5F1D) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/1682802/) |
| 20 | 562347 | SLC12A3 | P (chorobotworczy) | P/LP (SLC12A3) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/562347/) |
| 49 | 728614 | CTSB | B (lagodny) | Benign (CTSB) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/728614/) |
| 78 | 66688 | NEFL | P (chorobotworczy) | P/LP (NEFL) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/66688/) |
| 89 | 10473 | ALAS2 | P (chorobotworczy) | Conflicting classifications: Likely pathogenic + Uncertain significance (ALAS2) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/10473/) |
| 93 | 1600443 | LAMA5 | B (lagodny) | Benign (LAMA5) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/1600443/) |
| 95 | 724416 | LAMA1 | B (lagodny) | Benign (LAMA1) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/724416/) |
| 99 | 55829 | ERCC4 | P (chorobotworczy) | P/LP (ERCC4) | [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/variation/55829/) |

## Warianty z pomocniczymi danymi z innych serwisów

Wiersze poniżej należy ponownie skontrolować **na stronie NCBI ClinVar**. „TAK” z takiego serwisu oznacza wstępną zgodność danej cechy, a nie zakończenie kontroli K1.

| Wiersz | Variation ID | Gen | Sprawdzone wstępnie | Uwagi źródłowe |
|---:|---:|---|---|---|
| 3 | 66094 | FBXL4 | gen, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. Sugi Atlas: FBXL4; Likely pathogenic, p.Asp565Gly. |
| 5 | 1098725 | ANKLE2 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. JoGo: ANKLE2; Benign; missense. |
| 25 | 1233474 | PPP1R3A | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: PPP1R3A; Benign; missense; chr7:113879741, brak pełnych alleli. |
| 26 | 1166617 | ADAMTS18 | gen, missense, klasyfikacja, ref | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. JoGo: ADAMTS18; Benign; missense; chr16:77295093 C>A. |
| 31 | 727698 | CCNB3 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: CCNB3; Benign; missense/intronic; bez pełnej pary alleli. |
| 34 | 1414498 | PHGDH | gen, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. Sugi Atlas: PHGDH; Pathogenic/Likely pathogenic; c.1A>G na początku kodonu START — typ missense nieustalony. |
| 35 | 710678 | FBN3 | gen, missense, klasyfikacja, ref | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. JoGo: FBN3; Benign; missense; chr19:8085393 G>A. |
| 36 | 1127931 | CHL1 | gen, missense, ref | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: CHL1; missense; chr3:325995 T>C; podane różne klasy dla zgłoszeń, nieustalona zbiorcza klasa germline. |
| 37 | 790883 | ABCC3 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: ABCC3; Benign; missense, bez pełnej pary alleli. |
| 40 | 1176531 | RAC1 | gen, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. Sugi Atlas: RAC1; Likely pathogenic. |
| 47 | 716309 | CFAP43 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: CFAP43; Benign; missense; bez pełnej pary alleli. |
| 48 | 778587 | ITPR2 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: ITPR2; Benign; missense; bez pełnej pary alleli. |
| 52 | 1235105 | DSTYK | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: DSTYK; Benign; missense; bez pełnej pary alleli. |
| 65 | 788403 | FAM53A | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: FAM53A; Benign; missense; bez pełnej pary alleli. |
| 66 | 732757 | PPP1R18 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: PPP1R18; Benign; missense; bez pełnej pary alleli. |
| 73 | 773370 | KRTAP6-3 | gen, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: KRTAP6-3; Benign; rodzaj konsekwencji molekularnej nieudokumentowany. |
| 75 | 720986 | HIVEP3 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: HIVEP3; Benign; missense; bez pełnej pary alleli. |
| 77 | 735186 | MINK1 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: MINK1; Benign; missense/intronic; bez pełnej pary alleli. |
| 79 | 290568 | LAMC2 | gen, missense, klasyfikacja, ref | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. Sugi Atlas / GeneCards: LAMC2; Conflicting (Likely benign + Uncertain significance); chr1:183218478 C>T. Potencjalna reklasyfikacja 2023→2026: B → Conflicting (do potwierdzenia w ClinVar). |
| 81 | 770351 | SLIT2 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: SLIT2; Benign/Likely benign; missense; bez pełnej pary alleli. |
| 94 | 714593 | PLA2G4E | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: PLA2G4E; Benign; missense; bez pełnej pary alleli. |
| 96 | 768059 | FOXQ1 | gen, missense, klasyfikacja | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. GeneCards: FOXQ1; Benign; missense; bez pełnej pary alleli. |
| 100 | 730731 | ADAMTS1 | gen, missense, klasyfikacja, ref | WSTĘPNIE – źródło wtórne, nie zaliczać do K1 bez potwierdzenia 4 pól w ClinVar NCBI. JoGo: ADAMTS1; Likely benign; missense; chr21:26840001 C>T. |

## Nieweryfikowane rekordy

Numery Variation ID bez żadnego źródłowo potwierdzonego pola w dostępnych materiałach: 103355, 781358, 1164523, 944812, 770862, 1137539, 788204, 258951, 788220, 713756, 723604, 702299, 1335935, 167605, 746282, 748581, 1598609, 745282, 402703, 1169634, 242164, 719502, 749772, 788093, 1269634, 298457, 722207, 790225, 345537, 788168, 735626, 754786, 733974, 530807, 128656, 681158, 776478, 733024, 763952, 459537, 377133, 781385, 215333, 1127547, 1541108, 1526424, 1534567, 504775, 775548, 778168, 1331725, 1244815, 1789259, 723965, 179963, 735806, 770391, 1167257, 768175, 309570, 1596385, 1125935, 521308, 1101358, 1618248.

## Metodologia i ograniczenia

- `klasyfikacja_zgodna = TAK` przy konflikcie aktualnych klasyfikacji, jeżeli typ zmiany to germline, jest zgodne z regułą zadania; przypadki opisano w `uwagi`.
- Pozycje weryfikowano według GRCh38, a pary alleli według genomowego HGVS `NC_...:g.` (nie mylono z transkryptem na nici ujemnej).
- Źródła wtórne (np. GeneCards, JoGo, Sugi Atlas) mogą mieć opóźnione/niepełne klasyfikacje i nie zastępują sekcji Germline classification i Molecular consequence na stronie NCBI.
- Brak odczytu/niepełny odczyt oznaczono pustymi polami, nie wpisano domyślnego „TAK” ani „NIE”.
- Przekazane pliki nie stanowiły repozytorium Git; nie wykonano operacji `git add`, `git commit`, `git tag`.
