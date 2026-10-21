# clinvar-parsing Specification

## Purpose
Parsowanie wydań ClinVar VCF w czystym Pythonie (TECHNICAL §6.1–6.3): pola INFO, normalizacja `CLNSIG` do B/P/VUS, gwiazdki z `CLNREVSTAT` i filtry F1–F10 z lejkiem odrzuceń.

## Requirements
### Requirement: Parsowanie ClinVar VCF bez bibliotek kompilowanych

System MUST czytać pliki ClinVar VCF (spakowane `gzip` i rozpakowane) wyłącznie standardową
biblioteką Pythona oraz `pandas`/`numpy`. Użycie `pysam` ani `cyvcf2` jest zabronione, żeby projekt
działał identycznie na macOS, Windows i w Google Colab. Z kolumny INFO system MUST wyciągać
dokładnie sześć kluczy: `CLNSIG`, `CLNREVSTAT`, `CLNVC`, `MC`, `ORIGIN`, `GENEINFO`.
Kolumna `ID` z VCF MUST być zapisana jako `variation_id` (ClinVar VariationID — stabilny między
wydaniami i jedyny łącznik 2023 ↔ 2026).

#### Scenario: Pomijanie linii nagłówka

- **WHEN** plik zawiera linie zaczynające się od `##` oraz linię `#CHROM`
- **THEN** żadna z nich nie trafia do wyniku, a parser zwraca tylko wiersze danych

#### Scenario: Wyciąganie pól INFO

- **WHEN** wiersz ma INFO `ALLELEID=1;CLNSIG=Pathogenic;CLNVC=single_nucleotide_variant;GENEINFO=BRCA1:672`
- **THEN** wynik zawiera `CLNSIG="Pathogenic"`, `CLNVC="single_nucleotide_variant"`,
  `GENEINFO="BRCA1:672"`, a klucz `ALLELEID` jest pominięty

#### Scenario: Brakujące pola INFO

- **WHEN** wiersz nie ma któregoś z sześciu kluczy
- **THEN** odpowiadająca kolumna ma wartość pustą, a parser nie zgłasza wyjątku

#### Scenario: Plik rozpakowany i spakowany dają ten sam wynik

- **WHEN** ten sam VCF zostanie podany raz jako `.vcf`, raz jako `.vcf.gz`
- **THEN** zwrócone tabele są identyczne

### Requirement: Normalizacja klasyfikacji klinicznej do klas B, P i VUS

System MUST normalizować `CLNSIG`, biorąc część napisu przed pierwszym znakiem `|`, a następnie
odwzorowując ją na klasę: `Pathogenic`, `Likely_pathogenic`, `Pathogenic/Likely_pathogenic` → `P`;
`Benign`, `Likely_benign`, `Benign/Likely_benign` → `B`; `Uncertain_significance` → `VUS`.
Każda inna wartość (m.in. `Conflicting_*`, `risk_factor`, `drug_response`, warianty
`*low_penetrance*`) MUST dawać brak klasy, co oznacza odrzucenie wariantu w filtrze F6.
Etykieta liczbowa MUST wynosić `1` dla `P` i `0` dla `B`.

#### Scenario: Klasa patogenna i łagodna

- **WHEN** `CLNSIG` ma wartość `Pathogenic/Likely_pathogenic`
- **THEN** klasa to `P`, a etykieta `1`

#### Scenario: Obcinanie części po pionowej kresce

- **WHEN** `CLNSIG` ma wartość `Uncertain_significance|_drug_response`
- **THEN** klasa to `VUS` (liczy się tylko część przed `|`)

#### Scenario: Konflikty i wartości nieklasyfikujące

- **WHEN** `CLNSIG` ma wartość `Conflicting_classifications_of_pathogenicity`,
  `risk_factor` albo `Likely_pathogenic,_low_penetrance`
- **THEN** klasa nie zostaje przypisana i wariant odpada w F6

### Requirement: Przeliczanie review status na gwiazdki

System MUST przeliczać `CLNREVSTAT` na liczbę gwiazdek 0–4 zgodnie z tabelą:
`practice_guideline` → 4; `reviewed_by_expert_panel` → 3;
`criteria_provided,_multiple_submitters,_no_conflicts` → 2;
`criteria_provided,_single_submitter` → 1; `criteria_provided,_conflicting_*` → 1;
`no_assertion_*`, `no_classification_*`, `no_interpretation_*` → 0.
Wartość nieznana MUST dawać 0 gwiazdek **i** ostrzeżenie w logu (żeby nowe słownictwo ClinVar
nie przeszło niezauważone).

#### Scenario: Znane wartości review status

- **WHEN** `CLNREVSTAT` to `criteria_provided,_multiple_submitters,_no_conflicts`
- **THEN** liczba gwiazdek wynosi 2

#### Scenario: Nieznana wartość review status

- **WHEN** `CLNREVSTAT` to wartość nieobecna w tabeli
- **THEN** liczba gwiazdek wynosi 0, a system zgłasza ostrzeżenie zawierające tę wartość

#### Scenario: Brak pola review status

- **WHEN** wiersz nie ma `CLNREVSTAT`
- **THEN** liczba gwiazdek wynosi 0

### Requirement: Filtry F1–F10 stosowane w ustalonej kolejności z lejkiem odrzuceń

System MUST stosować filtry dokładnie w kolejności F1–F10 i po każdym z nich zapisywać liczbę
pozostałych rekordów oraz liczbę odrzuconych („lejek”), zwracany jako tabela do raportu T1.
Reguły: F1 chromosom należy do listy z configu; F2 `CLNVC == "single_nucleotide_variant"`
oraz `len(ref) == len(alt) == 1` i oba znaki należą do `ACGT`; F3 pole `ORIGIN` obecne
i `int(ORIGIN) & 1 == 1`, przy czym brak pola MUST być liczony osobno; F4 `MC` zawiera
`missense_variant` **i nie** zawiera `splice`; F5 `GENEINFO` niepuste i bez znaku `|`,
gen to część przed `:`; F6 klasa należy do {B, P, VUS}; F7 gwiazdki ≥ `min_stars` z configu;
F8 litera REF zgodna z genomem na pozycji `pos` (1-based); F9 całe okno mieści się
w chromosomie i nie zawiera N; F10 duplikaty `(chrom, pos, ref, alt)`.

#### Scenario: Odrzucenie wariantu z innego chromosomu

- **WHEN** wariant ma `chrom` równy `Y` albo `MT`
- **THEN** odpada w F1, a licznik F1 rośnie o jeden

#### Scenario: Odrzucenie wariantu, który nie jest SNV

- **WHEN** wariant ma `ref="G"` i `alt="GCCT"` albo `CLNVC` inne niż `single_nucleotide_variant`
- **THEN** odpada w F2

#### Scenario: Wymóg pochodzenia germline

- **WHEN** `ORIGIN=1` (bit germline ustawiony)
- **THEN** wariant przechodzi F3
- **WHEN** `ORIGIN=2` (somatyczny) albo pola `ORIGIN` brak
- **THEN** wariant odpada w F3, a przypadek braku pola jest policzony osobno

#### Scenario: Wariant missense bez udziału splicingu

- **WHEN** `MC` zawiera `SO:0001583|missense_variant`
- **THEN** wariant przechodzi F4
- **WHEN** `MC` zawiera jednocześnie `missense_variant` i `splice_donor_variant`
- **THEN** wariant odpada w F4

#### Scenario: Wymóg jednego genu

- **WHEN** `GENEINFO` to `BRCA1:672`
- **THEN** wariant przechodzi F5 z `gene="BRCA1"`
- **WHEN** `GENEINFO` to `BRCA1:672|NBR2:10230` albo jest puste
- **THEN** wariant odpada w F5

#### Scenario: Progi klasyfikacji i gwiazdek

- **WHEN** klasa jest przypisana, ale gwiazdek jest 0
- **THEN** wariant przechodzi F6 i odpada w F7

#### Scenario: Niezgodność litery REF z genomem

- **WHEN** w genomie na pozycji `pos` stoi litera inna niż `ref`
- **THEN** wariant odpada w F8, a liczba takich przypadków jest raportowana

#### Scenario: Okno wychodzące za chromosom lub zawierające N

- **WHEN** `pos` jest bliżej niż 256 nt od początku chromosomu albo bliżej niż 255 nt od końca
- **THEN** wariant odpada w F9
- **WHEN** okno 512 nt wokół wariantu zawiera choć jedną literę N
- **THEN** wariant odpada w F9

#### Scenario: Duplikaty tej samej zmiany

- **WHEN** dwa różne `variation_id` opisują tę samą zmianę `(chrom, pos, ref, alt)` i mają
  **zgodne** klasy
- **THEN** zostaje pierwszy z nich, drugi jest policzony jako duplikat w F10
- **WHEN** dwa różne `variation_id` opisują tę samą zmianę, ale mają **sprzeczne** klasy
- **THEN** odrzucone zostają wszystkie takie rekordy

### Requirement: Równoważność drogi strumieniowej i tabelarycznej

Pliki ClinVar mają miliony rekordów, więc ścieżka produkcyjna MUST czytać je strumieniowo
i odsiewać rekordy w trakcie czytania. Niezależnie od tego system MUST udostępniać czytelną
ścieżkę tabelaryczną (`parse_clinvar_vcf` + `apply_filters`). Obie ścieżki MUST dawać
identyczne tabele wynikowe i identyczne lejki dla tego samego wejścia.

#### Scenario: Zgodność obu ścieżek na tym samym pliku

- **WHEN** ten sam plik VCF zostanie przetworzony ścieżką strumieniową i tabelaryczną
- **THEN** wynikowe tabele wariantów są identyczne i oba lejki mają te same liczby

