# baseline-features Specification

## Purpose
Cechy baseline'ów z samej sekwencji (TECHNICAL §11.1–11.2, `baselines.py`, `scripts/06_baselines.py`): one-hot kontekstu trinukleotydowego (192) i k-mery (Δ ALT − REF wokół wariantu + skład okna, 5 780), zapisywane dla `S_main` i `T` z identyfikatorami wariantów — punkt odniesienia „bez modelu językowego”.

## Requirements

### Requirement: Cechy trinukleotydowe

Dla okien REF i liter ALT system MUST zwracać one-hot kontekstu (litera przed wariantem, REF, ALT,
litera po wariancie) o 192 kolumnach, z dokładnie jedną jedynką w każdym wierszu (TECHNICAL §11.1).
Kontekst MUST być brany z nici +, bez zwijania par komplementarnych. ALT równe REF MUST dawać
`ValueError`.

#### Scenario: Jedna jedynka

- **WHEN** policzono cechy dla dowolnych poprawnych okien
- **THEN** macierz ma 192 kolumny, a suma każdego wiersza = 1

#### Scenario: Znany kontekst

- **WHEN** okno ma `A` przed wariantem, REF `C`, ALT `T`, `G` po wariancie
- **THEN** jedynka stoi w kolumnie o nazwie `A[C>T]G`

#### Scenario: Wszystkie konteksty osiągalne

- **WHEN** podano wszystkie 192 kombinacje
- **THEN** każda kolumna ma dokładnie jedną jedynkę

#### Scenario: ALT = REF

- **WHEN** litera ALT jest równa REF
- **THEN** `ValueError`

### Requirement: Cechy k-merowe

System MUST zwracać macierz rzadką będącą konkatenacją: (a) różnic liczby k-merów ALT − REF w
odcinku `2·local_flank + 1` nt wokół wariantu dla k z `delta_k`, (b) częstości k-merów w całym
oknie REF dla k z `comp_k` (TECHNICAL §11.2). Dla wartości domyślnych MUST to być 5 440 + 340 =
5 780 kolumn. Każda kolumna MUST mieć nazwę.

#### Scenario: Liczba kolumn

- **WHEN** parametry z configu (`local_flank` 10, `delta_k` 3–6, `comp_k` 1–4)
- **THEN** macierz ma 5 780 kolumn

#### Scenario: Zgodność z naiwną implementacją

- **WHEN** losowe okna policzono funkcją systemu i niezależną naiwną implementacją na napisach
- **THEN** wyniki są identyczne

#### Scenario: Własności Δ

- **WHEN** policzono Δ dla dowolnego wariantu
- **THEN** dla każdego k suma Δ = 0, a niezerowe są tylko k-mery, które w ALT albo REF obejmują
  pozycję wariantu

#### Scenario: Częstości składu

- **WHEN** policzono skład okna
- **THEN** dla każdego k częstości w wierszu sumują się do 1

### Requirement: Zapis cech baseline'ów

Skrypt MUST policzyć cechy obu baseline'ów dla `S_main` i `T` i zapisać je w
`features/baseline_trinuc/` i `features/baseline_kmer/` razem z identyfikatorami wariantów w
kolejności wierszy oraz `meta.json` (config, git commit, liczba i nazwy cech). Skrypt MUST NOT
czytać niczego z `data/sealed/`.

#### Scenario: Kolejność wierszy

- **WHEN** cechy zapisano
- **THEN** plik identyfikatorów jest równy kolumnie `variation_id` odpowiedniej tabeli, element po
  elemencie
