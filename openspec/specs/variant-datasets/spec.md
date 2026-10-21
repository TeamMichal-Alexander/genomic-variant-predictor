# variant-datasets Specification

## Purpose
Zbiory wariantów (TECHNICAL §6.4): `S_all`, `S_main` rozłączny genowo z `T`, foldy po genach oraz zbiór `T` z zaplombowanymi etykietami 2026.

## Requirements
### Requirement: Zbiór S_all z wydania archiwalnego

System MUST zbudować `S_all` z wariantów wydania archiwalnego (2023), które przeszły F1–F10
i mają klasę `B` albo `P`, z etykietami **z tego wydania** — tyle wiedziano w 2023 roku.
Zapis: `data/processed/S_all.parquet` z kolumnami
`variation_id, chrom, pos, ref, alt, gene, label, stars`.

#### Scenario: Do S_all wchodzą tylko warianty jednoznaczne

- **WHEN** wariant z 2023 ma klasę `VUS`
- **THEN** nie trafia do `S_all`
- **WHEN** wariant z 2023 ma klasę `B` albo `P`
- **THEN** trafia do `S_all` z etykietą odpowiednio `0` albo `1`

### Requirement: Zbiór T — historyczne VUS przeklasyfikowane do 2026

System MUST zbudować `T` z wariantów, które w wydaniu 2023 (po F1–F10) miały klasę `VUS`,
a w wydaniu 2026 mają **ten sam** `variation_id`, **te same** `chrom, pos, ref, alt`
oraz klasę `B` albo `P` z liczbą gwiazdek ≥ `min_stars`. Warianty, które pozostały `VUS`
albo zmieniły współrzędne, MUST być pominięte.

#### Scenario: VUS przeklasyfikowany na patogenny

- **WHEN** wariant ma w 2023 klasę `VUS`, a w 2026 klasę `P` z 2 gwiazdkami, przy tych samych
  `variation_id` i współrzędnych
- **THEN** trafia do `T`

#### Scenario: Wariant nadal niepewny

- **WHEN** wariant ma klasę `VUS` w obu wydaniach
- **THEN** nie trafia do `T`

#### Scenario: Zmienione współrzędne przy tym samym identyfikatorze

- **WHEN** `variation_id` się zgadza, ale `pos` w 2026 jest inne niż w 2023
- **THEN** wariant nie trafia do `T` (nie wolno łączyć rekordów o różnych współrzędnych)

#### Scenario: Zbyt niska wiarygodność nowej klasyfikacji

- **WHEN** wariant jest w 2026 przeklasyfikowany, ale ma 0 gwiazdek
- **THEN** nie trafia do `T`

### Requirement: Plomba na etykietach z 2026 roku

Etykiety 2026 dla zbioru `T` MUST być zapisane wyłącznie do `data/sealed/T_labels_SEALED.parquet`
(kolumny `variation_id, label_2026, stars_2026`), a `data/processed/T_ids.parquet` MUST zawierać
`variation_id, chrom, pos, ref, alt, gene` i **żadnej kolumny z etykietą**. System MUST policzyć
SHA-256 pliku z etykietami i wpisać go do `MANIFEST.json` jako dowód, że plik się nie zmienił.
Skrypt MUST wypisywać na ekran wyłącznie łączną liczność `T` — nigdy podziału na klasy.
Ścieżka `sealed` MUST występować w `src/` i `scripts/` tylko w `02_build_variants.py` (zapis)
i `09_evaluate_timetest.py` (odczyt).

#### Scenario: T_ids nie zawiera etykiet

- **WHEN** powstanie `T_ids.parquet`
- **THEN** jego kolumny to dokładnie `variation_id, chrom, pos, ref, alt, gene`

#### Scenario: Suma kontrolna plomby w manifeście

- **WHEN** skrypt zapisze plik z etykietami
- **THEN** `MANIFEST.json` ma w polu `sealed_labels_sha256` sumę SHA-256 tego pliku

#### Scenario: Wypisywanie liczności T

- **WHEN** skrypt kończy budowę `T`
- **THEN** na wyjściu pojawia się tylko łączna liczba wariantów `T`, bez liczby B i P

### Requirement: Zbiór S_main rozłączny genowo ze zbiorem T

System MUST zbudować `S_main` jako `S_all` pozbawiony **wszystkich** wariantów z genów
występujących w `T` — żaden historyczny VUS ani jego gen nie może trafić do treningu sond.
System MUST raportować, ile wariantów i ile genów odpadło. Jeśli `S_main` ma mniej niż 30%
liczności `S_all`, system MUST wypisać wyraźne ostrzeżenie kierujące do wpisu w dzienniku.

#### Scenario: Wykluczenie całego genu

- **WHEN** gen `BRCA1` występuje w `T`
- **THEN** żaden wariant z genu `BRCA1` nie znajduje się w `S_main`

#### Scenario: Ostrzeżenie o dużej utracie danych

- **WHEN** `S_main` liczy mniej niż 30% `S_all`
- **THEN** system wypisuje ostrzeżenie o konieczności wpisu w dzienniku i analizy wrażliwości

### Requirement: Podział na foldy rozłączne genowo

System MUST przypisać każdemu wariantowi `S_main` kolumnę `fold` o wartościach 0–4,
wyznaczoną przez `StratifiedGroupKFold(n_splits=n_folds, shuffle=True, random_state=fold_seed)`
z grupami równymi `gene`, gdzie `n_folds` i `fold_seed` pochodzą z configu. Żaden gen
MUST NOT występować w więcej niż jednym foldzie. Zapis: `data/processed/S_main.parquet`
z kolumnami `variation_id, chrom, pos, ref, alt, gene, label, stars, fold`.

#### Scenario: Każdy wariant ma fold

- **WHEN** powstanie `S_main.parquet`
- **THEN** kolumna `fold` nie ma wartości brakujących i wszystkie należą do zbioru {0,…,4}

#### Scenario: Gen nie jest rozdzielony między foldy

- **WHEN** wariant genu `X` znajduje się w foldzie `k`
- **THEN** wszystkie warianty genu `X` znajdują się w foldzie `k`

### Requirement: Zapis lejków obu wydań

System MUST zapisać lejek filtrów osobno dla każdego wydania:
`data/processed/funnel_2023.csv` i `data/processed/funnel_2026.csv`, z liczbą rekordów
pozostałych i odrzuconych po każdym kroku F1–F10.

#### Scenario: Lejek pokrywa wszystkie filtry

- **WHEN** powstanie plik lejka
- **THEN** zawiera wiersz dla każdego kroku od wejścia przez F1 do F10

