# bidirectional-variant-features Specification

## Purpose
Rozszerzony odczyt reprezentacji wariantu z modelu DNA (pozycje za wariantem, przebieg po nici
komplementarnej, dwukierunkowy LLR) i sondy na z góry zarejestrowanych połączeniach tych bloków.

## Requirements

### Requirement: Cechy pozycji za wariantem

System MUST dla każdej pary REF/ALT `S_main` zapisać Δ = h_ALT − h_REF na pozycjach wariant + 1,
+ 2 i + 3 z przebiegu do przodu, dla jednej warstwy na model wziętej z reguły warstwy D3. Dla wag
modelu bez zmian Δ w pozycji wariantu MUST być równe istniejącym cechom `site` tej warstwy.

#### Scenario: Zgodność z istniejącą ekstrakcją

- **WHEN** liczone są nowe cechy dla checkpointu, którego cechy `site` już istnieją
- **THEN** Δ w pozycji wariantu z nowego przebiegu jest równe zapisanym `site` (tolerancja float16)

#### Scenario: Kolejność wariantów

- **WHEN** zapisano cechy
- **THEN** obok cech zapisano identyfikatory wariantów w kolejności `S_main`

### Requirement: Przebieg po nici komplementarnej

System MUST dla każdej pary liczyć przebieg na odwrotnym komplemencie okien REF i ALT (wariant na
indeksie okno − 1 − 256) i zapisać Δ `site` i `down` tej samej warstwy oraz LLR w pozycji wariantu.
Kontrola przyczynowości (|Δ| przed wariantem ≤ progu z ekstrakcji) MUST obowiązywać także tu.

#### Scenario: Komplement odwracalny

- **WHEN** okno przekształcono odwrotnym komplementem dwukrotnie
- **THEN** wynik jest identyczny z oknem wejściowym, a litera wariantu po jednym przekształceniu stoi na indeksie 255 jako komplement

#### Scenario: Przyczynowość w RC

- **WHEN** liczony jest przebieg RC
- **THEN** stany przed indeksem wariantu RC są identyczne dla REF i ALT

### Requirement: Rejestr prób sond

System MUST uruchamiać sondy wyłącznie dla zestawów bloków zapisanych w konfiguracji (rejestr Z1–Z4)
i dla każdego z 6 modeli, protokołem sondy bez zmian (te same foldy genowe, siatka C, wybór C).
Zestaw spoza rejestru MUST powodować błąd.

#### Scenario: Zestaw spoza rejestru

- **WHEN** zażądano sondy dla nazwy zestawu, której nie ma w konfiguracji
- **THEN** system kończy się błędem z nazwą zestawu

#### Scenario: Wymiar zestawu

- **WHEN** budowana jest macierz zestawu Z4 dla modelu
- **THEN** ma 36 893 wierszy i liczbę kolumn równą sumie wymiarów bloków (7 × 256)

### Requirement: Analiza prób

System MUST dla każdej próby podać średnie AUC `pre` i `rand` (3 seedy) z CI z bootstrapu po genach
oraz na wspólnych próbach: próba − sonda `down` (z korektą Holma po próbach), próba − trinukleotyd,
`pre` − `rand`; każdą różnicę z etykietą efektu wg istniejących progów, a także AUC wewnątrz klas
trinukleotydu × fold.

#### Scenario: Komplet porównań

- **WHEN** analiza zakończona dla 4 prób
- **THEN** wynik zawiera dla każdej próby trzy różnice z CI i etykietą oraz p skorygowane metodą Holma dla porównania z sondą `down`

### Requirement: Diagnostyka źródła sygnału trinukleotydu i LLR

System MUST policzyć AUC OOF (częstość klasy P z foldów treningowych) dla klas: flaga CpG,
tranzycja/transwersja, 12 typów zamiany i 192 klasy trinukleotydu, oraz AUC dwukierunkowego LLR
(przód + RC) ogółem i wewnątrz klas trinukleotydu × fold. Wyniki MUST być oznaczone jako diagnostyka,
nie próba.

#### Scenario: Częstość klasy bez przecieku

- **WHEN** liczona jest ocena wariantu z foldu k
- **THEN** używa wyłącznie etykiet wariantów z foldów różnych od k

### Requirement: Zapis wyników i brak dostępu do T

System MUST zapisać OOF prób, `stage0.json` (analiza, diagnostyka, reguła przejścia i jej wynik),
`meta.json` i tabelę T5. System MUST NOT czytać ani liczyć niczego dla zbioru T.

#### Scenario: Pliki wyników

- **WHEN** uruchomienie zakończone
- **THEN** istnieją OOF dla każdej pary (próba, model) z 36 893 wierszami, `stage0.json`, `meta.json` i `results/tables/T5_stage0.csv`
