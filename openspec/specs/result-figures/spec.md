# result-figures Specification

## Purpose
Wykresy i tabele wyników (TECHNICAL §16, `plots.py`): F1 „AUC vs warstwa” dla `pre`/`rand` z baseline'ami i tabela T2 ze wszystkimi uruchomieniami sondy.

## Requirements

### Requirement: Wykres F1 „AUC vs warstwa”

System MUST tworzyć wykres AUC w funkcji warstwy (0–6) z dwoma panelami (`down` — główny, `site` —
oznaczony jako eksploracyjny): dla `pre` i `rand` średnia 3 seedów z pasmem 95% CI i punktami
pojedynczych seedów, poziome linie baseline'ów (trinukleotyd, k-mery, „liczba wariantów genu”, 0,5),
opisy po polsku i liczność (warianty, geny) w podpisie. MUST zapisywać PNG 300 dpi i PDF.

#### Scenario: Pliki

- **WHEN** wykres wygenerowano z danych syntetycznych
- **THEN** istnieją `F1_layers.png` i `F1_layers.pdf`, a PNG ma rozdzielczość 300 dpi

### Requirement: Tabela T2

System MUST zapisywać `results/tables/T2_probe.csv`: wiersz na (źródło cech, pooling, warstwa) z AUC,
CI, PR-AUC, macro-F1, licznościami, C w foldach i flagą krawędzi siatki, posortowany po źródle,
poolingu i warstwie.

#### Scenario: Komplet wierszy

- **WHEN** wykonano wszystkie sondy
- **THEN** T2 ma 6 × 7 × 2 + 2 = 86 wierszy

### Requirement: Wykres F2 krzywe ROC na S_main

System MUST narysować krzywe ROC metody głównej i komparatorów na `S_main` z zapisanych
predykcji z walidacji krzyżowej, z AUC w legendzie i licznością w tytule.

#### Scenario: Zgodność AUC

- **WHEN** wykres jest rysowany
- **THEN** AUC w legendzie są równe wartościom z zapisanego wyniku próby ewaluacji na `S_main`

### Requirement: Wykres F4 macierze pomyłek

System MUST narysować macierze pomyłek metody głównej dla `S_main` i dla T z zapisanych wyników
zbiorczych, z liczbami wariantów i udziałami w wierszach, bez odczytu etykiet T.

#### Scenario: Źródło danych

- **WHEN** wykres jest rysowany
- **THEN** liczby pochodzą z zapisanych plików wyników, a suma każdej macierzy jest równa liczności zbioru

### Requirement: Wykres F5 krzywe uczenia

System MUST narysować stratę treningową i walidacyjną trzech modeli po pretrainingu w funkcji
kroku, z poziomem ln 4, oraz zapisać dane krzywych w `results/`.

#### Scenario: Brak logu treningu

- **WHEN** log treningu któregoś modelu nie istnieje, a zapisane dane krzywych istnieją
- **THEN** wykres jest rysowany z zapisanych danych

### Requirement: Wykres F6 mapy mutagenezy

System MUST narysować dla każdego wybranego wariantu mapę zmian wyniku (pozycja × litera) oraz
wykres zbiorczy zmiany w funkcji odległości dla modelu po pretrainingu i losowego, z oznaczeniem
kategorii wariantu i informacją, że analiza jest opisowa.

#### Scenario: Wspólna skala

- **WHEN** rysowane są mapy modelu po pretrainingu i losowego dla jednego wariantu
- **THEN** obie używają tej samej skali barw
