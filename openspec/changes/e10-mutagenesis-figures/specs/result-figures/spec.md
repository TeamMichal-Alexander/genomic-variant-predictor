## ADDED Requirements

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
