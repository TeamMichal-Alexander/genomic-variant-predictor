## ADDED Requirements

### Requirement: Flaga C na krawędzi siatki

Podsumowanie sondy i wiersz `summary.csv` MUST zawierać liczbę foldów, w których wybrane C jest równe
najmniejszej albo największej wartości siatki.

#### Scenario: Krawędź

- **WHEN** C w foldach = [1e-6, 1e-6, 1e-3, 1e-3, 1], siatka [1e-6 … 1]
- **THEN** liczba foldów na krawędzi = 3

### Requirement: Wszystkie kombinacje jednym poleceniem

System MUST umożliwiać uruchomienie sond dla wszystkich modeli (`pre_s0..s2`, `rand_s0..s2`), warstw
0–6 i poolingów `down`, `site` oraz obu baseline'ów jednym poleceniem, z pominięciem kombinacji, dla
których istnieje już wynik z bieżącą siatką C (chyba że wymuszono ponowne liczenie).

#### Scenario: Ponowne uruchomienie

- **WHEN** polecenie uruchomiono drugi raz bez wymuszenia
- **THEN** żadna sonda nie jest liczona ponownie, a analiza korzysta z istniejących wyników
