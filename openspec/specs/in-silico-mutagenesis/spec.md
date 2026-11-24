# in-silico-mutagenesis Specification

## Purpose
Opisowa analiza wrażliwości sondy głównej na zamiany pojedynczych liter wokół wariantu dla
niewielkiej, mechanicznie wybranej próbki wariantów T, z kontrolą na modelu o losowych wagach.

## Requirements

### Requirement: Wybór wariantów według zapisanej reguły

System MUST wybrać po równej liczbie wariantów T z każdej kategorii trafności metody głównej
(TP, TN, FP, FN) losowo z ustalonym ziarnem, najwyżej jeden wariant na gen, i zapisać listę
z kategorią, wynikiem i etykietą. Wybór MUST być wykonywany wyłącznie przez skrypt uprawniony do
odczytu etykiet, po tych samych kontrolach co ewaluacja.

#### Scenario: Powtarzalność wyboru

- **WHEN** wybór zostanie wykonany dwa razy z tym samym ziarnem
- **THEN** obie listy są identyczne

#### Scenario: Jeden wariant na gen

- **WHEN** lista jest gotowa
- **THEN** żaden gen nie występuje na niej więcej niż raz, a każda kategoria ma zadaną liczbę wariantów

#### Scenario: Za mało wariantów w kategorii

- **WHEN** kategoria ma mniej wariantów niż wymagana liczba
- **THEN** wybór kończy się błędem z nazwą kategorii

#### Scenario: Istniejąca lista

- **WHEN** lista wybranych wariantów już istnieje
- **THEN** ponowne uruchomienie jej nie zmienia

### Requirement: Mapy wrażliwości

System MUST dla każdego wybranego wariantu i każdej pozycji w zadanym zakresie wokół wariantu
(bez pozycji wariantu) wprowadzić każdą z trzech pozostałych liter jednocześnie w oknie REF i ALT
oraz podać zmianę wyniku sondy głównej względem wyniku bez zamiany.

#### Scenario: Rozmiar mapy

- **WHEN** zakres to 50 pozycji w każdą stronę
- **THEN** mapa wariantu ma 100 pozycji i 3 zamiany na pozycję

#### Scenario: Zamiana na literę już obecną

- **WHEN** rozważana jest litera równa literze referencyjnej w danej pozycji
- **THEN** taka zamiana nie jest wykonywana

#### Scenario: Bez uczenia

- **WHEN** liczony jest wynik sondy
- **THEN** używane są zapisane współczynniki sond końcowych, a żadna sonda nie jest uczona

### Requirement: Zgodność wyniku bazowego

System MUST sprawdzić, że wynik sondy głównej bez zamiany, policzony na nowo, jest równy
wynikowi tego wariantu w pliku predykcji w granicach zadanej tolerancji.

#### Scenario: Rozbieżność

- **WHEN** wynik bazowy różni się od wyniku z pliku predykcji o więcej niż tolerancja
- **THEN** uruchomienie kończy się błędem z identyfikatorem wariantu

### Requirement: Kontrola na modelu losowym

System MUST policzyć te same mapy dla sond na modelach o losowych wagach z tej samej warstwy
i podać oba zestawy obok siebie.

#### Scenario: Komplet kontroli

- **WHEN** mapy są zapisane
- **THEN** dla każdego wariantu istnieje mapa modelu po pretrainingu i mapa modelu losowego o tym samym kształcie

### Requirement: Podsumowanie w skali wyników

System MUST podać największą bezwzględną zmianę wyniku w funkcji odległości od wariantu, osobno
dla lewej i prawej strony i dla obu grup modeli, oraz odnieść zmiany do rozrzutu wyników metody
głównej na T. Wynik MUST być oznaczony jako opisowy, bez reguły decyzyjnej.

#### Scenario: Skala odniesienia

- **WHEN** podsumowanie jest zapisane
- **THEN** zawiera odchylenie standardowe wyników metody głównej na T i udział zamian o zmianie większej od niego

#### Scenario: Status opisowy

- **WHEN** podsumowanie jest zapisane
- **THEN** nie zawiera werdyktów ani wartości p
