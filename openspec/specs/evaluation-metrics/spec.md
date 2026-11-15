# evaluation-metrics Specification

## Purpose
Statystyka ewaluacji wariantów (TECHNICAL §14, `metrics.py`): metryki klasyfikacji z licznościami, przedziały ufności z bootstrapu po genach (wspólne próby dla CI i porównań), sparowane porównanie metod (H1, H2), test permutacyjny (H3) i agregacja seedów — jedno źródło wszystkich liczb w sprawozdaniu.

## Requirements

### Requirement: Metryki klasyfikacji z licznościami

Dla etykiet (0 = łagodny, 1 = chorobotwórczy), wyników (wyższy = bardziej chorobotwórczy) i genów
system MUST zwracać ROC-AUC i PR-AUC oraz liczności: liczbę wariantów, liczbę genów, liczbę B i
liczbę P (TECHNICAL §14.1, §14.6). Jeśli podano decyzje 0/1, system MUST dodatkowo zwracać
macro-F1, zrównoważoną dokładność i macierz pomyłek; bez decyzji te pola MUST pozostać puste
(nie liczone z domyślnego progu). Wejście z jedną klasą albo o niezgodnych długościach MUST
dawać `ValueError`.

#### Scenario: Idealny klasyfikator

- **WHEN** wyniki porządkują wszystkie P powyżej wszystkich B
- **THEN** ROC-AUC = 1, PR-AUC = 1

#### Scenario: Liczności

- **WHEN** podano 10 wariantów z 4 genów, 7 B i 3 P
- **THEN** wynik zawiera `n = 10`, `n_genes = 4`, `n_B = 7`, `n_P = 3`

#### Scenario: Brak decyzji

- **WHEN** nie podano decyzji 0/1
- **THEN** macro-F1, zrównoważona dokładność i macierz pomyłek są puste, a AUC jest policzone

#### Scenario: Jedna klasa

- **WHEN** wszystkie etykiety są równe 0
- **THEN** system zgłasza `ValueError`

### Requirement: Przedział ufności z bootstrapu po genach

System MUST liczyć 95% przedział ufności ROC-AUC, losując **geny** ze zwracaniem (`n_boot`
powtórzeń) i biorąc wszystkie warianty wylosowanych genów, z krotnością równą liczbie
wylosowań danego genu (§14.2). Granice MUST być percentylami 2,5 i 97,5 AUC z ważnych powtórzeń.
Domyślne `n_boot` i ziarno MUST pochodzić z `stats.n_boot` i `stats.boot_seed`.

#### Scenario: Idealny klasyfikator

- **WHEN** AUC całego zbioru = 1
- **THEN** CI = [1, 1]

#### Scenario: Wyniki losowe

- **WHEN** wyniki są losowe i niezależne od etykiet (≥ 200 genów, ≥ 1 000 wariantów)
- **THEN** CI zawiera 0,5

#### Scenario: Losowane są geny, nie warianty

- **WHEN** zbiór ma kilka dużych genów o skrajnie różnych AUC
- **THEN** CI jest szerszy niż CI z bootstrapu po pojedynczych wariantach dla tych samych danych

### Requirement: Powtórzenia bootstrapu z jedną klasą

Powtórzenie bootstrapu, w którym jest tylko jedna klasa, MUST być pominięte. Wynik MUST zawierać
liczbę ważnych i pominiętych powtórzeń, a przy ponad 5% pominiętych system MUST wydać
ostrzeżenie.

#### Scenario: Powtórzenia z jedną klasą

- **WHEN** zbiór ma tak mało genów z P, że część prób nie zawiera żadnego P
- **THEN** te powtórzenia są pominięte, `n_valid + n_skipped = n_boot`, a przy > 5% pominiętych
  pojawia się ostrzeżenie

### Requirement: Sparowane porównanie dwóch metod

Dla dwóch wyników na tych samych wariantach system MUST w każdym powtórzeniu używać tych samych
wylosowanych genów dla obu metod i zwracać średnią ΔAUC (A − B), jej 95% CI oraz
p = min(1, 2 × min(udział ΔAUC ≤ 0, udział ΔAUC ≥ 0)) (§14.3). Wynik MUST zawierać też
rozdzielczość p równą 1 / liczba ważnych powtórzeń, do raportowania „p < …”, gdy p = 0.

#### Scenario: Metoda porównana z samą sobą

- **WHEN** wynik A = wynik B
- **THEN** średnia ΔAUC = 0, CI = [0, 0], p = 1

#### Scenario: Wyraźnie lepsza metoda

- **WHEN** A jest idealna, a B losowa (≥ 200 genów)
- **THEN** CI ΔAUC leży w całości powyżej 0, p = 0, a rozdzielczość p = 1 / n_valid

#### Scenario: Spójność z pojedynczymi CI

- **WHEN** CI dla A, CI dla B i porównanie A vs B liczone są z tym samym ziarnem i `n_boot`
- **THEN** ΔAUC w każdym powtórzeniu porównania = AUC_A − AUC_B z tego samego powtórzenia
  bootstrapu pojedynczego (te same próby genów)

### Requirement: Test permutacyjny

System MUST liczyć AUC na prawdziwych etykietach i na `n_perm` losowych permutacjach etykiet,
zwracając p = (1 + liczba permutacji z AUC ≥ AUC obserwowanego) / (1 + n_perm) (§14.5). Domyślne
`n_perm` MUST pochodzić z `stats.n_perm`.

#### Scenario: Silny sygnał

- **WHEN** wyniki idealnie rozdzielają klasy (≥ 1 000 wariantów), `n_perm = 1000`
- **THEN** p = 1 / 1001

#### Scenario: Brak sygnału

- **WHEN** wyniki są niezależne od etykiet
- **THEN** p > 0,05

#### Scenario: p nigdy nie jest zerem

- **WHEN** dowolne dane i dowolne `n_perm`
- **THEN** 0 < p ≤ 1

### Requirement: Powtarzalność

Każda procedura losowa (bootstrap, porównanie sparowane, permutacje) MUST być w pełni
deterministyczna dla danego ziarna: te same dane i to samo ziarno MUST dawać identyczne wyniki,
niezależnie od kolejności wywołań innych funkcji i od globalnego stanu generatorów losowych.

#### Scenario: Dwa wywołania

- **WHEN** bootstrap wywołano dwukrotnie z tym samym ziarnem
- **THEN** CI są identyczne co do bitu

#### Scenario: Niezależność od stanu globalnego

- **WHEN** między wywołaniami zmieniono globalne ziarno NumPy i PyTorch
- **THEN** wynik się nie zmienia

#### Scenario: Inne ziarno

- **WHEN** ziarno jest inne
- **THEN** próby genów są inne (CI może się różnić)

### Requirement: Agregacja seedów

Dla wyników z kilku seedów system MUST zwracać średnią, odchylenie standardowe z próby
(`ddof = 1`) i liczbę seedów (§14.6).

#### Scenario: Trzy seedy

- **WHEN** AUC trzech seedów = 0,70; 0,72; 0,74
- **THEN** średnia = 0,72, odchylenie = 0,02, n = 3

### Requirement: Wydajność

Bootstrap po genach z 1 000 powtórzeń na zbiorze wielkości `S_main` (≈ 37 000 wariantów,
≈ 6 500 genów) MUST zakończyć się w czasie poniżej 30 s na CPU MacBooka M1.

#### Scenario: Rozmiar S_main

- **WHEN** syntetyczne dane 37 000 wariantów / 6 500 genów, `n_boot = 1000`
- **THEN** czas < 30 s (test oznaczony `slow`)

### Requirement: Wspólny sparowany bootstrap dla wielu par

Dla K par wyników (A_k, B_k) na tych samych wariantach system MUST w każdym powtórzeniu używać tych
samych wylosowanych genów dla wszystkich par i zwracać Δ = średnia_k [AUC(A_k) − AUC(B_k)] z CI 95%,
p jak w porównaniu sparowanym oraz Δ_k każdej pary z tych samych prób. Dla K = 1 wynik MUST być
identyczny z porównaniem sparowanym jednej pary.

#### Scenario: Jedna para

- **WHEN** K = 1
- **THEN** Δ, CI i p są identyczne jak w porównaniu sparowanym tej pary z tym samym ziarnem

#### Scenario: Średnia par

- **WHEN** K = 3
- **THEN** Δ w każdym powtórzeniu = średnia trzech Δ_k z tego samego powtórzenia

### Requirement: Jednoczesny przedział ufności

Dla macierzy Δ z bootstrapu (powtórzenia × L porównań) system MUST zwracać jednoczesne CI 95% oparte
na rozkładzie maksimum standaryzowanych odchyleń oraz p skorygowane tą samą statystyką.

#### Scenario: Pokrycie

- **WHEN** L = 6 niezależnych Δ o prawdziwej wartości 0 (symulacja, wiele powtórzeń)
- **THEN** odsetek symulacji, w których którykolwiek jednoczesny CI nie zawiera 0, wynosi ≈ 5%
  (tolerancja ±3 pp)

### Requirement: Klasyfikacja efektu wg progów

System MUST przypisywać etykietę efektu na podstawie Δ, granic CI, zgodności seedów i marginesu
(domyślnie 0,02): „praktycznie istotne”, „istotne, ale małe”, „≈”, „nierozstrzygnięte”, a dla CI < 0
symetrycznie „praktycznie istotne (ujemne)”, „istotne, ale małe (ujemne)”.

#### Scenario: Kierunek ujemny

- **WHEN** Δ = −0,03, CI = [−0,05; −0,01]
- **THEN** etykieta „praktycznie istotne (ujemne)”

#### Scenario: Seedy niezgodne

- **WHEN** CI > 0 i Δ ≥ 0,02, ale nie wszystkie Δ_k mają ten sam znak
- **THEN** etykieta „nierozstrzygnięte”
