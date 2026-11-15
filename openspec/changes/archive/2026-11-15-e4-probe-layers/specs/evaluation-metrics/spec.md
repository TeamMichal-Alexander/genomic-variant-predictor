## ADDED Requirements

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
