# variant-probing Specification

## Purpose
Protokół sondowania wariantów (TECHNICAL §12, `probe.py`): regresja logistyczna ze zrównoważonymi wagami klas, predykcje out-of-fold po foldach rozłącznych genowo, zagnieżdżony wybór C po genach wyłącznie na foldach treningowych, obsługa macierzy rzadkich, podsumowanie z CI i zabezpieczenia przed przeciekiem — wspólne dla warstw modeli i baseline'ów.

## Requirements

### Requirement: Predykcje out-of-fold po genach

Dla macierzy cech, etykiet, genów i numerów foldów system MUST dla każdego foldu k trenować sondę
wyłącznie na wariantach z foldów ≠ k i przewidywać warianty foldu k, tak aby każdy wariant miał
dokładnie jedną predykcję OOF (TECHNICAL §12). Wynik MUST zawierać, w kolejności wejścia:
identyfikator wariantu, gen, etykietę, fold, wynik (prawdopodobieństwo P) i decyzję 0/1.

#### Scenario: Pokrycie

- **WHEN** sonda działa na 5 foldach
- **THEN** każdy wariant ma dokładnie jedną predykcję, z modelu swojego foldu, a kolejność wierszy
  = kolejność wejścia

#### Scenario: Odzyskanie sygnału

- **WHEN** jedna z cech jest silnie związana z etykietą (syntetycznie)
- **THEN** AUC z predykcji OOF > 0,9

#### Scenario: Brak sygnału

- **WHEN** cechy są niezależne od etykiet
- **THEN** przedział ufności AUC zawiera 0,5

### Requirement: Brak przecieku z foldu testowego

Model przewidujący fold k MUST być niezależny od etykiet i cech wariantów foldu k: dotyczy to
wyboru C, skalowania cech i treningu.

#### Scenario: Zmiana etykiet foldu testowego

- **WHEN** etykiety wariantów foldu k zostaną losowo przemieszane, a reszta danych bez zmian
- **THEN** predykcje dla foldu k i C wybrane dla foldu k są identyczne jak przed zmianą

#### Scenario: Zmiana cech foldu testowego nie zmienia modelu

- **WHEN** cechy wariantów foldu k zostaną zmienione
- **THEN** C wybrane dla foldu k jest identyczne jak przed zmianą

### Requirement: Model sondy

Sonda MUST być standaryzacją cech, po której następuje regresja logistyczna ze zrównoważonymi
wagami klas i `max_iter` z configu. Dla macierzy rzadkiej standaryzacja MUST nie odejmować
średniej. Decyzja 0/1 MUST być decyzją modelu (próg 0,5 przy zrównoważonych wagach).

#### Scenario: Macierz rzadka

- **WHEN** cechy podano jako macierz rzadką
- **THEN** sonda działa bez zamiany na macierz gęstą i daje te same predykcje co dla tej samej
  macierzy gęstej przetwarzanej bez odejmowania średniej

#### Scenario: Decyzja zgodna z wynikiem

- **WHEN** sonda zwróciła wyniki i decyzje
- **THEN** decyzja = 1 dokładnie wtedy, gdy wynik > 0,5 (z dokładnością do remisu na 0,5)

### Requirement: Zagnieżdżony wybór C po genach

Gdy C nie podano, system MUST dla każdego foldu wybrać C z `probe.C_grid` na podstawie średniego
ROC-AUC z wewnętrznej walidacji krzyżowej z `probe.inner_folds` grupami genów, przeprowadzonej
tylko na foldach treningowych; przy remisie MUST wybrać mniejsze C. Gdy C podano, MUST użyć go
we wszystkich foldach bez wewnętrznej walidacji. Wybrane C MUST być w podsumowaniu.

#### Scenario: Stałe C

- **WHEN** podano C = 0,01
- **THEN** każdy fold ma w podsumowaniu C = 0,01

#### Scenario: Wybór z siatki

- **WHEN** C nie podano
- **THEN** każde wybrane C należy do `probe.C_grid`

### Requirement: Podsumowanie sondy

System MUST zwracać podsumowanie: ROC-AUC z połączonych predykcji OOF z 95% CI z bootstrapu po
genach, PR-AUC, macro-F1, zrównoważoną dokładność, macierz pomyłek, liczności (warianty, geny,
B, P), C i ROC-AUC dla każdego foldu oraz liczbę ostrzeżeń o braku zbieżności.

#### Scenario: Komplet pól

- **WHEN** sonda zakończyła działanie
- **THEN** podsumowanie zawiera wszystkie powyższe pola, a AUC i CI są zgodne z bootstrapem po
  genach liczonym na tabeli OOF z tym samym ziarnem

### Requirement: Walidacja wejścia

System MUST zgłosić `ValueError` przed jakimkolwiek treningiem, gdy: ten sam gen występuje w
więcej niż jednym foldzie; cechy zawierają NaN lub nieskończoność; długości wejść się nie zgadzają;
któryś fold nie zawiera obu klas.

#### Scenario: Gen w dwóch foldach

- **WHEN** jeden gen ma warianty w foldach 0 i 1
- **THEN** `ValueError` z nazwą genu

#### Scenario: NaN w cechach

- **WHEN** macierz cech zawiera NaN
- **THEN** `ValueError`

### Requirement: Powtarzalność

Te same dane i ten sam config MUST dawać identyczne predykcje, wybrane C i podsumowanie,
niezależnie od globalnego stanu generatorów losowych.

#### Scenario: Dwa uruchomienia

- **WHEN** sondę uruchomiono dwukrotnie, a między uruchomieniami zmieniono globalne ziarna
- **THEN** tabele OOF i podsumowania są identyczne
