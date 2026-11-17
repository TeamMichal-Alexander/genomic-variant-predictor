## Purpose

Materiał teoretyczny projektu dla zespołu i jury: jedna samodzielna strona, która od poziomu ucznia bez
przygotowania prowadzi do zrozumienia metody i wyników Wyroczni DNA, zgodna z liczbami w `results/`.

## ADDED Requirements

### Requirement: Zakres rozdziałów

Strona `docs/teoria.html` MUST zawierać rozdziały w kolejności: biologia DNA, genetyka kliniczna,
prawdopodobieństwo i logarytmy, uczenie maszynowe, metryki, modele językowe, nasza metoda,
statystyka wnioskowania, uczciwość badania, nasze wyniki, słowniczek, pytania jury. Każdy rozdział
MUST mieć stały identyfikator kotwicy i pozycję w spisie treści.

#### Scenario: Komplet rozdziałów

- **WHEN** test parsuje stronę
- **THEN** znajduje 12 rozdziałów o ustalonych identyfikatorach w ustalonej kolejności, a każdy ma
  odnośnik w spisie treści

### Requirement: Poziom wejścia i powiązanie z projektem

Każdy rozdział merytoryczny (1–10) MUST zaczynać się blokiem intuicji bez wzorów i żargonu (poziom
ucznia 11 klasy bez rozszerzeń) i kończyć blokiem „Jak to jest u nas”, który wskazuje miejsce w
projekcie (sekcja TECHNICAL, moduł lub plik wyników). Każdy termin MUST być wyjaśniony przy pierwszym
użyciu albo linkować do słowniczka.

#### Scenario: Struktura rozdziału

- **WHEN** test sprawdza rozdziały 1–10
- **THEN** każdy ma na początku blok intuicji, a na końcu blok „Jak to jest u nas” z co najmniej
  jednym odwołaniem do TECHNICAL, `src/` albo `results/`

### Requirement: Strona samodzielna

Strona MUST działać offline jako jeden plik: bez zewnętrznych skryptów, arkuszy stylów, czcionek i
obrazów (dozwolone są tylko zwykłe odnośniki do źródeł). Cała treść MUST być widoczna bez JavaScriptu;
demonstracje interaktywne są dodatkiem i każda MUST mieć statyczny opis tego, co pokazuje.

#### Scenario: Brak zasobów zewnętrznych

- **WHEN** test szuka `<script src>`, `<link rel="stylesheet">`, `<img src>` i `url(` z adresem
  `http(s)://`
- **THEN** nie znajduje żadnego

#### Scenario: Demonstracja bez JS

- **WHEN** strona jest otwarta z wyłączonym JavaScriptem
- **THEN** przy każdej demonstracji widoczny jest jej statyczny opis z przykładowymi wartościami

### Requirement: Zgodność liczb z wynikami

Każda liczba z wyników projektu podana na stronie MUST być oznaczona źródłem (plik JSON/CSV w
`results/` i klucz) i test MUST porównać ją z plikiem z dokładnością do pokazanego zaokrąglenia. Liczby
spoza `results/` (np. strata z `checkpoints/README.md`) MUST wskazywać commitowany dokument, w którym
test znajduje pokazany tekst. Liczby z ilustracji (przykłady szkolne) nie są oznaczane.

#### Scenario: Liczba zgodna

- **WHEN** strona podaje AUC `pre` na wybranej warstwie jako 0,558 ze źródłem `results/probe/layer_selection.json` (klucz `pre.mean_auc`)
- **THEN** test odczytuje tę wartość z pliku i potwierdza zgodność po zaokrągleniu do 3 miejsc

#### Scenario: Wynik się zmienił

- **WHEN** wartość w pliku źródłowym różni się od liczby na stronie po zaokrągleniu
- **THEN** test kończy się błędem wskazującym liczbę i źródło

#### Scenario: Liczba z dokumentu

- **WHEN** strona podaje stratę walidacyjną 1,1531 ze źródłem `checkpoints/README.md`
- **THEN** test potwierdza, że tekst „1,1531” występuje w tym pliku

### Requirement: Brak wyników testu czasowego

Strona MUST NOT zawierać żadnych etykiet ani wyników zbioru T (metryk, liczności klas T z 2026 roku)
ani liczb ze źródeł w `results/timetest/`, dopóki zespół tego nie zleci osobną zmianą po tagu
`predictions-sealed`. Opis procedury plomby i prerejestracji jest dozwolony.

#### Scenario: Źródła liczb

- **WHEN** test zbiera źródła wszystkich oznaczonych liczb
- **THEN** żadne nie wskazuje na `results/timetest/`

### Requirement: Słowniczek

Słowniczek MUST zawierać wszystkie terminy z tabeli TECHNICAL §19 oraz terminy wprowadzone na stronie
(m.in. AUC, CI, seed, warstwa, osadzenie, uwaga, prior genu), każdy z definicją w 1–2 zdaniach i
odnośnikiem do rozdziału, w którym jest omówiony.

#### Scenario: Pokrycie TECHNICAL §19

- **WHEN** test odczytuje terminy z tabeli TECHNICAL §19
- **THEN** każdy z nich występuje w słowniczku strony

### Requirement: Pytania jury

Strona MUST zawierać rozdział z co najmniej 15 pytaniami, które może zadać jury (np. „Dlaczego nie
trafność?”, „Skąd wiecie, że nie ma przecieku?”, „Co znaczy wynik ujemny?”), z odpowiedziami w 2–5
zdaniach i odnośnikiem do rozdziału z teorią.

#### Scenario: Liczba pytań

- **WHEN** test liczy pytania w rozdziale „Pytania jury”
- **THEN** jest ich co najmniej 15 i każde ma odnośnik do rozdziału
