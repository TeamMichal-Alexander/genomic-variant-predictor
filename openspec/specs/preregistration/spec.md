# preregistration Specification

## Purpose
Zapis planu oceny na zbiorze T (historyczne VUS) przed powstaniem jakichkolwiek predykcji dla T:
co jest metodą główną, z czym jest porównywana, które hipotezy są sprawdzane i jakimi testami.

## Requirements

### Requirement: Plik prerejestracji

System MUST zapisać `results/prereg.json` z metodą główną, komparatorami, metryką główną
i dodatkowymi, hipotezami, analizami opisowymi i analizami wrażliwości, znanymi ograniczeniami,
odstępstwami od TECHNICAL, commitem i datą oraz czytelną wersję `results/prereg.md` o tej samej
treści.

#### Scenario: Komplet pól

- **WHEN** plik zostaje zbudowany z domyślnej konfiguracji
- **THEN** zawiera wszystkie pola z TECHNICAL §13.3 oraz listy hipotez, analiz opisowych, ograniczeń i odstępstw

#### Scenario: Zgodność wersji czytelnej

- **WHEN** powstają oba pliki
- **THEN** każda hipoteza i każdy komparator z pliku JSON występuje w pliku `prereg.md` pod tym samym identyfikatorem

### Requirement: Parametry wyłącznie z wyników S_main

System MUST wyprowadzać warstwę, pooling i C każdej metody z zapisanych wyników walidacji
krzyżowej na `S_main` jedną regułą: warstwa z reguły D3, C = najczęstsza wartość z foldów
i seedów, przy remisie mniejsza. System MUST NOT czytać niczego, co dotyczy etykiet T.

#### Scenario: Zgodność z regułą warstwy

- **WHEN** plik jest budowany
- **THEN** warstwa, pooling i C metody głównej są równe wartościom w `results/probe/layer_selection.json`

#### Scenario: Remis w wyborze C

- **WHEN** dwie wartości C występują w foldach równie często
- **THEN** wybierana jest mniejsza

#### Scenario: Źródło spoza S_main

- **WHEN** konfiguracja wskazuje plik źródłowy z katalogu wyników testu czasowego
- **THEN** budowa kończy się błędem

### Requirement: Zamknięta lista hipotez

System MUST zapisać każdą hipotezę z identyfikatorem, treścią, rolą (potwierdzająca albo wtórna),
kierunkiem, komparatorem, testem i poziomem istotności. Hipotezy wtórne MUST mieć wspólną korektę
Holma liczoną po całej ich rodzinie.

#### Scenario: Niepełna hipoteza

- **WHEN** hipotezie w konfiguracji brakuje kierunku, komparatora albo testu
- **THEN** budowa kończy się błędem z nazwą hipotezy i brakującego pola

#### Scenario: Powtórzony identyfikator

- **WHEN** dwie hipotezy mają ten sam identyfikator
- **THEN** budowa kończy się błędem

#### Scenario: Metoda bez parametrów

- **WHEN** hipoteza odwołuje się do metody, której nie ma na liście metod z parametrami
- **THEN** budowa kończy się błędem

### Requirement: Metoda główna zgodna z TECHNICAL

System MUST zapisać jako metodę główną średnią wyników trzech sond `pre_s0…s2` na Δ z poolingiem
`down`, a odczyt bezwzględny wyłącznie jako metodę hipotezy wtórnej.

#### Scenario: Próba podmiany metody głównej

- **WHEN** konfiguracja podaje jako metodę główną coś innego niż sonda Δ `down` na modelach `pre`
- **THEN** budowa kończy się błędem

### Requirement: Dowód pochodzenia

System MUST zapisać w pliku sumy SHA-256 wszystkich plików wyników `S_main`, z których
wyprowadzono parametry, oraz commit repozytorium i datę.

#### Scenario: Zmiana pliku źródłowego

- **WHEN** plik źródłowy zmieni się po zapisaniu prerejestracji
- **THEN** kontrola zgodności zgłasza, który plik ma inną sumę

### Requirement: Ochrona przed nadpisaniem

System MUST odmówić zapisu, gdy `results/prereg.json` już istnieje, i nie zmieniać istniejącego
pliku.

#### Scenario: Ponowne uruchomienie

- **WHEN** skrypt jest uruchamiany, a plik prerejestracji istnieje
- **THEN** skrypt kończy się komunikatem o istniejącym pliku, a jego zawartość pozostaje bez zmian

#### Scenario: Podgląd bez zapisu

- **WHEN** skrypt jest uruchamiany w trybie podglądu
- **THEN** wypisuje treść planu i nie tworzy ani nie zmienia żadnego pliku w `results/`

### Requirement: Jawne ograniczenia i odstępstwa

System MUST zapisać w pliku znane ograniczenia danych i metody oraz każde odstępstwo od TECHNICAL
z datą i powodem, w tym status eksploracyjny wyników, na których oparto hipotezy wtórne.

#### Scenario: Domieszka w danych

- **WHEN** plik jest budowany
- **THEN** lista ograniczeń zawiera wpis o wariantach kodonu start i nonsense w `S_main` z ich licznością
