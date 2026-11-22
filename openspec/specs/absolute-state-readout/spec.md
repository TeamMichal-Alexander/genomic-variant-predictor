# absolute-state-readout Specification

## Purpose
Odczyt bezwzględnych stanów ukrytych okien REF i ALT przy wariancie i sondy na z góry
zarejestrowanych połączeniach tych stanów.

## Requirements

### Requirement: Stany bezwzględne przy wariancie

System MUST dla każdej pary REF/ALT `S_main` zapisać stany ukryte okna REF i okna ALT w pozycjach
wariant − 1, wariant i wariant + 1, dla jednej warstwy na model wziętej z reguły warstwy D3.

#### Scenario: Zgodność z istniejącą ekstrakcją

- **WHEN** liczone są stany dla checkpointu, którego cechy `site` już istnieją
- **THEN** różnica ALT − REF w pozycji wariantu jest równa zapisanym `site` (tolerancja float16), a przy większej różnicy zapis jest przerywany

#### Scenario: Przyczynowość

- **WHEN** liczone są stany w pozycji wariant − 1
- **THEN** stany REF i ALT są tam identyczne w granicach progu ekstrakcji

#### Scenario: Kolejność wariantów

- **WHEN** zapisano stany
- **THEN** obok zapisano identyfikatory wariantów w kolejności `S_main`

### Requirement: Rejestr prób odczytu

System MUST budować macierze cech wyłącznie dla prób z rejestru w konfiguracji (A1–A3) i odrzucać
nazwę spoza rejestru. Każda próba MUST być liczona tym samym protokołem sondy dla wszystkich
modeli `pre` i `rand`.

#### Scenario: Wymiary

- **WHEN** budowana jest próba A3
- **THEN** macierz ma 4 × d_model kolumn w kolejności bloków z konfiguracji

#### Scenario: Próba spoza rejestru

- **WHEN** podano nazwę próby, której nie ma w konfiguracji
- **THEN** system zgłasza błąd

### Requirement: Sondy pomocnicze oddzielone od rejestru

System MUST liczyć sondy pomocnicze (stan sprzed wariantu, połączenie z trinukleotydem, siatka C
rozszerzona) osobno i MUST NOT włączać ich do korekty Holma ani do reguły decyzji.

#### Scenario: Siatka rozszerzona nie zmienia siatki projektu

- **WHEN** liczona jest sonda wrażliwości
- **THEN** używa siatki z sekcji eksperymentu, a `probe.C_grid` i wyniki prób rejestru pozostają bez zmian

### Requirement: Wznawianie sond

System MUST pomijać sondy, których wynik OOF już istnieje dla tej samej konfiguracji.

#### Scenario: Ponowne uruchomienie

- **WHEN** skrypt uruchomiono ponownie po przerwaniu
- **THEN** gotowe sondy nie są liczone drugi raz

### Requirement: Analiza i reguła potwierdzenia

System MUST dla każdej próby policzyć na wspólnych próbach bootstrapu po genach: różnicę względem
trinukleotydu z p korygowanym Holmem po próbach rejestru, różnicę `pre` − `rand`, różnicę względem
sondy `down`, oraz te same różnice dla seedów niewidzianych w eksploracji. System MUST zastosować
regułę z konfiguracji (próg przyrostu, alfa) do próby o najwyższym średnim AUC `pre` i zapisać
wynik wraz z oszacowaniem zawyżenia zwycięzcy.

#### Scenario: Reguła na znanych liczbach

- **WHEN** przyrost względem trinukleotydu przekracza próg przy p_Holm poniżej alfa i przedział `pre` − `rand` leży powyżej zera
- **THEN** wynik reguły to „odczyt bezwzględny potwierdzony”

#### Scenario: Brak przewagi nad modelem losowym

- **WHEN** przedział `pre` − `rand` obejmuje zero
- **THEN** wynik reguły to „niepotwierdzony”

### Requirement: Rozdzielenie miejsca i wariantu

System MUST raportować obok każdej próby AUC wewnątrz genów, AUC wewnątrz klas trinukleotydu × fold
i AUC średniej klasy, a dla sondy stanu sprzed wariantu — AUC `pre` i `rand`.

#### Scenario: Komplet wyników

- **WHEN** analiza się zakończyła
- **THEN** plik wyników zawiera dla każdej próby i sondy pomocniczej wszystkie trzy rozkłady AUC

### Requirement: Zapis wyników

System MUST zapisać OOF każdej sondy, plik wyników analizy, tabelę T6 i `meta.json` (config + commit).
System MUST NOT czytać zbioru T.

#### Scenario: Powtarzalność

- **WHEN** skrypt zakończył pracę
- **THEN** w katalogu wyników jest `meta.json` z konfiguracją i commitem Git
