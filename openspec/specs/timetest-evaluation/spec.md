# timetest-evaluation Specification

## Purpose
Ocena zamrożonych predykcji dla zbioru T na odsłoniętych etykietach, dokładnie według
prerejestracji i aneksu: metryki, hipotezy z regułami decyzyjnymi, analizy opisowe i wrażliwości.

## Requirements

### Requirement: Warunki dostępu do etykiet

System MUST przed odczytem etykiet T sprawdzić, że istnieje tag predykcji z TECHNICAL §13.4, że
plik predykcji na dysku jest równy wersji pod tym tagiem i zgodny z manifestem, oraz że suma
SHA-256 pliku etykiet jest równa zapisanej w manifeście danych.

#### Scenario: Brak taga predykcji

- **WHEN** tryb właściwy jest uruchamiany bez taga predykcji
- **THEN** uruchomienie kończy się błędem i plik etykiet nie jest otwierany

#### Scenario: Zmienione predykcje

- **WHEN** plik predykcji różni się od wersji pod tagiem albo od sumy w manifeście
- **THEN** uruchomienie kończy się błędem przed odczytem etykiet

#### Scenario: Niezgodne zbiory wariantów

- **WHEN** identyfikatory w pliku etykiet nie są tym samym zbiorem co w pliku predykcji
- **THEN** uruchomienie kończy się błędem

### Requirement: Ewaluacja jako czysta funkcja

System MUST liczyć wszystkie wyniki wyłącznie z pliku predykcji, etykiet, prerejestracji, aneksu
i klasy trinukleotydu wariantu. System MUST NOT uczyć modeli ani czytać cech modeli.

#### Scenario: Powtarzalność

- **WHEN** ewaluacja zostanie wykonana dwa razy na tych samych wejściach
- **THEN** oba wyniki liczbowe są identyczne

#### Scenario: Lista metod z prerejestracji

- **WHEN** w pliku predykcji brakuje kolumny metody wymienionej w prerejestracji
- **THEN** ewaluacja kończy się błędem z nazwą metody

### Requirement: Metryki metod

System MUST dla każdej metody podać ROC-AUC z przedziałem ufności 95% z bootstrapu po genach,
PR-AUC i liczności, a dla metod z predykcją binarną także macro-F1, zrównoważoną dokładność
i macierz pomyłek. Dla metod z seedami MUST podać AUC każdego seeda, średnią i odchylenie.

#### Scenario: Metoda bez progu

- **WHEN** liczone są metryki wyniku zero-shot
- **THEN** raport zawiera AUC i PR-AUC, a pola zależne od progu są puste

### Requirement: Hipotezy potwierdzające

System MUST testować H3 testem permutacyjnym w ogonie górnym oraz H1-T sparowanym bootstrapem po
genach, i uznać hipotezę za potwierdzoną tylko przy kierunku zgodnym z zadeklarowanym i p poniżej
poziomu istotności z prerejestracji.

#### Scenario: Kierunek przeciwny

- **WHEN** różnica AUC w H1-T jest ujemna, a p poniżej poziomu istotności
- **THEN** hipoteza ma status „niepotwierdzona” z adnotacją o kierunku przeciwnym

### Requirement: Hipotezy wtórne z korektą Holma

System MUST testować W1–W3 sparowanym bootstrapem, W4 testem permutacyjnym w ogonie dolnym,
zastąpić p równe zero dolną granicą testu przed korektą i zastosować korektę Holma po całej
rodzinie hipotez wtórnych.

#### Scenario: Ogon dolny

- **WHEN** AUC wyniku zero-shot jest wyraźnie poniżej 0,5
- **THEN** p hipotezy W4 jest małe, a nie bliskie 1

#### Scenario: Zerowe p z bootstrapu

- **WHEN** wszystkie powtórzenia bootstrapu leżą po jednej stronie zera
- **THEN** do korekty Holma wchodzi dolna granica p, a raport podaje wynik jako „mniejsze niż”

#### Scenario: Wszystkie raportowane

- **WHEN** część hipotez wtórnych nie jest potwierdzona
- **THEN** raport zawiera wszystkie hipotezy z rodziny wraz z p przed i po korekcie

### Requirement: Rozbieżność testu i przedziału ufności

System MUST dla hipotez testowanych permutacyjnie podać także przedział ufności AUC z bootstrapu
po genach i oznaczyć przypadek, w którym test i przedział prowadzą do różnych wniosków.

#### Scenario: Test istotny, przedział obejmuje 0,5

- **WHEN** p testu permutacyjnego jest poniżej poziomu istotności, a przedział ufności zawiera 0,5
- **THEN** wynik ma flagę rozbieżności, a werdykt pozostaje zgodny z testem z prerejestracji

### Requirement: Analizy opisowe i wrażliwości

System MUST policzyć analizy opisowe z prerejestracji i trzy analizy wrażliwości z aneksu
(pooling `site`, warianty z gwiazdkami 2026 co najmniej 2, podział wariantowy) i oznaczyć je jako
pozbawione reguły decyzyjnej.

#### Scenario: AUC wewnątrz grup

- **WHEN** liczone jest AUC wewnątrz genów lub klas trinukleotydu
- **THEN** raport podaje także liczbę grup zawierających obie klasy

#### Scenario: Podzbiór gwiazdek

- **WHEN** liczona jest analiza „gwiazdki co najmniej 2”
- **THEN** używane są te same predykcje, a raport podaje liczność podzbioru

### Requirement: Raport bez etykiet wariantów

System MUST zapisać wyniki zbiorcze, tabelę, wykres F3 i wpis w dzienniku uruchomień z datą
i commitem kodu. System MUST NOT zapisywać w repozytorium etykiet poszczególnych wariantów T.

#### Scenario: Dziennik uruchomień

- **WHEN** ewaluacja zostanie uruchomiona ponownie
- **THEN** do dziennika uruchomień dopisywany jest nowy wiersz, a wcześniejsze pozostają

### Requirement: Próba na S_main

System MUST umożliwić wykonanie tej samej funkcji ewaluacji na `S_main` z zapisanych wyników
walidacji krzyżowej, bez dostępu do etykiet T, z zapisem do osobnego katalogu.

#### Scenario: Zgodność z zapisanymi wynikami

- **WHEN** próba jest wykonywana na `S_main`
- **THEN** AUC każdego seeda każdej metody jest równe wartości zapisanej w wynikach walidacji krzyżowej

#### Scenario: Próba nie dotyka etykiet T

- **WHEN** uruchamiany jest tryb próby
- **THEN** plik etykiet T nie jest otwierany, a wyniki nie trafiają do plików wyniku właściwego
