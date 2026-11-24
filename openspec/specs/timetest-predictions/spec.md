# timetest-predictions Specification

## Purpose
Predykcje dla zbioru T (historyczne VUS) z sond końcowych określonych w prerejestracji, zapisane
i udokumentowane przed odsłonięciem etykiet, tak aby późniejsza ewaluacja nie wymagała uczenia
żadnego modelu.

## Requirements

### Requirement: Aneks przed predykcjami

System MUST zapisać aneks do prerejestracji z parametrami analiz wrażliwości, zawartością pliku
predykcji, kontrolami z kryteriami zatrzymania i zasadą postępowania przy błędzie po odsłonięciu
etykiet. Aneks MUST NOT dodawać ani zmieniać hipotez i MUST NOT zmieniać `results/prereg.json`.

#### Scenario: Aneks nie zmienia hipotez

- **WHEN** aneks jest budowany
- **THEN** lista hipotez w aneksie jest pusta, a plik zawiera sumę SHA-256 niezmienionego `results/prereg.json`

#### Scenario: Ochrona aneksu

- **WHEN** aneks już istnieje i etap aneksu jest uruchamiany ponownie
- **THEN** uruchomienie kończy się błędem, a plik pozostaje bez zmian

#### Scenario: Predykcje bez aneksu

- **WHEN** etap predykcji jest uruchamiany, a aneksu nie ma
- **THEN** uruchomienie kończy się błędem

### Requirement: Sondy końcowe według prerejestracji

System MUST uczyć sondy końcowe na całym `S_main` z warstwą, poolingiem i C zapisanymi
w `results/prereg.json`, bez ponownego wyboru hiperparametrów, tym samym modelem sondy co
w walidacji krzyżowej. Standaryzacja MUST być dopasowana wyłącznie na zbiorze uczącym.

#### Scenario: Parametry z pliku prerejestracji

- **WHEN** uczona jest sonda dowolnej metody
- **THEN** jej C, warstwa i pooling są równe wartościom tej metody w `results/prereg.json`

#### Scenario: Zmieniona prerejestracja

- **WHEN** `results/prereg.json` na dysku różni się od wersji pod tagiem `prereg`
- **THEN** etap predykcji kończy się błędem

#### Scenario: Statystyki tylko ze zbioru uczącego

- **WHEN** cechy T zostaną zmienione
- **THEN** współczynniki sondy i parametry standaryzacji pozostają identyczne

### Requirement: Brak dostępu do etykiet T

System MUST tworzyć predykcje wyłącznie z okien, identyfikatorów i cech T oraz z `S_main`
i `S_all` z etykietami z 2023 roku. System MUST przed uczeniem sprawdzić, że zbiór uczący i T nie
mają wspólnych wariantów, a w podziale genowym także wspólnych genów.

#### Scenario: Przeciek wariantu

- **WHEN** zbiór uczący zawiera wariant obecny w T
- **THEN** uruchomienie kończy się błędem przed uczeniem jakiejkolwiek sondy

#### Scenario: Przeciek genu w podziale genowym

- **WHEN** `S_main` i T mają wspólny gen
- **THEN** uruchomienie kończy się błędem

### Requirement: Zawartość pliku predykcji

System MUST zapisać dla każdego wariantu T wynik każdej metody z prerejestracji: średni po
seedach, osobno dla każdego seeda oraz predykcję binarną przy progu z prerejestracji dla metod
z sondą. Plik MUST zawierać też wyniki analiz wrażliwości z aneksu.

#### Scenario: Komplet metod

- **WHEN** plik jest zapisany
- **THEN** zawiera kolumnę wyniku dla każdej metody z `results/prereg.json` i kolumny każdego seeda dla metod opartych na modelach

#### Scenario: Kolejność i kompletność

- **WHEN** plik jest zapisany
- **THEN** ma dokładnie jeden wiersz na wariant T w kolejności listy wariantów T, bez wartości pustych

#### Scenario: Wynik zero-shot

- **WHEN** liczony jest wynik metody bez sondy
- **THEN** jest to −LLR `seq` uśrednione po seedach modeli `pre`, bez predykcji binarnej

### Requirement: Próba generalna na S_main

System MUST przed predykcjami dla T przewidzieć tym samym kodem każdy fold `S_main` z sond
uczonych na pozostałych foldach ze stałym C i porównać AUC każdej metody z zapisanym wynikiem
walidacji krzyżowej.

#### Scenario: Zgodność z walidacją krzyżową

- **WHEN** różnica AUC próby generalnej i walidacji krzyżowej dla każdej metody mieści się w progu z aneksu
- **THEN** próba jest zaliczona i jej wynik jest zapisany

#### Scenario: Rozbieżność

- **WHEN** różnica dla którejkolwiek metody przekracza próg
- **THEN** etap predykcji odmawia działania do czasu wyjaśnienia zapisanego w dzienniku

### Requirement: Kontrole poprawności bez etykiet T

System MUST zatrzymać się przy wartościach pustych, wynikach sondy poza przedziałem (0, 1),
niezgodnej kolejności wariantów w którymkolwiek bloku cech oraz gdy ponowne uruchomienie daje
inny plik. Obserwacje o przesunięciu rozkładów MUST być zapisane i MUST NOT wpływać na metodę.

#### Scenario: Niezgodna kolejność wariantów

- **WHEN** identyfikatory w bloku cech różnią się od listy wariantów T
- **THEN** uruchomienie kończy się błędem z nazwą bloku

#### Scenario: Powtarzalność

- **WHEN** etap predykcji zostanie wykonany dwa razy na tych samych danych
- **THEN** oba pliki predykcji mają tę samą sumę SHA-256

#### Scenario: Obserwacje nie zmieniają metody

- **WHEN** średni wynik na T odbiega od średniego wyniku na `S_main`
- **THEN** jest to zapisane w raporcie kontroli, a predykcje powstają bez zmian

### Requirement: Analizy wrażliwości z aneksu

System MUST policzyć predykcje dla poolingu `site` (warstwa metody głównej, C z reguły
prerejestracji) oraz dla podziału wariantowego (uczenie na `S_all`, C z prerejestracji) dla metody
głównej i jej komparatorów z sondą. Analiza „`stars ≥ 2`” MUST NOT wymagać dodatkowych predykcji.

#### Scenario: Podział wariantowy

- **WHEN** uczone są sondy podziału wariantowego
- **THEN** zbiór uczący to całe `S_all`, nie zawiera żadnego wariantu T, a kolumny wyników mają oznaczenie analizy wrażliwości

#### Scenario: Pooling site

- **WHEN** uczone są sondy na poolingu `site`
- **THEN** używają warstwy metody głównej i C wyprowadzonego regułą prerejestracji z wyników `S_main`

### Requirement: Dowód pochodzenia predykcji

System MUST zapisać manifest z sumą SHA-256 pliku predykcji, plików cech i obu plików
prerejestracji, użytymi parametrami każdej sondy, commitem i datą oraz współczynniki sond końcowych.

#### Scenario: Odtworzenie wyniku ze współczynników

- **WHEN** zapisane współczynniki sondy zostaną zastosowane do cech T
- **THEN** otrzymany wynik jest równy kolumnie w pliku predykcji

#### Scenario: Zmiana pliku po zapisie

- **WHEN** plik predykcji zostanie zmieniony po zapisaniu manifestu
- **THEN** kontrola manifestu zgłasza niezgodność sumy
