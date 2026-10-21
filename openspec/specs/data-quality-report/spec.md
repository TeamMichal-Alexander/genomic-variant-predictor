# data-quality-report Specification

## Purpose
Raport jakości danych `results/qc/data_report.md` i próbka 100 wariantów do ręcznej kontroli — materiał do punktu kontrolnego K1.

## Requirements
### Requirement: Raport jakości danych

System MUST wygenerować `results/qc/data_report.md` zawierający: lejek filtrów dla obu wydań,
liczności klas w `S_all` i `S_main`, liczbę genów, 20 najliczniejszych genów, rozkład wariantów
po chromosomach oraz odsetek wariantów odrzuconych z powodu niezgodności litery REF z genomem.
Raport MUST podawać łączną liczność `T`, ale MUST NOT podawać rozkładu klas w `T`.

#### Scenario: Raport zawiera wszystkie wymagane sekcje

- **WHEN** raport zostanie wygenerowany
- **THEN** zawiera sekcje: lejek 2023, lejek 2026, liczności klas, liczba genów, top 20 genów,
  rozkład po chromosomach, odsetek niezgodności REF

#### Scenario: Raport nie ujawnia etykiet zbioru T

- **WHEN** raport zostanie wygenerowany
- **THEN** podaje tylko łączną liczność `T`, bez podziału na warianty łagodne i chorobotwórcze

#### Scenario: Warunek punktu kontrolnego K1

- **WHEN** odsetek wariantów zgodnych z genomem (po F7, przed F8) zostanie policzony
- **THEN** raport wypisuje tę wartość wraz z informacją, czy spełnia warunek ≥ 95%

### Requirement: Próbka do kontroli ręcznej

System MUST wygenerować `results/qc/manual_check_100.csv` z 100 losowo wybranymi wariantami
ze zbioru `S_main` (losowanie z ziarnem z configu, żeby próbka była odtwarzalna). Każdy wiersz
MUST zawierać `variation_id, chrom, pos, ref, alt, gene, label, stars`, odnośnik do strony
wariantu w ClinVar oraz puste kolumny do wypełnienia przez człowieka. Próbka MUST NOT zawierać
wariantów ze zbioru `T`.

#### Scenario: Rozmiar i odtwarzalność próbki

- **WHEN** próbka zostanie wylosowana dwukrotnie z tym samym ziarnem
- **THEN** oba razy zawiera te same 100 wariantów

#### Scenario: Odnośnik do ClinVar

- **WHEN** wiersz dotyczy wariantu o `variation_id` równym 12345
- **THEN** kolumna z odnośnikiem zawiera adres strony tego wariantu w ClinVar

#### Scenario: Próbka pochodzi wyłącznie z S_main

- **WHEN** próbka zostanie wygenerowana
- **THEN** żaden z jej wariantów nie należy do `T`

### Requirement: Tabela T1 z wynikami etapu

System MUST zapisać `results/tables/T1_data.csv` z lejkiem filtrów obu wydań oraz licznościami
`S_all`, `S_main`, `T` i liczbą genów — w formie nadającej się do wstawienia do sprawozdania.

#### Scenario: Tabela T1 powstaje razem z raportem

- **WHEN** skrypt budowy zbiorów zakończy się powodzeniem
- **THEN** plik `results/tables/T1_data.csv` istnieje i zawiera liczności obu wydań

### Requirement: Audyt przecieku między zbiorami

System MUST udostępniać automatyczny test, który sprawdza, że `S_main` i `T` nie mają wspólnych
`variation_id` ani wspólnych genów oraz że foldy w `S_main` są rozłączne genowo. Test MUST
działać na prawdziwych danych, jeśli są na dysku, i MUST być pomijany, gdy ich nie ma.

#### Scenario: Brak wspólnych identyfikatorów i genów

- **WHEN** test przecieku zostanie uruchomiony na istniejących zbiorach
- **THEN** przecięcie zbiorów `variation_id` jest puste i przecięcie zbiorów genów jest puste

#### Scenario: Pominięcie testu bez danych

- **WHEN** pliki zbiorów nie istnieją
- **THEN** test jest pomijany z komunikatem, a nie zgłasza błędu

