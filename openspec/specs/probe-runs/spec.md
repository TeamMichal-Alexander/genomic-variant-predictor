# probe-runs Specification

## Purpose
Uruchamianie sondy na zapisanych cechach (`scripts/07_probe.py`, I/O w `probe.py`): wczytanie baseline'ów i warstw modeli z kontrolą kolejności wariantów, zapis predykcji OOF i tabeli `results/probe/summary.csv` (jeden wiersz na źródło × pooling × warstwę).

## Requirements

### Requirement: Wczytanie cech z kontrolą kolejności

System MUST wczytywać macierz cech `S_main` wskazanego źródła: baseline (jedna macierz) albo
reprezentacje modelu (`(N, 7, 256)`, wybrana warstwa i pooling). Jeśli obok cech istnieje plik
identyfikatorów, MUST on być równy kolumnie `variation_id` z `S_main`; w przeciwnym razie, jak też
przy niezgodnej liczbie wierszy, system MUST zgłosić błąd przed uruchomieniem sondy.

#### Scenario: Inna kolejność

- **WHEN** identyfikatory cech są permutacją identyfikatorów `S_main`
- **THEN** błąd, sonda się nie uruchamia

#### Scenario: Warstwa modelu

- **WHEN** wczytano cechy modelu dla warstwy l
- **THEN** wynik = `features[:, l, :]` o kształcie `(N, 256)`

### Requirement: Zapis wyników sondy

Po sondzie system MUST zapisać tabelę OOF do `results/probe/oof_<cechy>.parquet` (baseline) albo
`results/probe/oof_<cechy>_<pool>_L<l>.parquet` (model) i zapisać wiersz podsumowania
(kolumny: `design.md` D4) w `results/probe/summary.csv`. Ponowne uruchomienie tej samej
kombinacji (źródło, pooling, warstwa) MUST zastąpić jej wiersz, a nie dodać drugi.

#### Scenario: Zastąpienie wiersza

- **WHEN** tę samą kombinację uruchomiono dwa razy
- **THEN** `summary.csv` zawiera dla niej dokładnie jeden wiersz, z ostatniego uruchomienia, a
  wiersze innych kombinacji są nietknięte

#### Scenario: Tabela OOF

- **WHEN** sonda zakończyła działanie
- **THEN** plik OOF zawiera kolumny `variation_id, gene, label, fold, score, pred` w kolejności `S_main`

### Requirement: Jedno polecenie na źródło cech

Skrypt MUST przyjmować `--config`, `--features` (nazwa katalogu w `features/`), a dla modeli
`--pool` i opcjonalnie `--layers` (domyślnie 0…6), uruchamiać sondę dla każdej warstwy i wypisywać
tabelę z AUC ± CI. MUST zapisywać `meta.json` w `results/probe/`.

#### Scenario: Baseline

- **WHEN** `07_probe.py --features baseline_kmer`
- **THEN** jedna sonda, jeden plik OOF, jeden wiersz w `summary.csv`, wypisany AUC z CI

### Requirement: Flaga C na krawędzi siatki

Podsumowanie sondy i wiersz `summary.csv` MUST zawierać liczbę foldów, w których wybrane C jest równe
najmniejszej albo największej wartości siatki.

#### Scenario: Krawędź

- **WHEN** C w foldach = [1e-6, 1e-6, 1e-3, 1e-3, 1], siatka [1e-6 … 1]
- **THEN** liczba foldów na krawędzi = 3

### Requirement: Wszystkie kombinacje jednym poleceniem

System MUST umożliwiać uruchomienie sond dla wszystkich modeli (`pre_s0..s2`, `rand_s0..s2`), warstw
0–6 i poolingów `down`, `site` oraz obu baseline'ów jednym poleceniem, z pominięciem kombinacji, dla
których istnieje już wynik z bieżącą siatką C (chyba że wymuszono ponowne liczenie).

#### Scenario: Ponowne uruchomienie

- **WHEN** polecenie uruchomiono drugi raz bez wymuszenia
- **THEN** żadna sonda nie jest liczona ponownie, a analiza korzysta z istniejących wyników
