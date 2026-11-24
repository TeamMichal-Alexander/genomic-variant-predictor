## Context

Motywacja: `proposal.md` — Why. Stan wyjściowy:

- `results/prereg.json` (tag `prereg`): 11 metod, hipotezy H3, H1-T (potwierdzające), W1–W4
  (wtórne, Holm), analizy opisowe, α = 0,05. Aneks nr 1 (tag `prereg-a1`): trzy analizy
  wrażliwości, zawartość pliku predykcji, zasada postępowania przy błędzie po odsłonięciu.
- Plik predykcji (zmiana `e8-predict-t`): `variation_id`, `gene`, `score_<metoda>`,
  `score_<metoda>_s<k>`, `pred_<metoda>`, kolumny `sens_site_*`, `sens_varsplit_*`.
- Etykiety T: plik w katalogu zaplombowanym z kolumnami `variation_id`, `label_2026`,
  `stars_2026` (TECHNICAL §6.4); jego suma SHA-256 jest w `data/MANIFEST.json`.
- Gotowe funkcje: `metrics.bootstrap_auc`, `paired_bootstrap` (p dwustronne, `p_floor`),
  `permutation_test` (ogon górny), `classification_metrics`, `seed_summary`, `classify_effect`;
  `analysis.holm`; `combined.within_group_auc`.
- Dla `S_main` są zapisane wyniki OOF wszystkich metod z sondą oraz LLR.
- `tests/test_sealed_access.py`: ścieżka katalogu etykiet może wystąpić tylko w skryptach 02 i 09.

## Goals / Non-Goals

**Goals:**

- Jedna czysta funkcja ewaluacji, ta sama dla próby na `S_main` i dla T.
- Reguły decyzyjne zapisane tak, by wynik nie zależał od żadnej decyzji po odsłonięciu.
- Twarde warunki przed odczytem etykiet; ślad każdego uruchomienia.

**Non-Goals:**

- Jakiekolwiek uczenie, wybór progu, metody czy podzbioru po odsłonięciu.
- Zapis etykiet wariantów T w repozytorium; mutageneza; pozostałe wykresy.

## Decisions

### E1. Czysta funkcja i podział ról

`evaluate.py` (w `src/`) dostaje tabele i słowniki, zwraca słownik wyników; nie zna ścieżki
etykiet. `scripts/09_evaluate_timetest.py` robi kontrole, czyta pliki, woła funkcję i zapisuje
raport. Lista metod, hipotez, α i analiz pochodzi z `prereg.json` i aneksu — kod nie ma własnej
listy. Brak kolumny metody z prerejestracji = błąd.

### E2. Warunki przed odczytem etykiet (tylko tryb właściwy)

Kolejno, każdy niespełniony = stop bez otwierania pliku etykiet: (1) istnieje tag z §13.4;
(2) `predictions.parquet` równy wersji pod tym tagiem (`timetest.file_matches_tag`) i sumie
w `manifest.json`; (3) `prereg.json` i aneks równe wersjom pod swoimi tagami; (4) suma SHA-256
pliku etykiet równa `sealed_labels_sha256` z manifestu danych. Po odczycie: zbiór `variation_id`
etykiet = zbiór z predykcji (łączenie po identyfikatorze, kolejność jak w predykcjach); etykiety
wyłącznie 0/1. Tryb właściwy wymaga jawnej flagi `--unseal`.

### E3. Metryki metod

Wynik metody = kolumna `score_<metoda>` (średnia seedów). Dla każdej metody: AUC, CI 95%
z bootstrapu po genach (1 000 powtórzeń, ziarno z `stats`), PR-AUC, liczności; z kolumną
`pred_<metoda>` także macro-F1, zrównoważona dokładność, macierz pomyłek. Dla metod z seedami:
AUC każdego seeda, średnia ± SD. Uwaga do raportu: AUC wyniku uśrednionego może być nieco wyższe
niż średnia AUC seedów — obie liczby są w raporcie, werdykty opierają się na wyniku uśrednionym
(tak zapisano metodę w prerejestracji).

### E4. Hipotezy potwierdzające

- **H3:** `permutation_test` (ogon górny, 10 000 permutacji). Potwierdzona, gdy p < α.
- **H1-T:** `paired_bootstrap(main, rand_same)`; p dwustronne jak w kodzie (ostrzejsze niż
  jednostronne). Potwierdzona, gdy ΔAUC > 0 i p < α; przy Δ < 0 status „niepotwierdzona
  (kierunek przeciwny)”.
- Bez korekty między H3 i H1-T (prerejestracja).

### E5. Hipotezy wtórne

- **W1–W3:** `paired_bootstrap(metoda, komparator)`, p dwustronne, kontrola kierunku.
- **W4:** ogon dolny testu permutacyjnego = `permutation_test` na wyniku z przeciwnym znakiem
  (AUC(−s) = 1 − AUC(s), więc ogon górny dla −s jest ogonem dolnym dla s). Raportowane AUC
  dotyczy wyniku −LLR, bez zmiany znaku metody.
- **Dolna granica p:** p = 0 z bootstrapu zastępowane przez `p_floor` (1 / liczba ważnych
  powtórzeń) przed korektą; w raporcie znacznik „<”.
- **Holm** po wszystkich hipotezach o roli `secondary` z prerejestracji (`analysis.holm`).
  Potwierdzona = kierunek zgodny i p po korekcie < α. Wszystkie w raporcie.

### E6. Rozbieżność testu i przedziału

Dla H3 i W4 obok p podawany jest CI AUC z bootstrapu po genach. Flaga `ci_disagrees` = test
istotny, a CI zawiera 0,5 (albo odwrotnie). Werdykt zawsze według testu z prerejestracji; flaga
trafia do tabeli i do tekstu wyniku — test permutuje warianty, CI losuje geny, a warianty jednego
genu nie są niezależne.

### E7. Analizy opisowe i wrażliwości (bez werdyktów)

- **Opisowe:** metoda główna vs trinuc, k-mery, −LLR, `rand_own` oraz trinuc + A3 vs trinuc:
  ΔAUC, CI, p, etykieta `classify_effect`; AUC wewnątrz genów i wewnątrz klas trinukleotydu dla
  każdej metody z liczbą grup mających obie klasy; liczności VUS→B i VUS→P.
- Klasa trinukleotydu wariantu jest liczona z okien T (dane), nie z katalogu cech.
- **`site`:** AUC + CI dla `sens_site_pre` i `sens_site_rand`, ich różnica, różnica względem
  odpowiednika z poolingiem `down`.
- **Gwiazdki 2026 ≥ 2:** te same metryki E3 na podzbiorze, z licznością; bez testów hipotez.
- **Podział wariantowy:** AUC + CI czterech metod, różnica względem podziału genowego, różnica
  metoda główna − trinuc w tym podziale.

### E8. Raport

- `results/timetest/metrics.json` — komplet liczb + commit kodu, sumy wejść, data.
- `results/tables/T7_timetest.csv` — wiersz na metodę i na hipotezę. Nazwa T7, bo T3 z TECHNICAL
  §16 jest zajęta przez sondy łączone (odstępstwo do dziennika).
- `results/figures/F3_timetest.{png,pdf}` — ROC metody głównej i komparatorów + histogram AUC
  z permutacji z zaznaczonym AUC obserwowanym; `permutation_test` dostaje opcję zwrotu rozkładu.
- `results/timetest/eval_runs.jsonl` — jeden wiersz na uruchomienie (data, commit, sumy wejść,
  tryb); plik tylko dopisywany. Ponowne uruchomienie jest dozwolone (aneks, zasada po
  odsłonięciu) i zawsze widoczne.
- Żadnych etykiet pojedynczych wariantów w `results/`.

### E9. Próba na `S_main`

`--rehearsal`: pseudo-plik predykcji złożony z zapisanych OOF (`results/probe/…`) pod tymi samymi
nazwami kolumn, etykiety i gwiazdki z `S_main`; wynik do `results/timetest/rehearsal_eval/`.
Kontrole twarde: AUC każdego seeda każdej metody równe wartości z wyników walidacji krzyżowej
(tolerancja 1e-9); W4 wychodzi „poniżej 0,5” z małym p (na `S_main` AUC −LLR ≈ 0,467); dwa
uruchomienia dają identyczny wynik. Kolumn podziału wariantowego na `S_main` nie ma — ta analiza
jest w próbie pomijana i sprawdzana testem na danych syntetycznych. Tryb próby nie zawiera
żadnego odczytu pliku etykiet T.

### E10. Kolejność

Plan → kod i testy → próba na `S_main` → commit (i wypchnięcie na prośbę zespołu) → dopiero po
tagu z §13.4 i **wyraźnej prośbie zespołu** jedno uruchomienie właściwe. Commit kodu ewaluacji
trafia do `metrics.json` i do dziennika.

## Risks / Trade-offs

- [Błąd w kodzie wykryty dopiero po odsłonięciu] → próba na `S_main` na tej samej funkcji; aneks
  przewiduje poprawkę i ponowne liczenie na zamrożonych predykcjach, z wpisem w dzienniku uruchomień.
- [Test permutacyjny optymistyczny przy zależności wariantów w genie] → test jest z prerejestracji
  i zostaje; CI po genach i flaga rozbieżności obok.
- [p dwustronne z bootstrapu obniża moc względem jednostronnego] → wybór ostrożniejszy, zgodny
  z dotychczasowym kodem i wynikami `S_main`.
- [Mało wariantów jednej klasy w T] → raport liczności i pominiętych powtórzeń bootstrapu
  (§14.2); plan nie zależy od liczności.
- [Próba na `S_main` używa OOF z pięciu modeli, a T — jednego modelu na metodę i seed] → próba
  sprawdza arytmetykę i reguły, nie wartości oczekiwane na T.
