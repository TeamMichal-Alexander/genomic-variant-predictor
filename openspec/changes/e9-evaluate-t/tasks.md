# Tasks: `e9-evaluate-t`

## 1. Plan przed kodem

- [x] 1.1 Zacommitować plan (`proposal.md`, `design.md` E1–E10, spec) i wpis „PLAN — ewaluacja na T” w `docs/dziennik.md` z hashem commitu i rozstrzygnięciami E4–E6; weryfikacja: commit planu wcześniejszy niż `results/timetest/metrics.json`

## 2. Funkcja ewaluacji

- [x] 2.1 Sekcja `evaluate` w `configs/default.yaml` (ścieżki wyników, nazwa pliku etykiet, nazwa taga predykcji, flaga rozbieżności) + odczyt z kontrolą kluczy; `metrics.permutation_test` z opcjonalnym zwrotem rozkładu; weryfikacja: testy configu, test że wynik domyślny testu permutacyjnego się nie zmienił
- [x] 2.2 `src/wyrocznia/evaluate.py`: metryki metod (AUC + CI, PR-AUC, metryki progowe, seedy) z listy metod prerejestracji; weryfikacja: testy na danych syntetycznych — brak kolumny metody → błąd z nazwą, metoda bez progu ma puste pola progowe, AUC seedów i średnia ± SD
- [x] 2.3 Hipotezy: H3 (ogon górny), H1-T i W1–W3 (bootstrap, kontrola kierunku), W4 (ogon dolny), dolna granica p, Holm, werdykty, flaga rozbieżności; weryfikacja: testy — sygnał odwrócony daje małe p w W4, kierunek przeciwny → „niepotwierdzona”, p = 0 → dolna granica przed Holmem, Holm zgodny z ręcznym rachunkiem, flaga przy teście istotnym i CI obejmującym 0,5
- [x] 2.4 Analizy opisowe i wrażliwości (porównania opisowe, AUC wewnątrz genów i klas trinukleotydu z liczbą grup, `site`, gwiazdki ≥ 2, podział wariantowy); weryfikacja: testy na danych syntetycznych — liczność podzbioru gwiazdek, liczba grup z obiema klasami, brak pól werdyktu w analizach opisowych
- [x] 2.5 Raport: wiersze tabeli T7, wykres F3 w `plots.py`, zapis `metrics.json` i dopisywanie `eval_runs.jsonl`; weryfikacja: testy — dwa wywołania funkcji dają identyczny słownik, drugi zapis dopisuje wiersz dziennika, w zapisanych plikach nie ma kolumn z etykietami wariantów

## 3. Skrypt i warunki dostępu

- [x] 3.1 `scripts/09_evaluate_timetest.py`: warunki E2 przed odczytem etykiet, flaga `--unseal`, łączenie po `variation_id`; weryfikacja: testy na katalogu tymczasowym — brak taga → błąd bez odczytu, zmienione predykcje → błąd, zła suma pliku etykiet → błąd, różne zbiory identyfikatorów → błąd; `tests/test_sealed_access.py` zielony
- [x] 3.2 Tryb `--rehearsal`: pseudo-predykcje z OOF `S_main`, wynik w `results/timetest/rehearsal_eval/`; weryfikacja: test, że tryb próby nie otwiera pliku etykiet T i nie zapisuje do plików wyniku właściwego

## 4. Próba na `S_main` i zamrożenie kodu

- [x] 4.1 Uruchomić `--rehearsal` dwa razy; weryfikacja: AUC każdego seeda równe wynikom walidacji krzyżowej (1e-9), W4 „poniżej 0,5” z małym p, identyczny wynik obu uruchomień, `pytest -q` całego projektu zielone
- [x] 4.2 Wpis w `docs/dziennik.md` (wynik próby, rozstrzygnięcia, commit kodu), „Stan projektu”, tabela modułów, lista testów i polecenie `09` w CLAUDE.md (z ostrzeżeniem o zasadzie 1); commit kodu i wyników próby; weryfikacja: `git status` czysty, w repozytorium nie ma `results/timetest/metrics.json`

## 5. Odsłonięcie etykiet — tylko na wyraźną prośbę zespołu

- [x] 5.1 Po tagu z TECHNICAL §13.4 i wyraźnej prośbie zespołu: jedno uruchomienie `scripts/09_evaluate_timetest.py --unseal`; weryfikacja: `metrics.json`, `T7_timetest.csv`, `F3_timetest.*`, wiersz w `eval_runs.jsonl` z commitem kodu sprzed uruchomienia
- [x] 5.2 Wpis WYNIKI w `docs/dziennik.md`: H3, H1-T, W1–W4 z p przed i po korekcie, analizy opisowe i wrażliwości, flagi rozbieżności, porównanie z oczekiwaniami z prerejestracji — bez reinterpretacji werdyktów; „Stan projektu” w CLAUDE.md (K4); commit; weryfikacja: liczby w dzienniku równe `metrics.json`

## Workflow follow-up

- Wypchnięcie kodu ewaluacji na GitHub przed odsłonięciem — na prośbę zespołu.
- Następne zmiany: mutageneza (§15), pozostałe wykresy, aktualizacja `docs/teoria.html`.
- `/opsx:archive e9-evaluate-t` na prośbę użytkownika.
