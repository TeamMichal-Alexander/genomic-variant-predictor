# Tasks: `e8-predict-t`

## 1. Plan przed uruchomieniem

- [x] 1.1 Zacommitować plan (`proposal.md`, `design.md` T1–T9, spec) przed jakąkolwiek ekstrakcją cech T i przed predykcjami; wpis „PLAN — predykcje dla T” w `docs/dziennik.md` z hashem commitu i decyzjami T2–T4, T6, T8; weryfikacja: commit planu wcześniejszy niż pliki w `results/timetest/` i `features/*/T_abs_*`

## 2. Aneks do prerejestracji

- [x] 2.1 Sekcja `timetest` w `configs/default.yaml` (analizy wrażliwości, metody podziału wariantowego, próg próby generalnej, lista błędów i obserwacji, zasada T8, ścieżki) + odczyt z kontrolą kluczy; weryfikacja: testy na domyślnym configu i brakującym kluczu
- [x] 2.2 Budowa aneksu w `src/wyrocznia/timetest.py`: C dla poolingu `site` regułą prerejestracji, pusta lista hipotez, suma SHA-256 `prereg.json`, wersja czytelna, odmowa nadpisania; weryfikacja: testy — reguła C na danych syntetycznych, aneks bez hipotez, drugie uruchomienie nie zmienia pliku
- [x] 2.3 Etap `--stage addendum` w `scripts/08_predict_timetest.py`; zbudować `results/prereg_addendum.json` i `.md`; dopisek z datą w TECHNICAL §13.4 i §13.6; weryfikacja: `pytest -q` zielone, `tests/test_sealed_access.py` zielony, `results/prereg.json` bez zmian (`git diff prereg -- results/prereg.json` puste)
- [ ] 2.4 Po akceptacji `results/prereg_addendum.md` przez zespół: commit + tag `prereg-a1`; weryfikacja: `git tag` pokazuje `prereg-a1`, tag wcześniejszy niż jakikolwiek plik w `results/timetest/`

## 3. Cechy

- [ ] 3.1 `absread`: nazwa zbioru jako parametr ścieżek zapisu i odczytu (domyślnie `S_main`); weryfikacja: istniejące testy `test_absread` bez zmian zielone + test zapisu/odczytu dla zbioru `T` i błędu przy złej kolejności ids
- [ ] 3.2 Etap `--stage features`, część T: stany bezwzględne dla 6 modeli z kontrolą zgodności z `T_site` i przyczynowości; weryfikacja: pliki `features/<tag>/T_abs_*` po 7 303 wiersze, log z `causal_max` i maks. różnicą względem `site`
- [ ] 3.3 Etap `--stage features`, zbiór X (`S_all` minus `S_main`): okna z kontrolą zgodności REF, Δ `down` warstwa 2 dla 6 modeli, trinuc, k-mery; weryfikacja: testy budowy zbioru X (rozłączny z `S_main`, zero wariantów T, suma = `S_all`), pliki po 44 686 wierszy, czas i rozmiar w logu

## 4. Sondy końcowe i próba generalna

- [ ] 4.1 Sonda końcowa w `timetest.py`: uczenie na podanym zbiorze ze stałym C tym samym potokiem co walidacja krzyżowa, wynik = prawdopodobieństwo, zapis i odczyt współczynników; weryfikacja: testy — wynik równy `run_probe` dla jednego foldu przy tym samym C, zmiana cech testowych nie zmienia współczynników, wynik odtworzony ze współczynników
- [ ] 4.2 Składanie macierzy dla 11 metod i analiz wrażliwości na dowolnym zbiorze (S_main, T, X) z kontrolą kolejności ids; asercje przecieku (warianty, geny); weryfikacja: testy wymiarów każdej metody, błąd z nazwą bloku przy złej kolejności, błąd przy wspólnym wariancie i wspólnym genie
- [ ] 4.3 Etap `--stage rehearsal`: przewidywanie każdego foldu `S_main` ze stałym C, porównanie z AUC walidacji krzyżowej, próg 0,010, zapis `results/timetest/rehearsal.json`; weryfikacja: test na danych syntetycznych (zaliczona / niezaliczona), uruchomienie na `S_main` — wszystkie metody w progu albo stop i wpis w dzienniku

## 5. Predykcje

- [ ] 5.1 Etap `--stage predict`: kontrole T7 (aneks, zgodność `prereg.json` z tagiem, zaliczona próba, przeciek), sondy końcowe, wyniki średnie i po seedach, predykcje binarne, analizy wrażliwości, zero-shot; weryfikacja: testy na danych syntetycznych — komplet kolumn, kolejność wierszy, brak aneksu → błąd, niezaliczona próba → błąd, wynik zero-shot = −LLR `seq`
- [ ] 5.2 Manifest, współczynniki, `checks.json`, `meta.json`; kontrola manifestu; weryfikacja: testy — zmiana pliku predykcji wykrywana, dwa uruchomienia dają tę samą sumę SHA-256
- [ ] 5.3 Pełne uruchomienie dwa razy; weryfikacja: `predictions.parquet` 7 303 wiersze bez pustych wartości, identyczna suma w obu uruchomieniach, `pytest -q` całego projektu zielone
- [ ] 5.4 Wpis WYNIK w `docs/dziennik.md` (próba generalna, obserwacje z `checks.json` bez interpretowania ich jako wyniku, czasy), „Stan projektu”, tabela modułów, lista testów i polecenie `08` w CLAUDE.md; commit `results/timetest/`, kodu i dokumentów (bez `data/`, `checkpoints/`, `features/`); weryfikacja: `git status` czysty
- [ ] 5.5 Po akceptacji zespołu: tag z TECHNICAL §13.4 na commicie z plikiem predykcji, postawiony ręcznie poleceniem `git tag`; weryfikacja: `git show <tag>:results/timetest/predictions.parquet` ma sumę z manifestu

## Workflow follow-up

- Wypchnięcie commitów i tagów (`prereg`, `prereg-a1`, tag z §13.4) na GitHub — na prośbę zespołu, najlepiej przed każdym kolejnym krokiem.
- Następna zmiana: ewaluacja na T (skrypt 09) — tylko na wyraźną prośbę zespołu, po tagu z §13.4.
- `/opsx:archive e8-predict-t` na prośbę użytkownika.
