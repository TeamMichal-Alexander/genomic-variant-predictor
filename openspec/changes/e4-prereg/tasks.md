# Tasks: `e4-prereg`

## 1. Plan przed budową pliku

- [x] 1.1 Zacommitować ten plan (`proposal.md`, `design.md` G1–G8, spec) przed powstaniem `results/prereg.json`; wpis „PLAN — prerejestracja” w `docs/dziennik.md` z hashem commitu i decyzjami zespołu z 2026-11-24 (metoda główna bez zmian, domieszka zostaje, zakres, dobór hipotez wtórnych); weryfikacja: commit planu wcześniejszy niż commit z `results/prereg.json`

## 2. Konfiguracja i moduł

- [ ] 2.1 Sekcja `prereg` w `configs/default.yaml`: metoda główna, komparatory, hipotezy H3, H1-T, W1–W4, analizy opisowe i wrażliwości, ograniczenia, odstępstwa, pliki źródłowe; odczyt z kontrolą kluczy; weryfikacja: testy na domyślnym configu, brakującym kluczu, hipotezie bez kierunku/komparatora/testu, powtórzonym identyfikatorze
- [ ] 2.2 `src/wyrocznia/prereg.py`: reguła C (moda, remis → mniejsze), odczyt C z `summary.csv` i plików `run_state.json`, kontrola zgodności z `layer_selection.json`, sumy SHA-256 źródeł, odrzucenie źródeł spoza wyników `S_main`; weryfikacja: testy na danych syntetycznych — moda, remis, seedy łączone, niezgodność z regułą warstwy → błąd, źródło z katalogu testu czasowego → błąd
- [ ] 2.3 Budowa i walidacja słownika prerejestracji (metoda główna = sonda Δ `down` na `pre`, każda metoda z hipotezy ma parametry) + wersja czytelna po polsku; weryfikacja: testy — komplet pól z TECHNICAL §13.3, podmiana metody głównej → błąd, każda hipoteza i komparator obecne w tekście; `tests/test_sealed_access.py` zielony

## 3. Skrypt i plik

- [ ] 3.1 `scripts/07g_prereg.py --config [--dry-run]`: podgląd bez zapisu, zapis `results/prereg.json`, `results/prereg.md`, `meta.json`, odmowa przy istniejącym pliku; weryfikacja: testy — tryb podglądu nie tworzy plików, drugie uruchomienie nie zmienia pliku i kończy się błędem; polecenie dopisane w CLAUDE.md
- [ ] 3.2 Uruchomić `--dry-run` i pokazać zespołowi plan (parametry każdej metody, lista hipotez); weryfikacja: metoda główna L2 `down` C = 1, wydruk bez błędów walidacji
- [ ] 3.3 Zbudować `results/prereg.json` i `results/prereg.md`; test stały: istniejący plik przechodzi walidację, zgadza się z `layer_selection.json` i z sumami SHA-256 źródeł; weryfikacja: `pytest -q` całego projektu zielone, celowa zmiana jednej wartości w kopii pliku daje czerwony test

## 4. Dokumenty, commit, tag

- [ ] 4.1 Dopisek z datą w TECHNICAL §13.3 (wartości z reguły D3, hipotezy wtórne W1–W4, komparator `rand`) i §13.6 (analizy opisowe) bez zmiany §10; wpis WYNIK w `docs/dziennik.md`; „Stan projektu”, tabela modułów i lista testów w CLAUDE.md; weryfikacja: liczby w dokumentach równe `prereg.json`
- [ ] 4.2 Commit pliku prerejestracji, kodu i dokumentów (bez `data/`, `checkpoints/`, `features/`); weryfikacja: `git status` czysty
- [ ] 4.3 Po akceptacji `results/prereg.md` przez zespół: tag `prereg` na commicie z plikiem; weryfikacja: `git tag` pokazuje `prereg`, `git show prereg:results/prereg.json` równe plikowi na dysku

## Workflow follow-up

- Wypchnięcie commitów i taga `prereg` na GitHub — na prośbę zespołu.
- Następna zmiana: predykcje dla T (ekstrakcja cech T dla A3, sondy końcowe wg `prereg.json`, tag z §13.4).
- `/opsx:archive e4-prereg` na prośbę użytkownika.
