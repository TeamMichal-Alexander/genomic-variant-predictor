# Tasks: `e10-mutagenesis-figures`

## 1. Plan przed losowaniem

- [x] 1.1 Zacommitować plan (`proposal.md`, `design.md` M1–M6, specyfikacje) i wpis „PLAN — mutageneza i wykresy” w `docs/dziennik.md` z hashem commitu, regułą wyboru i zasadami interpretacji M5; weryfikacja: commit planu wcześniejszy niż `results/mutagenesis/selected.csv`

## 2. Wybór wariantów

- [x] 2.1 Sekcje `mutagenesis` i `figures` w `configs/default.yaml` + odczyt z kontrolą kluczy; funkcja wyboru w `src/wyrocznia/mutagenesis.py` (kategorie, tasowanie z ziarnem, jeden wariant na gen); weryfikacja: testy na danych syntetycznych — powtarzalność, jeden gen raz, 5 na kategorię, za mało wariantów → błąd z nazwą kategorii
- [x] 2.2 Tryb `--select-mutagenesis` w `scripts/09_evaluate_timetest.py` (kontrole dostępu, zapis listy, odmowa nadpisania, wiersz w dzienniku uruchomień); weryfikacja: test rozdzielenia trybów (próba nadal nie zna pliku etykiet), `tests/test_sealed_access.py` zielony
- [ ] 2.3 Uruchomić wybór; weryfikacja: `results/mutagenesis/selected.csv` ma 20 wierszy, 20 różnych genów, po 5 w kategorii, kategorie zgodne z `pred_main` i etykietą

## 3. Mutageneza

- [x] 3.1 Budowa zamian i okien (zakres ±50 bez pozycji wariantu, 3 litery, ta sama zamiana w REF i ALT, bez N); weryfikacja: testy — 300 zamian na wariant, pozycja wariantu nietknięta, okna REF i ALT różnią się tylko w pozycji wariantu
- [x] 3.2 Wynik sondy z zapisanych współczynników dla grup `pre` i `rand`, `Δscore`, kontrola wyniku bazowego względem pliku predykcji; weryfikacja: testy na małym modelu — wynik bazowy równy wynikowi liczonemu wprost, rozbieżność ponad tolerancję → błąd z identyfikatorem, zamiana na prawo nie zmienia stanów przed nią
- [x] 3.3 Podsumowanie M4 (krzywe względem odległości, lewa/prawa strona, skala SD, kategorie) i zapis `delta_scores.parquet`, `summary.json`; weryfikacja: testy na danych syntetycznych — znane wartości krzywej, brak pól werdyktu i wartości p
- [ ] 3.4 `scripts/10_mutagenesis.py` + wykresy F6 w `plots.py`; pełne uruchomienie; weryfikacja: mapy 20 wariantów × 2 grupy, wynik bazowy w tolerancji dla wszystkich, 20 map + wykres zbiorczy, czas w logu

## 4. Wykresy F2, F4, F5

- [x] 4.1 Funkcje F2, F4, F5 w `plots.py` i `scripts/11_figures.py`; dane krzywych uczenia w `results/tables/F5_learning_curve.csv`; weryfikacja: testy w `tests/test_plots.py` (pliki powstają, F5 rysuje się z zapisanych danych bez logów), AUC na F2 równe `rehearsal_eval/metrics.json`, sumy macierzy F4 równe licznościom zbiorów
- [ ] 4.2 Uruchomić `scripts/11_figures.py` i obejrzeć wykresy; weryfikacja: `results/figures/F2_roc_S.*`, `F4_confusion.*`, `F5_learning_curve.*` istnieją, podpisy czytelne, przecinki tylko w liczbach

## 5. Dokumentacja

- [ ] 5.1 Wpis WYNIKI w `docs/dziennik.md`: lista wybranych wariantów (kategorie), liczby z `summary.json` dla `pre` i `rand`, obserwacje opisane według zasad M5, czasy; „Stan projektu”, tabela modułów, lista testów i polecenia w CLAUDE.md; `pytest -q` całego projektu zielone; commit (bez `data/`, `checkpoints/`, `features/`); weryfikacja: liczby w dzienniku równe `summary.json`, `git status` czysty

## Workflow follow-up

- Wypchnięcie na GitHub — na prośbę zespołu.
- Następne: aktualizacja `docs/teoria.html`, `run_all`, sprawozdanie, tag `v1.0`.
- `/opsx:archive e10-mutagenesis-figures` na prośbę użytkownika.
