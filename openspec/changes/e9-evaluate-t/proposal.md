## Why

Po predykcjach dla T (zmiana `e8-predict-t`) zostaje jeden krok testu czasowego: ewaluacja na
odsłoniętych etykietach (TECHNICAL §13.5, kamień K4). Odsłonięcie jest jednorazowe, więc kod
ewaluacji trzeba napisać, sprawdzić i zamrozić **przed** nim. Eksploracja 2026-11-24 pokazała, że
statystyka jest już w `metrics.py` i `analysis.py`, ale prerejestracja i istniejący kod rozchodzą
się w szczegółach, które trzeba rozstrzygnąć na papierze:

- test permutacyjny liczy tylko ogon górny, a hipoteza W4 mówi „AUC < 0,5”;
- korekta Holma dla W1–W4 miesza p z bootstrapu (może wyjść dokładnie 0) i p z permutacji;
- test permutacyjny (warianty) i przedział ufności (bootstrap po genach) mogą dać różny obraz;
- wynik metody na T to średnia 3 seedów (zespół), a znane liczby z `S_main` to średnie AUC seedów;
- nazwa tabeli T3 z TECHNICAL §16 jest zajęta przez sondy łączone.

Zasada: ewaluacja jest **czystą funkcją** pliku predykcji i etykiet — niczego nie uczy, nie czyta
cech i liczy dokładnie to, co zapisano w `results/prereg.json` i w aneksie nr 1. Tę samą funkcję
da się w całości sprawdzić na `S_main`, gdzie etykiety wolno oglądać.

## What Changes

- **Nowy moduł** `src/wyrocznia/evaluate.py`: metryki każdej metody z CI, hipotezy potwierdzające
  H3 i H1-T, wtórne W1–W4 z korektą Holma, analizy opisowe i trzy analizy wrażliwości — wszystko
  sterowane treścią `prereg.json` i aneksu, bez własnych list metod.
- **Skrypt** `scripts/09_evaluate_timetest.py` z dwoma trybami: `--rehearsal` (próba na `S_main`
  z zapisanych wyników OOF, bez dostępu do etykiet T) i tryb właściwy, który przed odczytem
  etykiet sprawdza tag z §13.4, zgodność pliku predykcji z tagiem i manifestem oraz sumę SHA-256
  pliku etykiet.
- **Rozstrzygnięcia statystyczne** zapisane z góry (design E4–E7): ogon dolny dla W4, dolna
  granica p przed korektą Holma, dwustronne p z bootstrapu z kontrolą kierunku, jawna flaga
  rozbieżności testu permutacyjnego i przedziału ufności.
- **Wyniki:** `results/timetest/metrics.json`, tabela `results/tables/T7_timetest.csv`, wykres F3
  (ROC na T + histogram AUC z permutacji), dziennik uruchomień `results/timetest/eval_runs.jsonl`.
- **`metrics.permutation_test`**: opcjonalny zwrot rozkładu AUC z permutacji (do wykresu F3) —
  wynik domyślny bez zmian.
- **Kolejność:** kod ewaluacji zacommitowany (i wypchnięty na prośbę zespołu) przed odsłonięciem;
  jego commit zapisany w `metrics.json`. **Właściwe uruchomienie tylko na wyraźną prośbę zespołu
  i po tagu z §13.4** (CLAUDE.md, zasada 1).

**Poza zakresem:** zmiana `prereg.json`, aneksu lub predykcji; nowe hipotezy lub metody; zapis
etykiet poszczególnych wariantów T w repozytorium; mutageneza (§15) i wykresy F2, F4–F6;
`docs/teoria.html`.

## Capabilities

### New Capabilities

- `timetest-evaluation`: ocena zamrożonych predykcji dla T na odsłoniętych etykietach — warunki
  dostępu do etykiet, metryki, hipotezy z prerejestracji z regułami decyzyjnymi, analizy opisowe
  i wrażliwości, raport oraz próba na `S_main`.

### Modified Capabilities

Brak — `evaluation-metrics` zyskuje tylko opcjonalne wyjście testu permutacyjnego, wymagania bez zmian.

## Impact

- Nowe pliki: `src/wyrocznia/evaluate.py`, `scripts/09_evaluate_timetest.py`,
  `tests/test_evaluate.py`; po uruchomieniu `results/timetest/metrics.json`, `eval_runs.jsonl`,
  `results/tables/T7_timetest.csv`, `results/figures/F3_timetest.{png,pdf}`.
- Zmienione: `src/wyrocznia/metrics.py` (opcjonalny rozkład permutacji), `src/wyrocznia/plots.py`
  (F3), `configs/default.yaml` (sekcja `evaluate`), `docs/dziennik.md`, `CLAUDE.md`.
- `scripts/09_evaluate_timetest.py` jest jedynym nowym plikiem z dostępem do katalogu etykiet
  (dozwolone przez `tests/test_sealed_access.py`); moduł w `src/` ścieżki etykiet nie zna.
- Zależy od `e8-predict-t` (plik predykcji i manifest). Czas działania: minuty. Bez nowych zależności.
