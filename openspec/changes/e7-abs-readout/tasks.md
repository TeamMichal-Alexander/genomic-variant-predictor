# Tasks: `e7-abs-readout`

## 1. Plan przed uruchomieniem

- [x] 1.1 Plan (`design.md` R1–R7, rejestr A1–A3, reguła R5) zacommitować przed jakąkolwiek ekstrakcją i sondą w repozytorium; wpis „PLAN — odczyt bezwzględny” w `docs/dziennik.md` z hashem commitu oraz wpis z eksploracji 2026-11-22 (rozkład „między klasami”, strata LM na eksonach, audyt przecieku, domieszka kodonu start, nieścisłość cytatu BEND); weryfikacja: commit planu wcześniejszy niż `features/*/S_main_abs_*` i `results/probe/abs/`

## 2. Ekstrakcja

- [ ] 2.1 Sekcja `abs_readout` w `configs/default.yaml` (reguła warstwy, seedy, pozycje, rejestr A1–A3, sondy pomocnicze, siatka wrażliwości, progi reguły, katalog) + odczyt z kontrolą kluczy i nazw bloków; weryfikacja: testy na domyślnym configu, brakującym kluczu, bloku i próbie spoza rejestru
- [ ] 2.2 `src/wyrocznia/absread.py`: ekstrakcja h(REF), h(ALT) w pozycjach 255–257 z kontrolą przyczynowości i zgodności z `site`, zapis i odczyt z kontrolą ids; weryfikacja: testy na małym modelu — ALT − REF w 256 równe `extract_pairs().site`, stany w 255 równe, wynik niezależny od wielkości partii, błąd przy złej kolejności ids
- [ ] 2.3 `scripts/07f_abs_readout.py --extract-only` dla 6 modeli; weryfikacja: pliki z 36 893 wierszami, log z `causal_max` i maks. różnicą względem `site`

## 3. Sondy i analiza

- [ ] 3.1 Budowa macierzy A1–A3 i sond pomocniczych M, K, W + 36 sond z wznawianiem (`run_state.json`); weryfikacja: test wymiarów (A3 = 1 024, K = 1 216), test pominięcia gotowych, test że W używa własnej siatki, a `probe.C_grid` się nie zmienia
- [ ] 3.2 Analiza R5 (P1 z Holmem, P2, P3, seedy 1–2 osobno, trzy rozkłady AUC), reguła, porównania pomocnicze; weryfikacja: testy na danych syntetycznych — reguła na znanych liczbach (oba scenariusze), komplet kluczy, AUC średniej klasy liczone w obrębie foldu; `pytest -q` całego projektu zielone
- [ ] 3.3 Pełne uruchomienie; weryfikacja: 36 plików OOF po 36 893 wierszy, `abs.json`, `meta.json`, `results/tables/T6_abs_readout.csv`

## 4. Wyniki i dokumentacja

- [ ] 4.1 Wpis w `docs/dziennik.md`: P1–P3, seedy 1–2, sondy M/K/W, wynik reguły R5 (bez reinterpretacji), status „eksploracyjne”, lista decyzji dla zespołu (ścieżka prereg, kodon start); „Stan projektu”, tabela modułów, lista testów i polecenie `07f` w CLAUDE.md; weryfikacja: liczby w dzienniku równe `abs.json`
- [ ] 4.2 Commit `results/probe/abs/`, T6, kodu i dokumentacji (bez `features/`, `checkpoints/`, `data/`); weryfikacja: `git status` czysty, brak plików z zabronionych katalogów

## Workflow follow-up

- Decyzja zespołu po wynikach: nowy odczyt jako hipoteza wtórna na T albo poprawka planu (§10, §13.3) → `e4-prereg`.
- Decyzja zespołu: warianty kodonu start / nonsense w `S_main` (filtr F4) — zmiana danych = nowy tag.
- `/opsx:archive e7-abs-readout` na prośbę użytkownika.
