# Tasks: `e6-stage0-probes`

## 1. Plan przed uruchomieniem

- [ ] 1.1 Plan (`design.md` S1–S7, rejestr Z1–Z4, reguła S5) zacommitować przed jakąkolwiek nową ekstrakcją i sondą; wpis „PLAN — etap 0” w `docs/dziennik.md` z hashem commitu; weryfikacja: commit planu wcześniejszy niż pliki `features/*/S_main_s0_*` i `results/probe/stage0/`

## 2. Ekstrakcja rozszerzona

- [ ] 2.1 Sekcja `stage0` w `configs/default.yaml` (warstwy z reguły D3, rejestr Z1–Z4, katalogi) + odczyt z kontrolą kluczy i nazw zestawów; weryfikacja: testy na domyślnym configu, brakującym kluczu i zestawie spoza rejestru
- [ ] 2.2 `src/wyrocznia/stage0.py`: przebieg do przodu (`near` + kontrola zgodności z `site`) i przebieg RC (`rc_site`, `rc_down`, `rc_llr`) z kontrolą przyczynowości; weryfikacja: testy na małym modelu — Δ w 256 równe `extract_pairs().site`, RC∘RC = tożsamość i wariant RC na 255, przyczynowość w RC, `rc_llr` równe ręcznie policzonemu
- [ ] 2.3 Uruchomienie ekstrakcji dla 6 modeli (`07e_stage0.py --extract-only`); weryfikacja: pliki z 36 893 wierszami i ids w kolejności `S_main`, log z `causal_max` i maks. różnicą względem `site`

## 3. Sondy i analiza

- [ ] 3.1 Budowa macierzy zestawów Z1–Z4 + 24 sondy z wznawianiem (`run_state.json`); weryfikacja: test wymiarów (Z4 = 1 792 kolumny), test pominięcia gotowych sond
- [ ] 3.2 Analiza S4 (G1 z Holmem, G2, G3, AUC wewnątrz klas trinuc × fold), reguła S5, diagnostyka S6 (D-trinuc bez przecieku, D-LLR); weryfikacja: testy na danych syntetycznych — częstość klasy używa tylko innych foldów, reguła S5 na znanych liczbach, komplet kluczy w wyniku; `pytest -q` całego projektu zielone
- [ ] 3.3 Pełne uruchomienie (`07e_stage0.py`); weryfikacja: OOF 24 sond po 36 893 wierszy, `stage0.json`, `meta.json`, `results/tables/T5_stage0.csv`

## 4. Wyniki i dokumentacja

- [ ] 4.1 Wpis w `docs/dziennik.md`: liczby G1–G3, diagnostyka, wynik reguły S5 (bez reinterpretacji), status „eksploracyjne”; „Stan projektu”, tabela modułów, lista testów i polecenie `07e` w CLAUDE.md; weryfikacja: liczby w dzienniku równe `stage0.json`
- [ ] 4.2 Commit `results/probe/stage0/`, T5, kodu i dokumentacji (bez `features/`, `checkpoints/`, `data/`); weryfikacja: `git status` czysty, brak plików z zabronionych katalogów

## Workflow follow-up

- Jeśli reguła S5 = „etap 1 uzasadniony”: osobna zmiana `e7-finetune-head` (nowa głowa + RC, `pre`/`rand`).
- Etap 2 (phyloP jako cel pomocniczy) — decyzja zespołu: nowe dane, zależność, zmiana pytania badawczego.
- `/opsx:archive e6-stage0-probes` na prośbę użytkownika.
