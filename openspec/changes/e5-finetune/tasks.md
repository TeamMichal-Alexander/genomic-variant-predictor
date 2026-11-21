# Tasks: `e5-finetune`

## 1. Plan przed uruchomieniem

- [ ] 1.1 Plan (`design.md` FT1–FT7) zacommitować przed jakimkolwiek dostrajaniem na `S_main` i dopisać w `docs/dziennik.md` wpis „PLAN — dostrajanie (e5-finetune)” z hashem commitu; weryfikacja: commit planu wcześniejszy niż jakikolwiek plik w `results/finetune/` i `checkpoints/ft_*`

## 2. Model do dostrajania

- [ ] 2.1 Sekcja `finetune` w `configs/default.yaml` (FT2, FT4: bloki, epoki, partia, lr sieci/głowy, rozgrzewka, decay, budżet, reguła awaryjna, katalogi) + odczyt z kontrolą kluczy; weryfikacja: test na domyślnym configu i błąd przy brakującym kluczu
- [ ] 2.2 `src/wyrocznia/finetune.py`: model obcięty do `n_blocks` z checkpointu (`extract.load_model`) + głowa na Δ `down` (LayerNorm + Linear); weryfikacja: testy — Δ przed dostrajaniem równe `down` warstwy n z `extract.extract_pairs` (tolerancja float32), przyczynowość (stany przed wariantem równe dla REF/ALT), liczba bloków i parametrów

## 3. Uczenie i protokół foldów

- [ ] 3.1 Pętla uczenia: pary REF/ALT z `windows_S` + `alt`, mikropartie z akumulacją, AdamW z dwiema grupami lr (sieć/głowa) i decay tylko dla `Linear`, rozgrzewka + liniowy spadek, BCE z `pos_weight`, przycinanie gradientu; weryfikacja: testy na danych syntetycznych (etykieta zależna od litery ALT → AUC OOF > 0,7; strata maleje; dwa przebiegi z tym samym ziarnem na CPU → identyczne predykcje)
- [ ] 3.2 Protokół foldów FT3: walidacja (k + 1) mod 5, wybór epoki (remis → wcześniejsza), OOF tylko dla foldu k, zapis modelu foldu i krzywych; weryfikacja: testy rozłączności (uczenie/walidacja/test parami rozłączne i genowo rozłączne), wyboru epoki na znanym ciągu AUC, kompletności OOF

## 4. Pomiar czasu i uruchomienie

- [ ] 4.1 `scripts/07d_finetune.py --config [--measure]`: tryb pomiaru (30 kroków + 1 ewaluacja na MPS → prognoza dla `pre` + `rand`, liczba epok wg FT4, bez liczenia AUC); weryfikacja: test reguły awaryjnej (prognoza > budżet dla 3 epok, ≤ dla 2 → 2 epoki) i uruchomienie pomiaru z zapisem prognozy w logu
- [ ] 4.2 Analiza FT5 w module (macierz AUC z bootstrapu, F1–F3, AUC wewnątrz genów i klas trinuc × fold, flaga „sygnał genu”) + zapis OOF, `finetune.json`, `meta.json`, T4; bez odczytu T; weryfikacja: test end-to-end na małych danych syntetycznych (pliki, komplet kluczy, OOF z pełną liczbą wierszy), `test_sealed_access` i `pytest -q` całego projektu zielone
- [ ] 4.3 Pełne uruchomienie dla `pre_s0` i `rand_s0` na `S_main` (w tle, z logiem); weryfikacja: OOF obu modeli po 36 893 wierszy, `finetune.json` z F1–F3, wybranymi epokami, czasem i liczbą epok

## 5. Wyniki i dokumentacja

- [ ] 5.1 Wpis w `docs/dziennik.md`: liczby F1–F3 i diagnostyki z CI, odczyt wg FT6 (bez reinterpretacji), status „eksploracyjne, 1 seed”; „Stan projektu” w CLAUDE.md; weryfikacja: liczby w dzienniku równe `finetune.json`
- [ ] 5.2 `results/finetune/` i T4 w Git (bez `checkpoints/`, `features/`, `data/`); weryfikacja: `git status` czysty po commicie, brak plików z zabronionych katalogów

## Workflow follow-up

- Decyzja zespołu przed `e4-prereg`: czy dostrajanie ma być hipotezą wtórną na T (wymagałoby osobnej zmiany z predykcjami dla T).
- Ewentualnie seedy 1–2 jako osobna zmiana, jeśli wynik F2 będzie obiecujący.
- `/opsx:archive e5-finetune` i commit na prośbę użytkownika.
