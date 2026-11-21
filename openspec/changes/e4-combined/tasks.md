# Tasks: `e4-combined`

## 1. Plan przed uruchomieniem

- [ ] 1.1 Zaakceptowany przez zespół plan (`design.md` P1–P6) zacommitować przed jakimkolwiek liczeniem sond łączonych i dopisać w `docs/dziennik.md` wpis „PLAN ANALIZY — sondy łączone (e4-combined)” z hashem commitu; weryfikacja: `git log` pokazuje commit planu wcześniejszy niż jakikolwiek plik w `results/probe/combined/`

## 2. Łączenie bloków i konfiguracja

- [ ] 2.1 Sekcja `combined` w `configs/default.yaml` (zestawy A, B, C, D0, D wg P1, plik reguły, katalog wyników) + funkcja rozwijająca zestawy w listę bloków z warstwami z `layer_selection.json` (błąd przy braku pliku); weryfikacja: testy w `tests/test_combined.py` (C_k → trinuc + `pre_k` L2 `down`, B_k → `rand_k` L1; brak pliku → błąd)
- [ ] 2.2 `src/wyrocznia/combined.py`: łączenie bloków przez `probe.load_features` (gęste/rzadkie, kontrola kolejności, wartości bloków niezmienione); weryfikacja: testy na syntetycznych katalogach cech (192 gęste + 5 780 rzadkie → rzadka 5 972 kolumn, równość pierwszego bloku, zła kolejność ids → błąd)

## 3. Analizy

- [ ] 3.1 Klasa trinukleotydu z cech one-hot i AUC wewnątrz klas z bootstrapem po genach (wagi = krotność wylosowania genu), raport klas użytych/pominiętych; weryfikacja: testy — zgodność z naiwnym liczeniem par na małych danych, OOF trinukleotydu → dokładnie 0,5, klasy jednoetykietowe pominięte
- [ ] 3.2 Analiza przyrostu Q1–Q3 na wspólnej macierzy bootstrapu (`boot_auc_matrix` + `pair_aggregate`), Holm dla {Q1, Q2}, etykiety D5, flaga niezgodnych seedów; weryfikacja: testy syntetyczne (blok z niezależnym sygnałem → CI Δ > 0; blok szumu → CI zawiera 0; Holm na znanych p)

## 4. Skrypt i uruchomienie

- [ ] 4.1 `scripts/07c_combined.py --config`: sondy zestawów (pomija istniejące wyniki, A z istniejącego OOF), zapis OOF, `combined.json`, `meta.json`, T3; bez odczytu cech/etykiet T; weryfikacja: test end-to-end na małych danych syntetycznych (komplet wierszy T3, pliki istnieją), `test_sealed_access` zielony, `pytest -q` całego projektu zielony
- [ ] 4.2 Uruchomienie na `S_main` z domyślną konfiguracją; weryfikacja: T3 ma 11 wierszy (A, D0, B_0–2, C_0–2, D_0–2), `combined.json` zawiera Q1–Q3 i AUC wewnątrz klas, czas sond zapisany w logu

## 5. Wyniki i dokumentacja

- [ ] 5.1 Wpis w `docs/dziennik.md`: liczby Q1–Q3 i AUC wewnątrz klas z CI, etykiety D5, odczyt wg reguł P6 (bez reinterpretacji), status „eksploracyjne”; „Stan projektu” w CLAUDE.md; weryfikacja: liczby w dzienniku równe `combined.json`
- [ ] 5.2 `results/probe/combined/` i T3 w Git (bez `features/`); weryfikacja: `git status` czysty po commicie, brak plików z `data/`, `checkpoints/`, `features/`

## Workflow follow-up

- Decyzja zespołu przed `e4-prereg`: czy dodać hipotezę wtórną „trinuc + pre > trinuc + rand na T”.
- Ewentualne uzupełnienie `docs/teoria.html` (rozdział „Wyniki”) liczbami z `combined.json` z atrybutami `data-src`.
- `/opsx:archive e4-combined` i commit na prośbę użytkownika.
