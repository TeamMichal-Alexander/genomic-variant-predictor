## 0. Plan analizy (warunek wstępny)

- [ ] 0.1 Commit wpisu „PLAN ANALIZY S_main” w `docs/dziennik.md` razem z tą propozycją — **przed** jakąkolwiek sondą na `features/pre_*` / `rand_*`; sprawdzenie: `git log` pokazuje commit planu wcześniejszy niż jakiekolwiek wyniki modeli w `results/probe/`

## 1. Siatka C (plan D1)

- [ ] 1.1 `configs/default.yaml` `probe.C_grid` → `[1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]` (komentarz: decyzja zespołu 2026-11-15, plan D1); `probe.C_GRID` + test zgodności; TECHNICAL §12 p. 4 i §18; sprawdzenie: `pytest -q`
- [ ] 1.2 Flaga `C_edge_folds` w `run_probe` i kolumna w `summary.csv` (TDD); sprawdzenie: test z wymagania „Flaga C na krawędzi siatki”
- [ ] 1.3 Przenieść obecne wyniki baseline'ów do `results/probe/sensitivity/c_grid_v1/`; sprawdzenie: pliki tam, `results/probe/summary.csv` usunięty przed nowym przebiegiem

## 2. `metrics.py` (TDD)

- [ ] 2.1 Testy + `paired_bootstrap_multi` (K = 1 ≡ `paired_bootstrap`; K = 3 średnia Δ_k)
- [ ] 2.2 Testy + `simultaneous_ci` (pokrycie ≈ 5% w symulacji; nie węższy niż pojedynczy)
- [ ] 2.3 Testy + `classify_effect` (4 etykiety + seedy niezgodne)

## 3. `analysis.py` (TDD, dane syntetyczne)

- [ ] 3.1 `boot_auc_matrix` (te same próby co `GeneBootstrap`; zgodność kolumny z `bootstrap_auc`)
- [ ] 3.2 `select_layer` (remis ≤ 0,005 → najwcześniejsza), moda C
- [ ] 3.3 H1: agregacja seedów + flaga SD > SE + CI rozszerzony; krzywa 1–6 z jednoczesnym CI; L0 kontrola; (i) i (ii) — test „równe maksimum na różnych warstwach → CI (ii) zawiera 0”
- [ ] 3.4 H2: per seed vs L0, wtórnie vs trinuc, Holm, flaga L0 pre vs rand
- [ ] 3.5 LLR: AUC −LLR, średnia ± SD; test znaku
- [ ] 3.6 Docstringi po polsku (dlaczego jednoczesny CI, dlaczego (ii) liczone w każdym powtórzeniu)

## 4. Wykres i skrypt

- [ ] 4.1 `plots.py` F1 (TDD: pliki PNG 300 dpi + PDF z danych syntetycznych)
- [ ] 4.2 `scripts/07b_layers_s.py`: baseline'y → 84 sondy (pomijanie gotowych) → analiza → `h1_h2.json`, `layer_selection.json`, `T2_probe.csv`, `F1_layers.*`; test pominięcia przy ponownym uruchomieniu

## 5. Uruchomienie i interpretacja

- [ ] 5.1 `pytest -q` (bez regresji) przed uruchomieniem
- [ ] 5.2 Uruchomienie na `S_main`; sprawdzenie: 86 wierszy T2, flaga L0 i flagi krawędzi C sprawdzone, czas zapisany
- [ ] 5.3 Wpis w dzienniku: wyniki H1/H2/LLR z etykietami D5, scenariusz z planu, kandydat warstwy do prereg — **bez zmian planu**; ewentualne odstępstwa jako osobny wpis „PO obejrzeniu wyników”
- [ ] 5.4 TECHNICAL §14.3–14.4 (odesłanie do planu D2–D4), §16; `CLAUDE.md` „Stan projektu”

## Workflow follow-up

- `/opsx:archive e4-probe-layers`, commit (kod + `results/`; decyzja o 84 plikach OOF w Git przed commitem).
- Następna zmiana: `e4-prereg` — `results/prereg.json` wg reguły D3, osobne kolumny per seed w `08`, commit + tag `prereg` (K3).
