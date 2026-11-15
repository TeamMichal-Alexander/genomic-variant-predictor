## Why

Ekstrakcja (`e4-extract`) dała cechy 6 modeli × 7 warstw × 2 poolingi i zero-shot LLR. Teraz
odpowiadamy na pytania badawcze na `S_main`: **H1** (czy pretraining pomaga względem tych samych
wag losowych) i **H2** (czy informacja zależy od warstwy), robimy główny wykres projektu F1 („AUC vs
warstwa”) i tabelę T2, oraz wyznaczamy warstwę do prerejestracji (K3). Zespół przyjął przed
uruchomieniem **plan analizy** (`docs/dziennik.md`, wpis „PLAN ANALIZY S_main”, D1–D6); ta zmiana go
implementuje i niczego w nim nie zmienia.

## What Changes

- **Siatka C (D1, decyzja zespołu):** `probe.C_grid` → `[1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]`;
  TECHNICAL §12 p. 4 i §18. Flaga „C na krawędzi siatki” w podsumowaniu sondy i w `summary.csv`.
  Wyniki baseline'ów ze starą siatką przeniesione do `results/probe/sensitivity/c_grid_v1/`
  (analiza wrażliwości), baseline'y liczone ponownie.
- **`metrics.py` — nowe funkcje (D2, D3):**
  - wspólny sparowany bootstrap dla K par metod (te same geny w każdym powtórzeniu):
    Δ = średnia_k [AUC(A_k) − AUC(B_k)], CI, p, oraz Δ_k każdej pary z tych samych prób;
  - jednoczesny CI 95% dla wielu Δ (statystyka maksimum po warstwach);
  - klasyfikacja wyniku wg progów D5 („praktycznie istotne”, „≈”, „istotne, ale małe”,
    „nierozstrzygnięte”).
- **Nowy moduł `src/wyrocznia/analysis.py`** (czyste funkcje na tabelach OOF): reguła wyboru warstwy
  (argmax średniego AUC, remis ≤ 0,005 → najwcześniejsza), moda C, H1 (krzywa Δ_l dla warstw 1–6 z
  jednoczesnym CI, L0 jako kontrola ujemna, podsumowania (i) i (ii), Δ_k, średnia ± SD, SD vs SE),
  H2 (najlepsza warstwa vs L0 dla każdego seeda; wtórnie vs trinuc; Holm), AUC zero-shot LLR.
- **Nowy moduł `src/wyrocznia/plots.py`:** wykres F1 (AUC vs warstwa: `pre` średnia 3 seedów z CI,
  `rand`, baseline'y jako linie poziome; panel `down` główny, `site` eksploracyjny), PNG 300 dpi + PDF,
  opisy po polsku.
- **Nowy skrypt `scripts/07b_layers_s.py`:** uruchamia sondy 6 modeli × 7 warstw × 2 poolingi
  (przez funkcje `07_probe.py`/`probe.py`), potem analizę H1/H2/LLR → `results/probe/h1_h2.json`,
  `results/tables/T2_probe.csv`, `results/figures/F1_layers.{png,pdf}`,
  `results/probe/layer_selection.json` (kandydat do prereg wg reguły D3).
- **Uruchomienie** na `S_main` i wpis wyników w dzienniku z klasyfikacją wg D5 i scenariuszem.

**Poza zakresem:** zapis `results/prereg.json` i tag `prereg` (osobna zmiana `e4-prereg`, razem z
wymaganiem osobnych kolumn per seed w `08_predict_timetest.py`); test na T (E5); analizy
eksploracyjne poza `site` (AUC wewnątrz genów, `stars ≥ 2`).

## Capabilities

### New Capabilities

- `hypothesis-tests`: analiza H1 i H2 na `S_main` wg planu D2–D5: agregacja seedów, krzywa Δ po
  warstwach z jednoczesnym CI, kontrola ujemna L0, reguła wyboru warstwy do prereg, klasyfikacja
  wyników wg progów, AUC zero-shot LLR.
- `result-figures`: wykres F1 „AUC vs warstwa” i tabela T2.

### Modified Capabilities

- `evaluation-metrics`: + wspólny bootstrap dla wielu par, + jednoczesny CI, + klasyfikacja wg progów.
- `probe-runs`: + flaga „C na krawędzi siatki” w podsumowaniu; + uruchomienie wszystkich kombinacji
  jednym poleceniem.

## Impact

- **Config:** `probe.C_grid` (decyzja zespołu D1). `TECHNICAL.md` §12, §14.3–14.4 (odesłanie do
  planu), §16, §18.
- **Nowy kod:** `analysis.py`, `plots.py`, `scripts/07b_layers_s.py`, testy `test_analysis.py`,
  `test_plots.py`; rozszerzenia `metrics.py`, `probe.py`, testy.
- **Czas:** 84 sondy × ≈ 2–10 s (+ 2 baseline'y ≈ 3 min) + bootstrap ≈ kilkanaście minut na CPU.
- **Wyniki (commitowane):** `results/probe/` (84 pliki OOF ≈ 85 MB — do decyzji zespołu, czy
  wszystkie w Git; domyślnie tak, zgodnie z §3), `results/tables/T2_probe.csv`, `results/figures/F1_*`.
- **Dane:** czyta `features/`, `data/processed/S_main.parquet`; nigdy `data/sealed/`, nic z `T`.
