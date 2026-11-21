## Why

Sonda liniowa na zamrożonym modelu (`pre` L2 `down`, AUC 0,558) nie potrafi wydobyć nieliniowych
kombinacji kontekstu (np. „C z lewej + C>T + G z prawej”), które trinukleotyd podaje wprost — sondy
łączone pokazały, że informacja w modelu jest, ale zamrożona reprezentacja + sonda liniowa jej nie
wyczerpują. Dostrajanie (fine-tuning) całej sieci na etykietach B/P odpowiada na dwa pytania:
ile da się wydobyć, gdy sieć uczy się razem z głową, i **czy pretraining na genomie pomaga
dostrajaniu** (dostrojony `pre` vs dostrojony `rand` — przedłużenie H1).

Status: **eksploracyjne**, tylko `S_main`, 1 seed (decyzja członka zespołu 2026-11-21: badanie,
1 seed, obcięcie sieci). Plan, hiperparametry dostrajania i reguły interpretacji zapisujemy w
`design.md` i commitujemy przed pierwszym uruchomieniem.

## What Changes

- **Model do dostrajania:** checkpoint `pre_s0` (pełny trening) albo `rand_s0` (krok 0), **obcięty do
  osadzenia + 3 pierwszych bloków** (pik sond na warstwach 2–4), z głową: Δ = h_ALT − h_REF po bloku 3,
  średnia po pozycjach wariant…koniec okna (`down`, jak w sondzie), LayerNorm, liniowa warstwa → logit.
- **Protokół:** te same 5 foldów genowych co sondy; w każdym zewnętrznym foldzie: uczenie na 4
  foldach, z czego jeden (wyznaczony z góry) jest walidacją do wczesnego zatrzymania; predykcje OOF
  tylko na foldzie testowym. Hiperparametry stałe (bez przeglądu), wspólne dla `pre` i `rand`.
- **Pomiar czasu przed pełnym przebiegiem** z zapisaną z góry regułą awaryjną (mniej epok), żeby
  zmieścić się w budżecie ~6–8 h na M1 dla `pre` + `rand`.
- **Analiza:** AUC z bootstrapem po genach, Δ = FT(`pre`) − FT(`rand`) (pytanie główne F2), porównania
  opisowe z sondą `pre_s0` L2, trinukleotydem i zestawem C_0 z `e4-combined`, diagnostyka „AUC wewnątrz
  genów” i „wewnątrz klas trinukleotydu × fold” (wykrycie uczenia się genu zamiast mutacji).
- **Nowy moduł** `src/wyrocznia/finetune.py`, skrypt `scripts/07d_finetune.py`, sekcja `finetune` w
  `configs/default.yaml`, testy `tests/test_finetune.py`.
- **Wyniki:** `results/finetune/` (OOF, `finetune.json`, krzywe uczenia, `meta.json`), tabela
  `results/tables/T4_finetune.csv`; modele foldów w `checkpoints/ft_*` (nie w Git).

**Poza zakresem:** zbiór T i jakiekolwiek predykcje dla T; zapis do `results/prereg.json` (jeśli
zespół zechce sprawdzić dostrajanie na T, potrzebna osobna decyzja przed `e4-prereg`); seedy 1–2;
przegląd hiperparametrów dostrajania, liczby bloków lub poolingu; augmentacja odwrotnym komplementem;
zmiany pretrainingu.

## Capabilities

### New Capabilities
- `variant-finetuning`: dostrajanie obciętego modelu DNA na etykietach B/P z foldami genowymi,
  wczesnym zatrzymaniem na wewnętrznej walidacji, predykcjami OOF i analizą FT(`pre`) vs FT(`rand`).

### Modified Capabilities
<!-- brak: sondy, metryki i ekstrakcja bez zmian wymagań -->

## Impact

- Kod: nowy `src/wyrocznia/finetune.py` (obcięcie modelu, głowa na Δ, pętla uczenia z akumulacją,
  wczesne zatrzymanie, OOF), `scripts/07d_finetune.py`, `tests/test_finetune.py`; korzysta z
  `extract.load_model`, `utils.get_device`/`set_seed`, `metrics`, `analysis.pair_aggregate`,
  `combined.WithinGroupAUC`.
- Konfiguracja: nowa sekcja `finetune` (nowe hiperparametry nowego eksperymentu; istniejące
  `model`/`train`/`probe` bez zmian).
- Dane: `data/processed/S_main.parquet`, `windows_S.npy`, checkpointy `pre_s0`, `rand_s0`; nic z T.
- Obliczenia: MPS, szacunkowo ~3 h na model (3 bloki × 3 epoki × 5 foldów) — do potwierdzenia
  pomiarem; `checkpoints/ft_*` ~5 × 2 × 13 MB.
