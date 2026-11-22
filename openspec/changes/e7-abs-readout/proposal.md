## Why

Sonda na Δ `down` (`pre` L2: 0,558) przegrywa z trinukleotydem (0,582), a etap 0 (`e6-stage0-probes`)
pokazał, że dołożenie kolejnych bloków Δ nie wystarcza. Eksploracja po E6 (2026-11-22, poza
rejestrem, 1 seed) wskazała przyczynę w **odczycie**, nie w modelu: Δ = h(ALT) − h(REF) odejmuje
wspólny kontekst, a sygnał trinukleotydu siedzi właśnie w kontekście (sami sąsiedzi bez REF/ALT:
0,560) i jest nieliniowy (addytywny one-hot 0,566 vs 0,587). Sonda Δ prawie nie szereguje klas
trinuc (AUC „między klasami” 0,526). Sonda na **bezwzględnych** stanach REF i ALT w pozycjach
256–257 dała dla `pre_s0` 0,602 (trinuc +0,020 [+0,009; +0,030]; `rand_s0` 0,579). Niezależny audyt
nie znalazł przecieku ani różnic protokołu.

Te liczby pochodzą z jednego seeda i z wariantów odczytu dobranych po obejrzeniu wyników. Zanim
zespół zdecyduje, czy i jak wpisać nowy odczyt do prerejestracji, potrzebne jest **potwierdzenie
na trzech seedach według planu zapisanego z góry**.

Status: **eksploracyjne** (wyniki `S_main` znamy; seed 0 widziany w eksploracji, seedy 1–2 nie).
Plan, rejestr prób i reguła są commitowane w `design.md` przed pierwszym uruchomieniem. Zbiór T
nietknięty; `results/prereg.json`, §10 i kandydat L2 `down` bez zmian.

## What Changes

- **Ekstrakcja stanów bezwzględnych** (tylko `S_main`, warstwa z reguły D3: `pre` L2, `rand` L1):
  h(REF) i h(ALT) w pozycjach 255, 256, 257 dla 6 modeli, z kontrolą zgodności z istniejącym
  `site` i kontrolą przyczynowości; zapis w `features/<tag>/`.
- **Rejestr 3 prób (A1–A3)**, protokół sondy §12 bez zmian: A1 REF@257, A2 REF+ALT@257,
  A3 REF+ALT@256,257 — każda dla `pre_s0…s2` i `rand_s0…s2` (18 sond).
- **Sondy pomocnicze (bez statusu próby):** REF@255 („samo miejsce”, wariantu jeszcze nie widać),
  trinuc + A3 (czy nowy odczyt wnosi coś ponad znane 0,610), A3 z siatką C rozszerzoną w górę
  (analiza wrażliwości — `rand` w eksploracji stał na górnej krawędzi siatki).
- **Analiza** na wspólnych próbach bootstrapu po genach (średnia 3 seedów): A − trinuc (Holm po 3
  próbach), A(`pre`) − A(`rand`), A − sonda `down`; osobno średnia seedów 1–2 (niewidzianych);
  AUC wewnątrz genów, wewnątrz klas trinuc × fold i „między klasami”.
- **Reguła „potwierdzone / niepotwierdzone”** zapisana z góry (design R5).
- **Nowy skrypt** `scripts/07f_abs_readout.py --config [--extract-only]` → `results/probe/abs/`
  i `results/tables/T6_abs_readout.csv`; sekcja `abs_readout` w configu.
- **Wpis w dzienniku** z wynikami eksploracji i audytu (w tym domieszka wariantów kodonu start
  w `S_main` — do decyzji zespołu, bez zmiany filtrów).

**Poza zakresem:** zbiór T, `results/prereg.json`, zmiana §10 / głównej sondy (decyzja zespołu po
wynikach), filtry ClinVar, ponowny pretraining, sondy nieliniowe, wybór warstwy.

## Capabilities

### New Capabilities
- `absolute-state-readout`: odczyt bezwzględnych stanów ukrytych REF i ALT przy wariancie, sondy
  na zamkniętym rejestrze połączeń tych stanów oraz analiza względem trinukleotydu, modelu
  losowego i sondy Δ.

### Modified Capabilities
(brak — istniejąca ekstrakcja, sondy i ich pliki pozostają bez zmian)

## Impact

- Nowy kod: `src/wyrocznia/absread.py`, `scripts/07f_abs_readout.py`, `tests/test_absread.py`.
- Wykorzystanie bez zmian: `extract.load_model`, `probe.run_probe`, `analysis.boot_auc_matrix` /
  `pair_aggregate` / `holm`, `combined.within_group_auc`, `metrics.classify_effect`, wzorzec
  wznawiania z `stage0.run_attempts`.
- Config: nowa sekcja `abs_readout` (w tym własna siatka C analizy wrażliwości); `probe.C_grid`
  i pozostałe hiperparametry bez zmian.
- Dane: ~6 × 115 MB nowych cech w `features/` (nie w Git). Czas: ekstrakcja ~35 min MPS, 36 sond
  ~1–1,5 h CPU (z wznawianiem).
