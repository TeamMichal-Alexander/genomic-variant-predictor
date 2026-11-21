## Why

Dostrojony model `pre` (0,568, `e5-finetune`) i sonda `pre` L2 `down` (0,558) nadal przegrywają
z trinukleotydem (0,582). Badanie po E5 (dziennik 2026-11-21) wskazało tanią do sprawdzenia
przyczynę: model jest przyczynowy, więc stan w pozycji wariantu (256) **nie widzi prawego sąsiada**
(257), a pooling `down` uśrednia Δ po 256 pozycjach i rozmywa sygnał najbliższego otoczenia.
Zanim zespół zdecyduje o kosztownym etapie 1 (nowa głowa + dostrajanie, ~10 h na model), sprawdzamy
na sondach liniowych, **czy lepszy odczyt reprezentacji** (pozycja wariantu + najbliżsi sąsiedzi
+ przebieg po nici komplementarnej, RC) w ogóle daje więcej informacji. Przy okazji weryfikujemy
dwa twierdzenia z badania, od których zależy interpretacja: co niesie trinukleotyd (CpG vs typ
zamiany) i czy odwrócony znak LLR to mutowalność.

Status: **eksploracyjne** (wyniki `S_main` znamy). Plan, rejestr prób i reguła „idziemy dalej / nie”
są commitowane w `design.md` **przed** pierwszym uruchomieniem. Zbiór T nietknięty.

## What Changes

- **Ekstrakcja rozszerzona** (tylko `S_main`, warstwa z reguły D3 dla każdego modelu: `pre` L2,
  `rand` L1): Δ ALT − REF na pozycjach 257–259 („near”) z przebiegu do przodu oraz przebieg po
  oknach RC (wariant na indeksie 255): Δ `site` i `down` RC + LLR w pozycji wariantu RC. Sześć
  modeli (`pre_s0…s2`, `rand_s0…s2`), zapis w `features/<tag>/`.
- **Rejestr 4 prób (Z1–Z4)** — połączenia bloków cech dla sondy (ten sam protokół §12, bez zmian
  hiperparametrów): Z1 `site`+`down`, Z2 + near, Z3 przód + RC, Z4 wszystko. Żadnych prób spoza
  rejestru.
- **Analiza** na wspólnych próbach bootstrapu po genach: Z − sonda `down` (Holm po 4 próbach),
  Z − trinuc, `pre` − `rand` dla każdej próby (średnia 3 seedów), AUC wewnątrz klas trinuc × fold.
- **Diagnostyka bez statusu próby:** (a) dwukierunkowy LLR zero-shot (przód + RC) i AUC wewnątrz
  klas trinuc; (b) skąd siła trinukleotydu — AUC OOF częstości klasy dla: flagi CpG, tranzycja/
  transwersja, 12 typów zamiany, 192 klasy trinuc.
- **Reguła przejścia do etapu 1** zapisana z góry (design S5).
- **Nowy skrypt** `scripts/07e_stage0.py --config [--extract-only]` → `results/probe/stage0/`
  (OOF, `stage0.json`, `meta.json`) i `results/tables/T5_stage0.csv`; sekcja `stage0` w configu.

**Poza zakresem:** zbiór T, `results/prereg.json`, dostrajanie, nowa głowa (etap 1 = osobna
zmiana), phyloP / nowe dane / nowe zależności (etap 2 — decyzja zespołu), wybór warstwy dla nowych
poolingów (warstwa z istniejącej reguły D3, bez przeglądu).

## Capabilities

### New Capabilities
- `bidirectional-variant-features`: rozszerzony odczyt reprezentacji wariantu (pozycje za
  wariantem, przebieg RC, dwukierunkowy LLR), sondy na rejestrze połączeń tych bloków, analiza
  względem sondy `down` i trinukleotydu oraz diagnostyka źródła sygnału trinukleotydu.

### Modified Capabilities
(brak — istniejąca ekstrakcja `05_extract.py` i jej pliki pozostają bez zmian)

## Impact

- Nowy kod: `src/wyrocznia/stage0.py`, `scripts/07e_stage0.py`, `tests/test_stage0.py`.
- Wykorzystanie bez zmian: `extract.load_model`, `genome.reverse_complement`, `probe.run_probe`,
  `analysis.boot_auc_matrix` / `pair_aggregate` / `holm`, `combined.within_group_auc`,
  `metrics.classify_effect`.
- Config: nowa sekcja `stage0`; istniejące hiperparametry bez zmian.
- Dane: ~6 × 75 MB nowych cech w `features/` (nie w Git). Czas: ekstrakcja ~40 min MPS,
  sondy kilka godzin CPU (z wznawianiem).
