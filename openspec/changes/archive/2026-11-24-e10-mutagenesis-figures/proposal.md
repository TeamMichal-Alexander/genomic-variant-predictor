## Why

Test czasowy jest policzony (K4). Z etapu E6 zostają: mutageneza in silico (TECHNICAL §15)
i wykresy F2, F4, F5, F6 (§16). Eksploracja 2026-11-24 pokazała, że wykresy to mechanika, ale
mutageneza ma trzy luki, które trzeba zamknąć przed kodem:

- wybór 20 wariantów wymaga etykiet pojedynczych wariantów T, a dostęp do katalogu etykiet mają
  tylko skrypty 02 i 09 (`tests/test_sealed_access.py`);
- §15 mówi „po 5 TP, TN, FP, FN”, ale nie mówi **które** — wybór „na oko” byłby dopasowaniem
  obrazków;
- metoda główna ma na T AUC 0,546 i nie różni się od modelu losowego (H1-T niepotwierdzona),
  a jej wyniki leżą w wąskim zakresie (SD 0,076). Sama mapa wrażliwości takiej sondy niewiele
  mówi — potrzebna jest kontrola na modelu losowym i skala odniesienia.

Dodatkowo kształt mapy jest częściowo wyznaczony przez konstrukcję cechy (model przyczynowy,
pooling `down`), co trzeba zapisać z góry, żeby asymetrii nie tłumaczyć biologią.

Status całej zmiany: **opisowy / ilustracyjny** — bez hipotez i werdyktów. Niczego nie zmienia
w prerejestracji, aneksie, predykcjach ani wynikach testu czasowego.

## What Changes

- **Wybór wariantów** — nowy tryb `scripts/09_evaluate_timetest.py --select-mutagenesis` (jedyny
  skrypt z dostępem do etykiet): po tych samych kontrolach co ewaluacja losuje z ustalonym
  ziarnem po 5 wariantów TP, TN, FP, FN metody głównej, najwyżej jeden na gen, i zapisuje
  `results/mutagenesis/selected.csv`. Reguła zapisana przed losowaniem.
- **Mutageneza** — `src/wyrocznia/mutagenesis.py`, `scripts/10_mutagenesis.py`: dla każdego
  wybranego wariantu zamiana litery w pozycjach ±50 wokół wariantu jednocześnie w REF i ALT,
  wynik sondy głównej z zapisanych współczynników (bez uczenia), `Δscore`. **To samo dla modelu
  losowego** (sondy `rand_same`) jako kontrola. Kontrola poprawności: wynik bazowy równy wynikowi
  z pliku predykcji.
- **Podsumowanie liczbowe**: krzywa `max_b |Δscore|` względem odległości dla `pre` i `rand`,
  osobno lewa i prawa strona, w skali rozrzutu wyników na T.
- **Wykresy**: F2 (ROC na `S_main`), F4 (macierze pomyłek `S_main` i T), F5 (krzywe uczenia,
  3 seedy), F6 (mapy mutagenezy + wykres zbiorczy) — `scripts/11_figures.py` dla F2, F4, F5;
  F6 rysuje skrypt mutagenezy. Dane krzywych uczenia zapisane w `results/`, bo logi treningu nie
  są w repozytorium.
- **Zapisane z góry zasady interpretacji** (design M5): co wynika z konstrukcji cechy, a co jest
  obserwacją.

**Poza zakresem:** mutageneza dla odczytu bezwzględnego A3 i innych sond; nowe hipotezy;
zmiana wyników testu czasowego; `docs/teoria.html`; `run_all`; sprawozdanie.

## Capabilities

### New Capabilities

- `in-silico-mutagenesis`: wybór wariantów według zapisanej reguły, mapy wrażliwości sondy
  głównej na zamiany liter wokół wariantu, kontrola na modelu losowym i podsumowanie w skali wyników.

### Modified Capabilities

- `result-figures`: dochodzą wymagania dla wykresów F2, F4, F5 i F6.

## Impact

- Nowe pliki: `src/wyrocznia/mutagenesis.py`, `scripts/10_mutagenesis.py`,
  `scripts/11_figures.py`, `tests/test_mutagenesis.py`; `results/mutagenesis/*`,
  `results/figures/F2_*`, `F4_*`, `F5_*`, `F6_*`, `results/tables/F5_learning_curve.csv`.
- Zmienione: `scripts/09_evaluate_timetest.py` (tryb wyboru wariantów), `src/wyrocznia/plots.py`,
  `configs/default.yaml` (sekcje `mutagenesis`, `figures`), `tests/test_plots.py`,
  `docs/dziennik.md`, `CLAUDE.md`.
- `results/mutagenesis/selected.csv` zawiera etykiety 2026 dla 20 wariantów T (wymaga tego §15;
  dane publiczne ClinVar). Pozostałe etykiety T nie trafiają do repozytorium.
- Czas: mutageneza ok. 5–10 min na MPS (szacunek: ~6 000 par okien na model × 6 modeli), wykresy
  — sekundy. Bez nowych zależności.
