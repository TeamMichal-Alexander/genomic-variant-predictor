## Why

Na `S_main` sonda na reprezentacjach `pre` (L2 `down`, AUC 0,558) przegrywa w pojedynkę z
trinukleotydem (0,582), ale porównanie „każda metoda osobno” nie mówi, czy model DNA wie coś, **czego
nie ma** w trzech literach wokół zamiany. „Słabszy w pojedynkę” nie znaczy „bezużyteczny”: informacja
może być komplementarna. Ta zmiana mierzy **przyrost informacji** z modelu ponad proste cechy i
rozkłada wynik na wkłady (które źródło cech ile wnosi). Robimy to teraz, przed `e4-prereg`, żeby
zespół mógł świadomie zdecydować, czy model łączony trafia do prerejestracji jako hipoteza wtórna
dla zbioru T.

Status metodologiczny: wyniki `S_main` pojedynczych metod już widzieliśmy, więc ta analiza jest
**eksploracyjna** (post hoc). Plan analizy (zestawy cech, warstwy, statystyki, reguły interpretacji)
zapisujemy w `design.md` i commitujemy **przed** pierwszym uruchomieniem; odstępstwa = osobny wpis
w dzienniku.

## What Changes

- **Łączenie bloków cech** w jedną macierz z kontrolą kolejności wariantów (każdy blok przez
  istniejące `load_features`), gęste i rzadkie, bez zmiany protokołu sondy (§12: ta sama regresja
  logistyczna, `class_weight="balanced"`, foldy genowe, zagnieżdżony wybór C z tej samej siatki).
- **Zestawy cech ustalone z góry** (warstwy z reguły D3, `results/probe/layer_selection.json`):
  - A: trinukleotyd (istniejący wynik),
  - B_k: trinukleotyd + `rand_k` (L1 `down`), k = 0, 1, 2,
  - C_k: trinukleotyd + `pre_k` (L2 `down`),
  - D0: trinukleotyd + k-mery; D_k: trinukleotyd + k-mery + `pre_k` (wtórne).
- **Analiza przyrostu** na wspólnych próbach bootstrapu po genach: Q1 = C − A („czy model dodaje coś
  do trinukleotydu”), Q2 = C − B („czy to zasługa pretrainingu”), Q3 = D − D0 (wtórne), z CI, p,
  korektą Holma dla Q1–Q2 i etykietami efektu wg progów D5.
- **AUC wewnątrz klas trinukleotydu** (bez nowych sond, na istniejących OOF): AUC liczone tylko z par
  P–B o identycznym kontekście i zamianie — dla `pre`, `rand` i k-merów; trinukleotyd daje tu z
  definicji 0,5 (kontrola). Porównanie `pre` − `rand` z CI.
- **Nowy skrypt** `scripts/07c_combined.py --config` → `results/probe/combined/` (OOF łączonych
  sond, `combined.json`, `meta.json`) oraz tabela `results/tables/T3_combined.csv`.
- **Sekcja `combined` w `configs/default.yaml`** z definicjami zestawów (bez zmian hiperparametrów
  sondy ani modelu).
- **Uruchomienie** na `S_main`, wpis wyników w dzienniku z klasyfikacją wg reguł zapisanych w
  `design.md`.

**Poza zakresem:** jakiekolwiek liczenie na zbiorze T i zapis `results/prereg.json` (osobna zmiana
`e4-prereg`; decyzja zespołu, czy dodać hipotezę wtórną „C > B na T”); dostrajanie wag bloków,
inne warstwy lub poolingi niż z reguły D3; cecha „liczba wariantów genu” w modelu łączonym (zostaje
osobnym punktem odniesienia); stacking na OOF jako analiza główna; zmiany modelu językowego.

## Capabilities

### New Capabilities
- `combined-probing`: sondy na połączonych blokach cech, analiza przyrostu informacji (Q1–Q3) i AUC
  wewnątrz klas trinukleotydu na `S_main`, z zapisem OOF, podsumowania i tabeli T3.

### Modified Capabilities
<!-- brak: sonda, metryki i testy hipotez H1/H2 bez zmian wymagań; nowa analiza korzysta z nich -->

## Impact

- Kod: nowy moduł `src/wyrocznia/combined.py` (łączenie bloków, klasa trinukleotydu, AUC wewnątrz
  grup, analiza Q1–Q3), nowy skrypt `scripts/07c_combined.py`, nowe testy `tests/test_combined.py`;
  wykorzystuje bez zmian `probe.run_probe`, `probe.load_features`, `metrics`, `analysis.pair_aggregate`.
- Konfiguracja: nowa sekcja `combined` w `configs/default.yaml`.
- Wyniki: `results/probe/combined/`, `results/tables/T3_combined.csv` (commitowane, małe).
- Dane: czyta tylko `features/` i tabelę `S_main`; żadnego dostępu do `data/sealed/` ani do cech T.
- Obliczenia: CPU, ~10 sond (k-mery najwolniejsze), bez treningu modelu językowego.
- Dokumentacja: dziennik, „Stan projektu” w CLAUDE.md; ewentualne uzupełnienie `docs/teoria.html`
  osobno, po przeglądzie wyników.
