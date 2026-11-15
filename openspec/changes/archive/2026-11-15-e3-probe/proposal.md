## Why

E2 jest zakończony (`pre_s0…s2`, `rand_s0…s2`), a `metrics.py` jest gotowy. Brakuje ogniwa, które
z reprezentacji (albo cech baseline'ów) robi wynik: **sondy** z TECHNICAL §12, czyli regresji
logistycznej z walidacją krzyżową po genach, dającej predykcje out-of-fold dla każdego wariantu
`S_main`. Bez niej nie da się odpowiedzieć na H1/H2 (E4) ani policzyć baseline'ów (`e3-baselines`).
Sonda musi być gotowa i przetestowana **zanim** pojawią się prawdziwe cechy, bo każdy błąd w
podziale danych (przeciek między foldami) zawyżyłby wszystkie wyniki projektu.

## What Changes

- **Nowy moduł `src/wyrocznia/probe.py`** (§12), funkcje na tablicach, bez czytania plików:
  - dla macierzy cech `X` (gęstej albo rzadkiej), etykiet, genów i foldów z `S_main`: dla każdego
    foldu k trening na foldach ≠ k, predykcja foldu k → **predykcje OOF** dla wszystkich wariantów;
  - model: `StandardScaler` → `LogisticRegression(C, class_weight="balanced", max_iter)`;
    dla macierzy rzadkiej `StandardScaler(with_mean=False)` (§11.2);
  - **wybór C** z `probe.C_grid` wewnętrzną walidacją `GroupKFold(probe.inner_folds)` po genach,
    **tylko na foldach treningowych**, kryterium ROC-AUC; opcja stałego C (§12 p. 4);
  - wynik: tabela OOF (`variation_id, gene, label, fold, score, pred`) i wiersz podsumowania:
    AUC z CI (bootstrap po genach z `metrics.py`), PR-AUC, macro-F1, zrównoważona dokładność,
    macierz pomyłek, liczności, wybrane C w każdym foldzie, AUC w każdym foldzie (kontrola);
  - **bezpieczniki przeciwko przeciekowi:** gen w więcej niż jednym foldzie, NaN w cechach albo
    niezgodne długości → `ValueError` przed treningiem.
- **Testy `tests/test_probe.py`** na danych syntetycznych: odzyskanie sygnału, brak sygnału → AUC
  ≈ 0,5, **test przecieku** (zmiana etykiet foldu k nie zmienia predykcji foldu k), wybór C tylko z
  foldów treningowych, macierz rzadka, powtarzalność, parametry z configu.

**Poza zakresem:**
- skrypt `scripts/07_probe.py` i zapis do `results/probe/` → razem z pierwszymi prawdziwymi cechami
  w `e3-baselines` (wtedy jest co uruchomić); tu tylko funkcje zwracające gotowe tabele;
- baseline'y (§11), ekstrakcja (§10), wykresy, predykcje dla T (§13.4).

## Capabilities

### New Capabilities

- `variant-probing`: protokół sondowania wariantów: walidacja krzyżowa po genach z predykcjami
  OOF, zagnieżdżony wybór C po genach, model liniowy ze zrównoważonymi wagami klas,
  podsumowanie z metrykami i CI, zabezpieczenia przed przeciekiem.

### Modified Capabilities

(brak; korzysta z `evaluation-metrics` bez zmiany jej wymagań)

## Impact

- **Nowy kod:** `src/wyrocznia/probe.py`, `tests/test_probe.py`; generator cech syntetycznych w
  `tests/synthetic.py`.
- **Config:** bez zmian (`probe.C_grid`, `probe.inner_folds`, `probe.max_iter`, `stats.*`).
- **Zależności:** brak nowych (`scikit-learn`, `scipy` przez sklearn, `pandas`).
- **Dane:** nie czyta niczego; nigdy `data/sealed/`.
- **Konsumenci:** `07_probe.py` (`e3-baselines`, E4), `08_predict_timetest.py` (sonda na całym `S_main`).
