## Context

Motywacja: `proposal.md`. Wymagania: TECHNICAL §12 (protokół), §11.2 (macierz rzadka), §14
(metryki przez `metrics.py`), §16 (T2 = jeden wiersz podsumowania na model × warstwę × pooling).

```
 S_main.parquet: variation_id, gene, label, fold (0–4, rozłączne genowo, ~7 380 wariantów/fold)
 features/<model>/S_main_<pool>.npy: (N, 7, 256) float16  →  X = features[:, l, :]   (E4)
 baseline'y: gęste 192 cechy (trinuc), rzadkie 5 780 (k-mery)                         (e3-baselines)
```

Pomiar (2026-11-15, CPU M1): jedno dopasowanie `StandardScaler + LogisticRegression` na
29 500 × 256 trwa 0,02–0,04 s. Pełny protokół = 5 foldów × (4 C × 3 wewnętrzne + 1) = 65 dopasowań
≈ kilka sekund na kombinację; E4 (84 kombinacje) to minuty. Skrót z §12 p. 4 (jedno C dla
wszystkich modeli) nie jest potrzebny, ale zostaje jako opcja.

## Goals / Non-Goals

**Goals:**
- Protokół dokładnie jak w §12, bez żadnej drogi, którą informacja z foldu testowego mogłaby
  dotrzeć do jego modelu (wybór C, skalowanie, trening).
- Jedna funkcja dla wszystkich źródeł cech (warstwy modeli, baseline'y gęste i rzadkie).
- Wynik gotowy do zapisu: tabela OOF + słownik podsumowania (T2).

**Non-Goals:**
- Pliki i CLI (→ `07_probe.py` w `e3-baselines`).
- Inne klasyfikatory, dobór progu, kalibracja: §12 celowo używa prostej sondy liniowej.

## Decisions

### D1. API: `run_probe(X, y, genes, folds, ids=None, C=None, cfg=None) -> ProbeResult`

```python
@dataclass
class ProbeResult:
    oof: pd.DataFrame       # variation_id, gene, label, fold, score, pred
    summary: dict           # auc, ci_low, ci_high, pr_auc, macro_f1, balanced_accuracy, confusion,
                            # n, n_genes, n_B, n_P, C_per_fold, auc_per_fold, n_conv_warnings
```

`C=None` → wybór z siatki (D3); liczba → stałe C dla wszystkich foldów. Parametry (siatka,
`inner_folds`, `max_iter`, bootstrap) z configu, z wartościami domyślnymi = `configs/default.yaml`.

### D2. Wynik sondy = `predict_proba[:, 1]`, decyzja = `predict()`

Prawdopodobieństwo P z modelu danego foldu. Monotoniczne względem `decision_function`, więc AUC w
obrębie foldu jest identyczne; przy łączeniu foldów (D4) skala [0, 1] jest bardziej porównywalna
niż surowe logity. `pred = predict()`, czyli próg 0,5 przy zrównoważonych wagach klas (§12).

### D3. Wybór C: zagnieżdżony `GroupKFold` po genach, tylko na foldach treningowych

Dla foldu k: dane treningowe = foldy ≠ k. Na nich `GroupKFold(inner_folds)` z grupami = geny;
dla każdego C średni ROC-AUC z wewnętrznych foldów; wybrane C = najlepsze (remis → **mniejsze C**,
czyli silniejsza regularyzacja, prostsza sonda). Potem model z wybranym C na wszystkich foldach ≠ k.
Fold k nie bierze udziału w niczym aż do predykcji.

`GroupKFold` bez tasowania jest deterministyczny (brak ziarna). *Alternatywa:* jedno C wybrane na
całym `S_main`: odrzucona, bo to przeciek informacji z foldu testowego (§12 p. 4 dopuszcza tylko
przeniesienie C z innego modelu, nie wybór na wszystkich danych).

### D4. AUC główny = z połączonych predykcji OOF; AUC per fold tylko do kontroli

§12 i §16 wymagają jednego AUC ± CI na kombinację, a bootstrap po genach (§14.2) potrzebuje jednej
tablicy wyników dla wszystkich wariantów. Dlatego AUC liczymy z połączonych OOF. Koszt: pięć
modeli ma lekko różne skale prawdopodobieństw, co może **lekko zaniżyć** AUC połączony względem
średniej z foldów (konserwatywnie). Średnią AUC z foldów zapisujemy obok (`auc_per_fold`); duża
różnica (> 0,02) to sygnał do sprawdzenia, nie powód do zmiany metryki.

### D5. Bezpieczniki przed treningiem

`ValueError`, gdy: gen występuje w więcej niż jednym foldzie (podział nie jest genowy); w `X` jest
NaN/inf; długości się nie zgadzają; fold ma jedną klasę albo jest pusty; mniej niż `inner_folds`
genów w danych treningowych. Lepiej zatrzymać się głośno niż policzyć zawyżony wynik.

### D6. Macierz rzadka

`scipy.sparse` → `StandardScaler(with_mean=False)` (odejmowanie średniej zniszczyłoby rzadkość,
§11.2). Gęsta → zwykły `StandardScaler`, rzutowanie na float64 (cechy z ekstrakcji są float16;
lbfgs w float16 nie działa stabilnie).

### D7. Ostrzeżenia o zbieżności liczone, nie ukrywane

`ConvergenceWarning` z `LogisticRegression` przechwytujemy i zapisujemy ich liczbę w podsumowaniu
(`n_conv_warnings`). Przy `max_iter = 2000` nie powinny wystąpić; jeśli wystąpią, widać to w T2.

## Risks / Trade-offs

- [Pięć modeli o różnej skali → lekko zaniżony AUC połączony] → konserwatywne; `auc_per_fold`
  zapisane do porównania (D4).
- [Remisy w wyborze C] → deterministyczna reguła „mniejsze C” (D3).
- [Wolna zbieżność na prawdziwych cechach (silnie skorelowane wymiary warstw)] → licznik
  ostrzeżeń (D7); w razie potrzeby zespół zmienia `max_iter` (decyzja → dziennik).
