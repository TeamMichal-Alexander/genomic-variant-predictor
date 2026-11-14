## 1. Dane syntetyczne do testów

- [x] 1.1 W `tests/synthetic.py` dodać generator zbioru wariantów do metryk: `n` wariantów, `n_genes` genów (rozkład wielkości z długim ogonem jak w `S_main`), proporcja B:P, poziom sygnału (idealny / losowy / pośredni), ziarno; sprawdzenie: `pytest -q` dalej przechodzi (nic nie psuje istniejących testów)

## 2. Testy najpierw (TDD, `tests/test_metrics.py`)

- [x] 2.1 Metryki punktowe: idealny klasyfikator → AUC = PR-AUC = 1; liczności `n, n_genes, n_B, n_P`; brak `pred` → pola F1/BA/macierz puste; jedna klasa i niezgodne długości → `ValueError`
- [x] 2.2 Bootstrap po genach: idealny → CI = [1, 1]; losowy → CI zawiera 0,5; CI po genach szerszy niż po wariantach dla danych z dużymi genami o różnym AUC; krotność genu wylosowanego dwa razy
- [x] 2.3 Powtórzenia z jedną klasą: `n_valid + n_skipped = n_boot`, ostrzeżenie przy > 5% (`pytest.warns`)
- [x] 2.4 Porównanie sparowane: A vs A → Δ = 0, CI = [0, 0], p = 1; idealna vs losowa → CI > 0, p = 0, `p_floor = 1/n_valid`; spójność Δ z pojedynczymi bootstrapami przy tym samym ziarnie
- [x] 2.5 Test permutacyjny: idealny → p = 1/(1 + n_perm); brak sygnału → p > 0,05; zawsze 0 < p ≤ 1
- [x] 2.6 Powtarzalność: dwa wywołania identyczne; zmiana globalnych ziaren NumPy/PyTorch nie zmienia wyniku; inne ziarno → inne próby
- [x] 2.7 Agregacja seedów: 0,70/0,72/0,74 → 0,72 ± 0,02, n = 3
- [x] 2.8 Wydajność (`@pytest.mark.slow`): 37 000 wariantów / 6 500 genów, 1 000 powtórzeń < 30 s
- [x] 2.9 Uruchomić `pytest -q tests/test_metrics.py` i potwierdzić, że testy padają z powodu braku `metrics.py`

## 3. Implementacja `src/wyrocznia/metrics.py` (D1–D7)

- [x] 3.1 `classification_metrics` (D1); sprawdzenie: testy 2.1 przechodzą
- [x] 3.2 Przygotowanie prób genów: kodowanie genów, sortowanie, wycinki, generator z ziarna (D2); `bootstrap_auc` z pomijaniem powtórzeń jednoklasowych (D3); sprawdzenie: testy 2.2–2.3, 2.6 przechodzą
- [x] 3.3 `paired_bootstrap` na tych samych próbach, p i `p_floor` (D4); sprawdzenie: testy 2.4 przechodzą
- [x] 3.4 `permutation_test` z osobnym generatorem (D5); sprawdzenie: testy 2.5 przechodzą
- [x] 3.5 `seed_summary` (D7); sprawdzenie: test 2.7 przechodzi
- [x] 3.6 Pomiar czasu (D6): AUC z grup remisów (`bincount`, bez sortowania w każdym powtórzeniu), zgodne z `roc_auc_score` do 1e-12 (test); 1 000 powtórzeń na rozmiarze `S_main` = 0,9 s; sprawdzenie: `pytest -q --slow tests/test_metrics.py`
- [x] 3.7 Docstringi i komentarze po polsku: dlaczego losujemy geny, dlaczego te same próby w porównaniu, co znaczy `p_floor`, dlaczego `ddof = 1`; sprawdzenie: przegląd kodu
- [x] 3.8 Domyślne `n_boot`, `n_perm`, ziarno z sekcji `stats` configu (bez nowych kluczy); sprawdzenie: test, że wartości domyślne = config

## 4. Integracja i dokumentacja

- [x] 4.1 Pełny zestaw testów: `pytest -q` (bez regresji) i `pytest -q --slow tests/test_metrics.py`; wynik do odpowiedzi i dziennika
- [x] 4.2 Próba na prawdziwych danych bez modelu: AUC „liczba wariantów genu” na `S_main` z CI (oczekiwane ≈ 0,56): pokazuje, że moduł działa na 37 tys. wariantów, i daje punkt odniesienia „sygnał bez sekwencji”; sprawdzenie: liczba + czas w dzienniku
- [x] 4.3 `CLAUDE.md` „Stan projektu” i wpis w `docs/dziennik.md`
- [x] 4.4 `TECHNICAL.md` §14.2: jedno zdanie o pomijaniu powtórzeń jednoklasowych (D3) — zaakceptowane przez zespół 2026-11-14

## Workflow follow-up

- Po zakończeniu: `/opsx:archive e3-metrics`, commit.
- Następne zmiany: `e3-probe` (OOF, wybór C, decyzja: AUC z połączonych OOF vs średnia po foldach), potem `e3-baselines`.
- Do decyzji zespołu (osobno): analiza „AUC wewnątrz genów”.
