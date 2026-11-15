## 1. Dane syntetyczne

- [x] 1.1 W `tests/synthetic.py` dodać `make_probe_data(...)`: warianty z genami przydzielonymi do 5 foldów rozłącznie genowo (zbalansowane liczności), cechy `X` (N × d) z regulowaną siłą sygnału w jednej cesze, ziarno; sprawdzenie: `pytest -q` bez regresji

## 2. Testy najpierw (TDD, `tests/test_probe.py`)

- [x] 2.1 Pokrycie i kolejność OOF, kolumny tabeli; sygnał → AUC > 0,9; brak sygnału → CI zawiera 0,5
- [x] 2.2 Test przecieku: przemieszanie etykiet foldu k → predykcje i C foldu k bez zmian; zmiana cech foldu k → C foldu k bez zmian
- [x] 2.3 Wybór C: stałe C → wszędzie to C; bez C → wartości z `probe.C_grid`; remis → mniejsze C
- [x] 2.4 Macierz rzadka ≡ gęsta ze `StandardScaler(with_mean=False)`; `pred == (score > 0.5)`
- [x] 2.5 Podsumowanie: komplet pól; AUC i CI = `metrics.bootstrap_auc` na tabeli OOF z tym samym ziarnem
- [x] 2.6 Walidacja: gen w dwóch foldach (komunikat z nazwą genu), NaN, złe długości, fold z jedną klasą → `ValueError`
- [x] 2.7 Powtarzalność przy zmianie globalnych ziaren; parametry domyślne = config
- [x] 2.8 Uruchomić `pytest -q tests/test_probe.py` i potwierdzić, że testy padają z powodu braku `probe.py`

## 3. Implementacja `src/wyrocznia/probe.py` (D1–D7)

- [x] 3.1 Walidacja wejścia (D5) i budowa pipeline'u gęsty/rzadki (D6); sprawdzenie: testy 2.4, 2.6
- [x] 3.2 Zagnieżdżony wybór C z regułą remisu (D3); sprawdzenie: testy 2.2–2.3
- [x] 3.3 Pętla po foldach, OOF (`predict_proba`, `predict`, D2), licznik ostrzeżeń zbieżności (D7); sprawdzenie: testy 2.1, 2.7
- [x] 3.4 Podsumowanie przez `metrics.py` (D4); sprawdzenie: test 2.5
- [x] 3.5 Docstringi i komentarze po polsku: dlaczego C tylko na foldach treningowych, dlaczego geny jako grupy, dlaczego sonda liniowa; sprawdzenie: przegląd

## 4. Integracja i dokumentacja

- [x] 4.1 `pytest -q` (bez regresji); wynik do dziennika
- [x] 4.2 Próba na prawdziwym `S_main` bez modelu: cecha „liczba wariantów genu” (1 kolumna) przez pełny protokół → AUC z CI, czas; sprawdzenie: wynik ≈ planka 0,56 z `e3-metrics` (sonda nie może jej sztucznie podbić — gen nie przechodzi między foldami)
- [x] 4.3 `CLAUDE.md` „Stan projektu” i wpis w `docs/dziennik.md`

## Workflow follow-up

- `/opsx:archive e3-probe`, commit.
- Następna zmiana: `e3-baselines` (trinuc 192, k-mery 5 780) + `scripts/07_probe.py` z zapisem do `results/probe/`.
