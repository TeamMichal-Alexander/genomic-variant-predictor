## Why

Wszystkie eksperymenty na `S_main` (E3–E7) są zakończone, a zbiór T (7 303 historyczne VUS,
etykiety zaplombowane) nie był użyty. Zanim powstaną predykcje dla T, trzeba **zapisać z góry**,
co dokładnie będzie liczone i jak będzie oceniane (TECHNICAL §13.3, kamień K3). Bez tego każdy
wynik na T można by podejrzewać o dobór metody po fakcie — tym bardziej, że po obejrzeniu `S_main`
znaleźliśmy lepszy odczyt (E7) i odwrócony znak LLR.

Decyzje zespołu z 2026-11-24, które ta zmiana zapisuje:

- **Metoda główna bez zmian:** sonda na Δ, pooling `down`, warstwa i C z reguły D3 (TECHNICAL §10,
  `results/probe/layer_selection.json`). Odczyt bezwzględny A3 jest **hipotezą wtórną**.
- **Domieszka w danych zostaje:** 346 wariantów kodonu start i 39 nonsense w `S_main` (filtr F4) —
  dane pozostają pod tagiem `data-v1`, zastrzeżenie trafia do prerejestracji i sprawozdania.
- **Zakres:** tylko prerejestracja. Predykcje dla T (§13.4) i ewaluacja (§13.5) to osobne zmiany.
- **Dobór hipotez wtórnych** zespół powierzył asystentowi z warunkiem „żeby nie było do nas pytań”
  — zestaw i uzasadnienie w `design.md` (G3), do akceptacji zespołu przed tagiem `prereg`.

## What Changes

- **Plik `results/prereg.json`** — maszynowy zapis planu oceny na T: metoda główna, komparatory,
  hipotezy potwierdzające i wtórne (kierunek, komparator, test, korekta), analizy opisowe i analizy
  wrażliwości, hiperparametry sond końcowych (warstwa, pooling, C) dla **każdej** metody, znane
  ograniczenia, odstępstwa od TECHNICAL, sumy SHA-256 plików źródłowych z `S_main`, commit i data.
- **Plik `results/prereg.md`** — ten sam plan po polsku, do przeczytania przez zespół i jury.
- **Reguły zamiast ręcznych wartości:** warstwa i C każdej metody wynikają z jednej reguły (moda C
  z foldów i seedów, remis → mniejsze) zastosowanej do już zapisanych wyników `S_main`.
- **Zamknięta lista hipotez na T:** potwierdzające H3 i H1 (jak w TECHNICAL §1), cztery wtórne
  z korektą Holma (odczyt bezwzględny vs trinuc i vs `rand`; trinuc + `pre` vs trinuc + `rand`;
  AUC wyniku −LLR poniżej 0,5). Wszystko inne na T ma status „opisowe” albo „eksploracyjne”.
- **Nowy moduł i skrypt** `src/wyrocznia/prereg.py`, `scripts/07g_prereg.py --config`; sekcja
  `prereg` w `configs/default.yaml`; testy `tests/test_prereg.py`.
- **Ochrona pliku:** skrypt nie nadpisuje istniejącego `prereg.json`; test pilnuje, że plik
  zgadza się z regułami i z plikami źródłowymi.
- **Dokumenty:** dopisek z datą w TECHNICAL §13.3 i §13.6 (hipotezy wtórne, definicja komparatora
  `rand`), wpis w `docs/dziennik.md`, „Stan projektu” w CLAUDE.md.
- **Commit + tag `prereg`** po akceptacji zespołu.

**Poza zakresem:** jakikolwiek odczyt etykiet T, predykcje dla T, ekstrakcja cech T dla odczytu
bezwzględnego, skrypty 08–10, zmiana filtrów lub danych, zmiana TECHNICAL §10, nowe eksperymenty
na `S_main`, `docs/teoria.html`.

## Capabilities

### New Capabilities

- `preregistration`: zapis planu oceny na zbiorze T przed powstaniem predykcji — treść pliku,
  reguły wyprowadzania parametrów z wyników `S_main`, zamknięta lista hipotez, ochrona przed zmianą.

### Modified Capabilities

Brak — wymagania istniejących specyfikacji się nie zmieniają.

## Impact

- Nowe pliki: `src/wyrocznia/prereg.py`, `scripts/07g_prereg.py`, `tests/test_prereg.py`,
  `results/prereg.json`, `results/prereg.md`.
- Zmienione: `configs/default.yaml` (sekcja `prereg`), `TECHNICAL.md` (dopiski §13.3, §13.6),
  `docs/dziennik.md`, `CLAUDE.md`.
- Tylko odczyt: `results/probe/summary.csv`, `layer_selection.json`, `combined/run_state.json`,
  `abs/run_state.json`. Bez nowych zależności, bez GPU, czas działania poniżej minuty.
- Następne zmiany korzystają z `prereg.json`: predykcje dla T (tag z §13.4) i ewaluacja.
- Słowo zastrzeżone dla katalogu z etykietami T nie może wystąpić w nowym kodzie
  (`tests/test_sealed_access.py`).
