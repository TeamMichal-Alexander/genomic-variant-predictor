## Why

Pretraining jest prawie gotowy (`pre_s0` wytrenowany, `pre_s1` w toku), a wszystkie odpowiedzi na
pytania badawcze (H1, H2, H3) i każda tabela w sprawozdaniu wymagają tej samej statystyki z
TECHNICAL §14: AUC z przedziałem ufności z **bootstrapu po genach**, sparowanego porównania dwóch
metod i testu permutacyjnego. Nie ma jeszcze żadnej z tych funkcji. `metrics.py` jest najniższą
warstwą E3: `probe.py`, baseline'y, E4 (H1/H2) i `09_evaluate_timetest.py` (H3) będą z niego
korzystać. Można go zbudować i przetestować na danych syntetycznych, bez GPU, równolegle z
nocnymi treningami.

## What Changes

- **Nowy moduł `src/wyrocznia/metrics.py`**: czyste funkcje statystyczne. Dostają etykiety,
  wyniki (score) i geny, nie czytają plików ani modeli:
  - **metryki punktowe (§14.1):** ROC-AUC, PR-AUC, macro-F1, zrównoważona dokładność,
    macierz pomyłek, wszystko ze `sklearn.metrics`; razem z licznościami wymaganymi przez §14.6
    (warianty, geny, B, P);
  - **bootstrap po genach (§14.2):** geny losowane ze zwracaniem, `n_boot` powtórzeń z
    `stats.n_boot`, ziarno `stats.boot_seed`; wynik: AUC, CI 95% (percentyle 2,5 / 97,5),
    liczba pominiętych powtórzeń;
  - **sparowany bootstrap (§14.3):** te same wylosowane geny dla obu metod → ΔAUC: średnia,
    CI 95%, p = 2 × min(udział ΔAUC ≤ 0, udział ΔAUC ≥ 0), plus dolna granica rozdzielczości p
    (1 / liczba powtórzeń) do raportowania „p < 0,001” zamiast „p = 0”;
  - **test permutacyjny (§14.5):** `n_perm` permutacji etykiet z `stats.n_perm`,
    p = (1 + #{AUC_perm ≥ AUC_obs}) / (1 + n_perm);
  - **agregacja seedów (§14.6):** średnia ± odchylenie standardowe z 3 seedów.
- **Wspólne losowanie genów:** dla tego samego ziarna i tego samego zbioru wariantów CI
  pojedynczych metod i sparowane porównania używają **identycznych** prób genów, więc liczby w
  tabelach są ze sobą spójne.
- **Testy `tests/test_metrics.py`** (§17): idealny klasyfikator → AUC = 1 i CI = [1, 1]; losowe
  wyniki → CI zawiera 0,5; powtarzalność przy tym samym ziarnie; sparowanie (metoda vs ona sama
  → ΔAUC = 0); test permutacyjny (silny sygnał → minimalne p, brak sygnału → p duże);
  powtórzenia z jedną klasą; czas na rozmiarze `S_main`.

**Poza zakresem:**
- `probe.py` (OOF, wybór C, łączenie wyników z foldów) → zmiana `e3-probe`;
- baseline'y → `e3-baselines`; wykresy i tabele → `plots.py`, E4;
- **AUC wewnątrz genów** (tylko 1 295 genów z obiema klasami). To nowa analiza poza §14, więc
  decyzja metodologiczna zespołu (CLAUDE.md, zasada 2). Jeśli zespół ją przyjmie, dodamy ją jako
  osobną zmianę, analogicznie do §13.6.

## Capabilities

### New Capabilities

- `evaluation-metrics`: statystyka ewaluacji wariantów: metryki klasyfikacji z licznościami,
  przedziały ufności z bootstrapu po genach, sparowane porównanie metod, test permutacyjny,
  agregacja seedów; zasady powtarzalności i obsługi przypadków brzegowych.

### Modified Capabilities

(brak)

## Impact

- **Nowy kod:** `src/wyrocznia/metrics.py`, `tests/test_metrics.py`.
- **Config:** bez zmian. Używa istniejących `stats.n_boot` (1000), `stats.n_perm` (10 000),
  `stats.boot_seed` (0).
- **Dokumentacja:** `TECHNICAL.md` §14 bez zmian merytorycznych; ewentualnie jedno zdanie o
  pomijaniu powtórzeń z jedną klasą (D3 w `design.md`) po akceptacji zespołu.
- **Zależności:** brak nowych (`numpy`, `scikit-learn` są w `requirements.txt`).
- **Dane:** nie czyta niczego z dysku, a tym bardziej z `data/sealed/`.
- **Konsumenci:** `probe.py`, `baselines.py`, skrypty E4 (H1, H2), `09_evaluate_timetest.py` (H3).
