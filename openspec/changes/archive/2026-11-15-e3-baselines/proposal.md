## Why

`metrics.py` i `probe.py` są gotowe, ale nie ma jeszcze żadnej prawdziwej liczby „do pobicia”.
Baseline'y z TECHNICAL §11.1–11.2 mówią, ile da się przewidzieć **bez modelu językowego**: z samego
typu zamiany i sąsiadów (trinukleotyd) oraz z k-merów wokół wariantu i składu okna. Bez nich wynik
DNA-GPT w E4 nie ma punktu odniesienia (H1, wykres F1: baseline'y jako linie poziome). Brakuje też
skryptu, który uruchamia sondę na cechach i zapisuje wyniki — warunek zakończenia E3 z planu
(„jedno polecenie daje tabelę z AUC ± CI”).

## What Changes

- **Nowy moduł `src/wyrocznia/baselines.py`** (z okien REF i liter ALT, bez etykiet):
  - **trinukleotyd (§11.1):** one-hot (litera przed, REF, ALT, litera po) → 192 cechy, dokładnie
    jedna jedynka w wierszu;
  - **k-mery (§11.2):** Δ liczby k-merów ALT − REF w oknie 21 nt wokół wariantu (pozycje 246–266),
    k = 3…6 → 5 440 cech, plus częstości k-merów k = 1…4 w całym oknie REF → 340 cech; razem
    5 780 cech w macierzy rzadkiej;
  - nazwy cech (np. `A[C>T]G`, `d4:ACGT`, `c2:CG`) do interpretacji.
- **Nowy skrypt `scripts/06_baselines.py`**: liczy obie macierze cech dla `S_main` i `T` z
  `windows_*.npy` / `alt_*.npy` → `features/baseline_trinuc/`, `features/baseline_kmer/`
  (+ identyfikatory wariantów w tej samej kolejności, `meta.json`). Zbiór `T` to tylko cechy z
  sekwencji; etykiety `T` nie są dotykane.
- **Nowy skrypt `scripts/07_probe.py`**: sonda (`probe.py`) na wybranych cechach `S_main`:
  baseline'y albo reprezentacje modelu z §10 (`(N, 7, 256)`, pętla po warstwach, pooling).
  Zapis `results/probe/oof_<cechy>[_<pool>_L<l>].parquet` i wiersz w `results/probe/summary.csv`
  (powtórne uruchomienie tej samej kombinacji zastępuje wiersz), `meta.json`.
- **Funkcje I/O w `probe.py`**: wczytanie macierzy cech z kontrolą zgodności kolejności wariantów
  z `S_main`, zapis tabeli OOF, aktualizacja `summary.csv`.
- **Config:** nowa sekcja `baselines` z wartościami z §11.2 (`local_flank: 10`, `delta_k: [3, 6]`,
  `comp_k: [1, 4]`) — przeniesienie stałych z TECHNICAL do configu (CLAUDE.md, zasada 4), bez
  zmiany wartości.
- **Pierwsze liczby** baseline'ów na `S_main` → dziennik („do pobicia”).

**Poza zakresem:** zero-shot LLR (§11.3, wymaga modelu → E4 razem z ekstrakcją), ekstrakcja
reprezentacji (§10), wykresy (§16), predykcje dla `T` (§13.4).

## Capabilities

### New Capabilities

- `baseline-features`: cechy baseline'ów z sekwencji (trinukleotyd, k-mery) i ich zapis dla
  `S_main` i `T`.
- `probe-runs`: uruchamianie sondy na zapisanych cechach (baseline'y i warstwy modeli), zapis
  predykcji OOF i tabeli podsumowania, kontrola zgodności kolejności wariantów.

### Modified Capabilities

(brak; `variant-probing` i `evaluation-metrics` bez zmian wymagań)

## Impact

- **Nowy kod:** `src/wyrocznia/baselines.py`, `scripts/06_baselines.py`, `scripts/07_probe.py`,
  `tests/test_baselines.py`, `tests/test_probe_runs.py`; funkcje I/O w `probe.py`.
- **Config:** `+ baselines` (3 klucze). `TECHNICAL.md` §18: dopisek o sekcji.
- **Dysk:** `features/` (gitignore): trinuc ≈ 7 MB, k-mery ≈ kilkadziesiąt MB (rzadkie).
  `results/probe/` (commitowane): 2 pliki OOF po ≈ 1 MB + `summary.csv`.
- **Zależności:** brak nowych (`scipy.sparse` przez scikit-learn).
- **Dane:** czyta `data/processed/{S_main,T_ids}.parquet`, `windows_*.npy`, `alt_*.npy`;
  nigdy `data/sealed/`.
