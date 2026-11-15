## 1. Config

- [x] 1.1 Dodać sekcję `baselines` (`local_flank: 10`, `delta_k: [3, 6]`, `comp_k: [1, 4]`) do `configs/default.yaml` z komentarzem (§11.2); sprawdzenie: `pytest -q` bez regresji

## 2. Cechy baseline'ów (TDD, `tests/test_baselines.py`)

- [x] 2.1 Testy trinukleotydu: 192 kolumny, suma wiersza 1, `A[C>T]G`, wszystkie 192 osiągalne, ALT = REF → `ValueError`
- [x] 2.2 Testy k-merów: 5 780 kolumn dla configu, zgodność z naiwną implementacją (losowe okna), suma Δ = 0 dla każdego k, Δ tylko dla k-merów obejmujących wariant, częstości sumują się do 1, nazwy kolumn unikalne
- [x] 2.3 Potwierdzić, że testy padają bez `baselines.py`
- [x] 2.4 Implementacja `src/wyrocznia/baselines.py` (D1, D2) z docstringami po polsku; sprawdzenie: testy 2.1–2.2 przechodzą

## 3. I/O sondy (TDD, `tests/test_probe_runs.py`)

- [x] 3.1 Testy: wczytanie baseline'u gęstego i rzadkiego; warstwa modelu `(N, 7, 256)` → `(N, 256)`; ids w innej kolejności / innej długości → błąd; zapis OOF; `summary.csv` zastępuje wiersz tej samej kombinacji i nie rusza innych
- [x] 3.2 Implementacja funkcji I/O w `probe.py` (D3, D4); sprawdzenie: testy 3.1 przechodzą

## 4. Skrypty

- [x] 4.1 `scripts/06_baselines.py` (`--config`): cechy dla `S_main` i `T` → `features/baseline_*/`, ids, `meta.json`; uruchomić na prawdziwych danych; sprawdzenie: pliki istnieją, ids = `variation_id`, czas
- [x] 4.2 `scripts/07_probe.py` (`--config`, `--features`, `--pool`, `--layers`): sonda, zapis, wypisana tabela; sprawdzenie: uruchomienie dla obu baseline'ów

## 5. Pierwsze wyniki i dokumentacja

- [x] 5.1 AUC ± CI obu baseline'ów na `S_main` (`results/probe/summary.csv`) → dziennik jako „do pobicia”; porównanie z planką „liczba wariantów genu” (0,564)
- [x] 5.2 `pytest -q` (bez regresji); `TECHNICAL.md` §18 dopisek o sekcji `baselines`; `CLAUDE.md` „Stan projektu” i polecenia 06/07; wpis w `docs/dziennik.md`

## Workflow follow-up

- `/opsx:archive e3-baselines`, commit (z `results/probe/`).
- E4: `05_extract.py` (+ zapis `S_main_ids.npy`), zero-shot LLR, `07_probe.py` dla 6 modeli.
