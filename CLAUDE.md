# CLAUDE.md — Wyrocznia DNA

Uczniowski projekt badawczy (konkurs NAUKOLATEK): mały model językowy DNA (GPT, PyTorch) uczony na genomie GRCh38; sprawdzamy, czy jego reprezentacje odróżniają warianty missense łagodne od chorobotwórczych (ClinVar) i czy przewidują reklasyfikację historycznych VUS.

**Specyfikacja: `TECHNICAL.md` — przeczytaj odpowiednią sekcję przed każdym zadaniem i trzymaj się jej.** Plan: `PLAN_REALIZACJI.md`.

## Stan projektu (aktualizuj na końcu sesji)

Migawka „gdzie jesteśmy" — ma być krótka. Pełna historia z datami i powodami decyzji: `docs/dziennik.md`.

**Ostatnia aktualizacja:** 2026-10-21 · etap **E2 w toku**: `model.py` i `data_lm.py` gotowe, następny: `04_train_lm.py` (§9.2–9.4) · `pytest -q`: 217 passed, 1 skipped (`--slow`)

| Moduł / skrypt | Stan |
|---|---|
| `utils.py` — urządzenie, ziarna, config, `write_meta`, SHA-256, `find_clinvar_files`, `df_to_markdown` | gotowe + testy |
| `genome.py` — kodowanie liter, parser FASTA, `base_at` / `bases_at`, `reverse_complement`, `load_chrom` | gotowe + testy |
| `clinvar.py` — parser VCF, normalizacja `CLNSIG`, gwiazdki, filtry **F1–F10** + `Funnel`, `leakage_report` | gotowe + testy |
| `windows.py` — `window_bounds`, `valid_window_mask` (treść F9), `extract_windows`, `make_alt_window` | gotowe + testy |
| `model.py` — `DNAGPT` (§8, 4 871 424 param.), `GPTConfig.from_config`, `count_params`; `forward → (logits, loss, hidden h_0…h_6)` | gotowe + testy (`test_model`, pełne przeuczenie: `pytest --slow`) |
| `data_lm.py` — `LMSampler` (§9.1: okno 513, bez N, RC przed podziałem, stan RNG), `make_val_set` / `val_set_from_config` | gotowe + testy (`test_data_lm`); `batch(64)` ≈ 10 ms na mmap |
| `scripts/00_download.sh`, `01_prepare_genome.py` | gotowe, uruchomione na pełnych danych |
| `scripts/02_build_variants.py` (zbiory + plomba + raport QC), `03_build_windows.py` | gotowe, uruchomione |
| `configs/default.yaml` | parametry z §18 + sekcje `paths`, `qc`, progi ostrzeżeń |
| `tests/` | `test_genome`, `test_utils`, `test_clinvar`, `test_windows`, `test_leakage`, `test_sealed_access`, `test_model`, `test_data_lm` + `synthetic.py`; marker `slow` w `conftest.py` |
| środowisko | Python 3.11.15, torch 2.14.1, MPS dostępne (`.venv`) |

**Dane gotowe na dysku:** genom 23 chromosomy / 3 031 042 417 nt · `S_all` 81 579 · **`S_main` 36 893** (31 292 B / 5 601 P, 6 478 genów, foldy 0–4) · **`T` 7 303** (etykiety zaplombowane) · `windows_S.npy` (36 893×512), `windows_T.npy` (7 303×512). Zgodność REF z genomem **100%**. Raport: `results/qc/data_report.md`.

**Sprzęt (decyzja zespołu przed treningiem):** MacBook M1 **8 GB** — partia 64 × 512 się nie mieści (≈ 8 GB); potrzebna akumulacja gradientu (np. 4 × 16) albo Colab. Pełny trening ≈ 11 h/model (próg 12 h, §9.5). Pomiary: dziennik 2026-10-21.

**Uwaga do modelowania:** `S_main` jest mocno niezrównoważone — **5,6:1** (B:P), bo wykluczenie genów `T` usunęło głównie warianty chorobotwórcze. Stąd AUC jako metryka główna i `class_weight="balanced"` w sondzie (§12).

**E2 — model i pretraining (§8–9), ~5 dni za planem.** Nie ma jeszcze: `04_train_lm.py` (E2, §9; przed nim decyzja zespołu: akumulacja 4 × 16 vs Colab, 8 000 vs 16 000 kroków) · `metrics.py`, `probe.py`, `baselines.py` (E3, §11–12, §14) · `extract.py` i skrypty 05–10 · `results/prereg.json` · żadnego taga Git.

**K1 zaliczony · dane zamrożone tagiem `data-v1`.** Próbka 100 wariantów: `gen`, `missense`, `klasyfikacja`, `GRCh38` → **100/100, zero błędów**, potwierdzone trzema niezależnymi drogami (nasz parser ↔ surowy plik 2023 czytany inną implementacją ↔ ClinVar przez API) plus ręczny spot-check 10 wariantów (`results/qc/manual_spot_check_10.md`). Zgodność REF z genomem 100%. Zastrzeżenie do sprawozdania: setki nie sprawdził ręcznie człowiek — 100 automatycznie wobec ClinVar, 10 wzrokowo; kolumna `sprawdzil` to zapisuje. **Dane się nie zmieniają — każda zmiana to nowy tag + wpis w dzienniku.**

## Twarde zasady

1. **Nigdy nie otwieraj, nie czytaj, nie listuj i nie importuj niczego z `data/sealed/`.** Ścieżka `sealed` może wystąpić tylko w `scripts/02_build_variants.py` (zapis) i `scripts/09_evaluate_timetest.py` (odczyt). Nie uruchamiaj `09_evaluate_timetest.py`, chyba że użytkownik wprost o to poprosi i istnieje tag `predictions-sealed`.
2. Nie zmieniaj reguł filtrów, podziałów, hiperparametrów ani `results/prereg.json` bez wyraźnej prośby — to decyzje metodologiczne zespołu.
3. Kod niezależny od urządzenia: `get_device()` z `utils.py` (cuda → mps → cpu). Na MPS float32.
4. Wszystkie parametry z `configs/default.yaml`; skrypty przyjmują `--config` i zapisują `meta.json` (config + git commit).
5. Nie dodawaj zależności spoza `requirements.txt` bez pytania. Nie używaj pysam/cyvcf2.
6. Każda nowa funkcja = test w `tests/`. Po zmianach uruchom `pytest -q` i pokaż wynik.
7. Nie commituj `data/`, `checkpoints/`, `features/`.
8. Jedno zadanie na sesję; na koniec krótko wyjaśnij, co kod robi (zespół musi umieć to wytłumaczyć jury).
9. **Na koniec każdej sesji:** nadpisz sekcję „Stan projektu" powyżej (krótko, bez rozbudowywania) i dopisz wpis na końcu `docs/dziennik.md` — data, co zrobiono, decyzje i ich powód, użyte narzędzia AI. Następna osoba (i następna sesja) musi od razu wiedzieć, na czym stoimy.

## Polecenia

```bash
pip install -r requirements.txt
pytest -q
python scripts/01_prepare_genome.py --config configs/default.yaml
python scripts/02_build_variants.py --config configs/default.yaml
python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0 [--smoke] [--resume PATH]
```

## Konwencje

- Python 3.11, typowanie, docstringi; komentarze mogą być po polsku.
- Kodowanie liter: A=0, C=1, G=2, T=3, N=4. Pozycje VCF są 1-based, tablice genomu 0-based.
- Okno 512, wariant na indeksie 256. Warstwy do sondowania: 0 (osadzenie) … 6.
