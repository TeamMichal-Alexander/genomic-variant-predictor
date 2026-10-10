# CLAUDE.md — Wyrocznia DNA

Uczniowski projekt badawczy (konkurs NAUKOLATEK): mały model językowy DNA (GPT, PyTorch) uczony na genomie GRCh38; sprawdzamy, czy jego reprezentacje odróżniają warianty missense łagodne od chorobotwórczych (ClinVar) i czy przewidują reklasyfikację historycznych VUS.

**Specyfikacja: `TECHNICAL.md` — przeczytaj odpowiednią sekcję przed każdym zadaniem i trzymaj się jej.** Plan: `PLAN_REALIZACJI.md`.

## Stan projektu (aktualizuj na końcu sesji)

Migawka „gdzie jesteśmy" — ma być krótka. Pełna historia z datami i powodami decyzji: `docs/dziennik.md`.

**Ostatnia aktualizacja:** 2026-10-10 · etap **E0 zakończony**, następny: **E1 Dane** (§6) · `pytest -q`: 36 passed

| Moduł / skrypt | Stan |
|---|---|
| `utils.py` — `get_device`, `set_seed`, `load_config`, `resolve_path`, `write_meta`, `sha256_file`, `read_vcf_file_date`, `record_download` | gotowe + testy |
| `genome.py` — kodowanie liter, parser FASTA, `encode_fasta_to_npy`, `base_at`, `reverse_complement`, `count_n`, `load_chrom` | gotowe + testy |
| `scripts/00_download.sh` | gotowe; kontrola kompletności (`gzip -t` + md5, chromosomy w FASTA, ≥100 tys. wierszy VCF); do manifestu wpisuje tylko pliki, które ją przeszły; wydanie archiwalne vs bieżące rozstrzyga `find_clinvar_files()` wg `data.clinvar_archive_year` |
| `scripts/01_prepare_genome.py` | gotowe, uruchomione na pełnym genomie (23 chromosomy, 3 031 042 417 nt, N 3,95% — kontrola §5 OK) |
| `configs/default.yaml` | wszystkie parametry z §18 + dodana sekcja `paths` |
| `tests/` | `test_genome.py`, `test_utils.py`, `test_sealed_access.py` |
| środowisko | Python 3.11.15, torch 2.14.1, MPS dostępne (`.venv`) |

**Nie ma jeszcze (kolejność z planu):** `clinvar.py` + `02_build_variants.py` (E1, §6) · `windows.py` + `03_build_windows.py` (E1, §7) · `model.py`, `data_lm.py`, `04_train_lm.py` (E2, §8–9) · `metrics.py`, `probe.py`, `baselines.py` (E3, §11–12, §14) · `extract.py` i skrypty 05–10 · `results/prereg.json` · żadnego taga Git.

**E0 zakończony:** kompletne archiwa `.gz` przeszły `gzip -t`, md5, kontrolę chromosomów i próg VCF. Manifest zawiera genom, ClinVar 2023 (`1 577 987` rekordów) i ClinVar 2026 (`4 588 517` rekordów); przeliczone SHA-256 zgodne z plikami (3/3). Genom zakodowany: 23 chromosomy, `3 031 042 417 nt` (zgadza się ze znaną sumą GRCh38 dla chr1–22+X), N `3,95%`, najwięcej N na chr22 (22,9% — krótkie ramię akrocentryczne). Szczegóły: wpisy z 2026-10-10 w `docs/dziennik.md`.

**Następne zadanie (E1, §6):** `src/wyrocznia/clinvar.py` — `parse_clinvar_vcf()` + `apply_filters()` (F1–F10, normalizacja `CLNSIG`, gwiazdki) i testy na ręcznym VCF. Oba wydania mają wszystkie pola INFO z §6.1 (`CLNSIG`, `CLNREVSTAT`, `CLNVC`, `MC`, `ORIGIN`, `GENEINFO`) — sprawdzone.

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
