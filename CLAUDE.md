# CLAUDE.md — Wyrocznia DNA

Uczniowski projekt badawczy (konkurs NAUKOLATEK): mały model językowy DNA (GPT, PyTorch) uczony na genomie GRCh38; sprawdzamy, czy jego reprezentacje odróżniają warianty missense łagodne od chorobotwórczych (ClinVar) i czy przewidują reklasyfikację historycznych VUS.

**Specyfikacja: `TECHNICAL.md` — przeczytaj odpowiednią sekcję przed każdym zadaniem i trzymaj się jej.** Plan: `PLAN_REALIZACJI.md`. Teoria dla zespołu i jury: `docs/teoria.html` (liczby z `results/` oznaczone `data-src`, sprawdza je `tests/test_docs_teoria.py` — po zmianie wyników zaktualizuj stronę). Materiały do sprawozdania: `docs/sprawozdanie_tabele.md` (generowane), `docs/sprawozdanie_szkic.md` (szkic).

## Stan projektu (aktualizuj na końcu sesji)

Migawka „gdzie jesteśmy" — ma być krótka. Pełna historia z datami i powodami decyzji: `docs/dziennik.md`.

**Ostatnia aktualizacja:** 2026-11-24 · **Wydanie `v1.0`** (`e11-docs-release`): `docs/teoria.html` uzupełniona o rozdziały 11 (eksperymenty eksploracyjne) i 12 (test czasowy na T, 208 liczb ze źródłem), README z pełną procedurą uruchomienia, `docs/sprawozdanie_tabele.md` (generowane z wyników) i `docs/sprawozdanie_szkic.md` (SZKIC dla zespołu); **bez `run_all.sh`** (decyzja zespołu); do zrobienia przez człowieka: przegląd strony w przeglądarce (`docs-teoria` 7.1), kontrola na czystym komputerze, sprawozdanie według regulaminu · **K4: test czasowy na T policzony** (`e9-evaluate-t`; etykiety odsłonięte raz, po tagu `predictions-sealed`): T = 7 303 VUS (5 153 B / 2 150 P); **H3 potwierdzona** (główna AUC 0,545 [0,528; 0,566], p = 0,0001), **H1-T niepotwierdzona** (główna − `rand` +0,007, p = 0,39); wtórne z Holmem: **W2 potwierdzona** (A3 `pre` − A3 `rand` +0,024), **W3 potwierdzona** (trinuc + `pre` − trinuc + `rand` +0,008), W1 niepotwierdzona (A3 − trinuc +0,004), W4 niepotwierdzona (AUC −LLR 0,526, nie < 0,5); trinuc 0,594, główna − trinuc −0,049 (zgodnie z oczekiwaniem z prereg); najlepsze opisowo: trinuc + A3 0,622; wyniki: `results/timetest/metrics.json`, T7, F3; **nie zmieniaj predykcji, prereg ani aneksu; werdyktów nie reinterpretujemy** · **mutageneza in silico i wykresy F1–F6 gotowe** (`e10-mutagenesis-figures`, opisowe): 20 wariantów T wylosowanych regułą; sonda na `pre` reaguje na zamianę litery ok. 16× mocniej niż na `rand` (0,62 vs 0,06 SD na wariant), głównie ≤ 5 nt od wariantu; to wrażliwość reprezentacji, nie dowód trafności · **Prerejestracja zapisana** (OpenSpec `e4-prereg`): `results/prereg.json` + `results/prereg.md` — metoda główna bez zmian (sonda Δ `down`, L2, C = 1, średnia 3 seedów); na T: potwierdzające **H3** (AUC > 0,5) i **H1-T** (> `rand` L2); wtórne z Holmem: **W1** A3 > trinuc, **W2** A3(`pre`) > A3(`rand`), **W3** trinuc + `pre` > trinuc + `rand`, **W4** AUC −LLR < 0,5; C każdej metody = moda z foldów `S_main`; domieszka kodonu start zostaje (zastrzeżenie); **tag `prereg` postawiony 2026-11-24 (commit `8d97f44`), zaakceptowane przez zespół**; nie zmieniaj `prereg.json` (skrypt nie nadpisuje, `test_prereg` pilnuje sum) · następny: predykcje dla T (ekstrakcja cech T dla A3, sondy końcowe, tag z §13.4) · **E7 odczyt bezwzględny** (OpenSpec `e7-abs-readout`, eksploracyjne, 3 seedy): stany h(REF), h(ALT) w pozycjach 256–257 zamiast Δ — A3 `pre` **0,606** vs trinuc 0,582 (**P1 +0,023**, p_Holm < 0,001), vs `rand` 0,575 (**P2 +0,030**), vs sonda Δ `down` +0,048 → reguła R5: **odczyt bezwzględny potwierdzony**, także na seedach 1–2 (niewidzianych w eksploracji); trinuc + A3 = 0,620; uwaga: REF@255 bez wariantu daje już 0,571 — duża część sygnału to „miejsce”, nie zamiana; prereg, §10 i kandydat L2 `down` bez zmian — **decyzja zespołu: hipoteza wtórna na T albo poprawka planu**; domieszka 346 wariantów kodonu start (F4) — decyzja zespołu · **E6 etap 0: sondy na rozszerzonym odczycie** (OpenSpec `e6-stage0-probes`, eksploracyjne): najlepsza próba Z2 (`site`+`near`+`down`) 0,564 vs sonda `down` 0,558 (G1 +0,006, p_Holm 0,19) → reguła S5: **etap 1 w tej formie nieuzasadniony**; nadal < trinuc (−0,019); RC nic nie wnosi; diagnostyka: CpG 0,502, pełny trinuc 0,587 — sygnał trinuc ≠ mutowalność; dalsze kroki (phyloP) — decyzja zespołu · **E5: dostrajanie** (OpenSpec `e5-finetune`, eksploracyjne, 1 seed, 3 bloki, 3 epoki): FT(`pre`) 0,568 vs FT(`rand`) 0,534 (**F2 +0,034**, praktycznie istotne — pretraining pomaga dostrajaniu), vs sonda `pre` +0,011, ale nadal < trinuc (−0,015); badanie „jak przegonić trinuc” w dzienniku (głowa na pozycji wariantu + RC, phyloP jako cel pomocniczy — decyzje zespołu) · **E4: sondy łączone** (OpenSpec `e4-combined`, eksploracyjne): trinuc + `pre` L2 = 0,610 vs trinuc 0,582 (**Q1 +0,027**, praktycznie istotne) i vs trinuc + `rand` 0,600 (**Q2 +0,009**, istotne, ale małe); AUC wewnątrz klas trinuc `pre` − `rand` +0,020 — `pre` wnosi informację ponad trinuc, ok. 2/3 przyrostu daje sama architektura · wcześniej S_main: H1 istotne, ale małe (+0,018), pre (0,559) < trinuc (0,582); kandydat prereg L2 `down` C=1 · `docs/teoria.html` (`docs-teoria` aktywna) · LLR < 0,5 to wyuczony sygnał o odwrotnym znaku (+LLR 0,535; eksploracja w dzienniku) · `pytest -q`: 519 passed, 3 skipped (`--slow`)

| Moduł / skrypt | Stan |
|---|---|
| `utils.py` — urządzenie, ziarna, config, `write_meta`, SHA-256, `find_clinvar_files`, `df_to_markdown` | gotowe + testy |
| `genome.py` — kodowanie liter, parser FASTA, `base_at` / `bases_at`, `reverse_complement`, `load_chrom` | gotowe + testy |
| `clinvar.py` — parser VCF, normalizacja `CLNSIG`, gwiazdki, filtry **F1–F10** + `Funnel`, `leakage_report` | gotowe + testy |
| `windows.py` — `window_bounds`, `valid_window_mask` (treść F9), `extract_windows`, `make_alt_window` | gotowe + testy |
| `model.py` — `DNAGPT` (§8, 4 871 424 param.), `GPTConfig.from_config`, `count_params`; `forward → (logits, loss, hidden h_0…h_6)` | gotowe + testy (`test_model`, pełne przeuczenie: `pytest --slow`) |
| `data_lm.py` — `LMSampler` (§9.1: okno 513, bez N, RC przed podziałem, stan RNG), `make_val_set` / `val_set_from_config` | gotowe + testy (`test_data_lm`); `batch(64)` ≈ 10 ms na mmap |
| `train_lm.py` + `scripts/04_train_lm.py` — AdamW (bez decay dla osadzeń/LN/biasów), rozgrzewka + cosinus, **akumulacja 4 × 16**, checkpointy z wznawianiem, `log.csv`, `--smoke` / `--random` | gotowe + testy (`test_train_lm`, w tym wznowienie §17) |
| `metrics.py` — metryki §14.1 + liczności, bootstrap po genach (`GeneBootstrap`, wspólne próby dla CI i porównań), `paired_bootstrap` (ΔAUC, p, `p_floor`), `permutation_test`, `seed_summary` | gotowe + testy (`test_metrics`; 1 000 powtórzeń na rozmiarze `S_main` ≈ 0,9 s) |
| `probe.py` — `run_probe`: regresja logistyczna (StandardScaler, `class_weight="balanced"`), OOF po foldach genowych, zagnieżdżony wybór C (GroupKFold po genach, tylko foldy treningowe, remis → mniejsze C), macierze rzadkie, bezpieczniki przecieku, podsumowanie z CI | gotowe + testy (`test_probe`; testy przecieku sprawdzone mutacjami) |
| `baselines.py` — trinukleotyd (192, one-hot), k-mery (Δ ALT−REF k=3…6 w 21 nt + skład okna k=1…4 = 5 780, CSR), nazwy cech; I/O sondy w `probe.py` (`load_features` z kontrolą kolejności ids, `save_oof`, `update_summary`) | gotowe + testy (`test_baselines` vs naiwna implementacja, `test_probe_runs`) |
| `scripts/06_baselines.py`, `07_probe.py` | gotowe, uruchomione dla baseline'ów → `features/baseline_*`, `results/probe/` |
| `extract.py` + `scripts/05_extract.py` — Δ ALT−REF z warstw 0–6 (REF i ALT w jednym przebiegu), pooling `down`/`site`, kontrola przyczynowości (próg 1e-4), zero-shot LLR site/seq, kontrola checkpointu (config, kompletny trening) | gotowe + testy (`test_extract`); uruchomione: 6 modeli × 2 zbiory, ≈ 25 min, 1,8 GB |
| `combined.py` + `scripts/07c_combined.py` — sondy na połączonych blokach cech (A–D), przyrost Q1–Q3, AUC wewnątrz klas trinuc × fold | gotowe + testy (`test_combined`); uruchomione → `results/probe/combined/`, `results/tables/T3_combined.csv` |
| `finetune.py` + `scripts/07d_finetune.py` — dostrajanie modelu obciętego do 3 bloków z głową na Δ `down`, foldy genowe z walidacją (k+1) mod 5, pomiar czasu (FT4), analiza F1–F3 | gotowe + testy (`test_finetune`); uruchomione → `results/finetune/`, `results/tables/T4_finetune.csv` |
| `stage0.py` + `scripts/07e_stage0.py` — nowe bloki Δ (`near` 257–259, przebieg RC: `rc_site`, `rc_down`, `rc_llr`), rejestr prób Z1–Z4, analiza G1–G3, reguła S5, diagnostyka D-trinuc i D-LLR | gotowe + testy (`test_stage0`); uruchomione → `results/probe/stage0/`, `results/tables/T5_stage0.csv` |
| `absread.py` + `scripts/07f_abs_readout.py` — bezwzględne stany h(REF), h(ALT) w pozycjach 255–257, rejestr prób A1–A3, sondy pomocnicze M/K/W, analiza P1–P3, reguła R5, rozkład AUC (gen / klasa trinuc / między klasami) | gotowe + testy (`test_absread`); uruchomione → `results/probe/abs/`, `results/tables/T6_abs_readout.csv` |
| `prereg.py` + `scripts/07g_prereg.py` — prerejestracja oceny na T: deklaracje z configu, warstwa i C każdej metody z wyników `S_main` (moda z foldów), walidacja hipotez, sumy SHA-256 źródeł, odmowa nadpisania | gotowe + testy (`test_prereg`, w tym strażnik zapisanego pliku); uruchomione → `results/prereg.json`, `results/prereg.md` |
| `timetest.py` + `scripts/08_predict_timetest.py` — aneks do prerejestracji, cechy T i zbioru dodatkowego X, sondy końcowe ze stałym C, próba generalna na `S_main`, predykcje dla T, manifest, kontrole | kod + testy (`test_timetest`); aneks zapisany (tag `prereg-a1`); uruchomione → `results/timetest/` (predykcje, manifest, współczynniki 40 sond, `rehearsal.json`, `checks.json`) |
| `evaluate.py` + `scripts/09_evaluate_timetest.py` — ewaluacja zamrożonych predykcji: warunki dostępu do etykiet, metryki, H3/H1-T/W1–W4 z Holmem, analizy opisowe i wrażliwości, T7, F3, dziennik uruchomień | kod + testy (`test_evaluate`); próba na `S_main` zaliczona; **`--unseal` uruchomione raz 2026-11-24** → `results/timetest/metrics.json`, `results/tables/T7_timetest.csv`, `results/figures/F3_timetest.*` |
| `mutagenesis.py` + `scripts/10_mutagenesis.py`, `scripts/11_figures.py` — wybór 20 wariantów (reguła, przez `09 --select-mutagenesis`), zamiany ±50 nt w REF i ALT, Δ wyniku sondy z zapisanych współczynników, kontrola na `rand`, podsumowanie; wykresy F2, F4, F5, F6 w `plots.py` | gotowe + testy (`test_mutagenesis`, `test_plots`); uruchomione → `results/mutagenesis/`, `results/figures/F2–F6`, `results/tables/F5_learning_curve.csv` |
| `report.py` + `scripts/12_report_tables.py` — tabele do sprawozdania z plików `results/` (deterministyczne) | gotowe + testy (`test_report`: aktualność tabel, README wymienia wszystkie skrypty, szkic oznaczony); → `docs/sprawozdanie_tabele.md` |
| `analysis.py`, `plots.py`, `scripts/07b_layers_s.py` — plan analizy S_main (D1–D6): macierz AUC z bootstrapu dla wszystkich metod, H1 (krzywa Δ, jednoczesny CI, L0, (i)/(ii)), H2 (Holm), LLR, reguła warstwy, F1, T2; `metrics.py` + `paired_bootstrap_multi`, `simultaneous_ci`, `classify_effect` | gotowe + testy (`test_analysis`, `test_plots`); uruchomione → `results/probe/`, `results/tables/T2_probe.csv`, `results/figures/F1_layers.*` |
| `scripts/00_download.sh`, `01_prepare_genome.py` | gotowe, uruchomione na pełnych danych |
| `scripts/02_build_variants.py` (zbiory + plomba + raport QC), `03_build_windows.py` | gotowe, uruchomione |
| `configs/default.yaml` | parametry z §18 + sekcje `paths`, `qc`, progi ostrzeżeń |
| `tests/` | `test_genome`, `test_utils`, `test_clinvar`, `test_windows`, `test_leakage`, `test_sealed_access`, `test_model`, `test_data_lm`, `test_train_lm`, `test_metrics`, `test_probe`, `test_baselines`, `test_probe_runs`, `test_extract`, `test_analysis`, `test_plots`, `test_docs_teoria`, `test_combined`, `test_finetune`, `test_stage0`, `test_absread`, `test_prereg`, `test_timetest`, `test_evaluate`, `test_mutagenesis`, `test_report` + `synthetic.py` (m.in. `make_variant_scores`, `make_probe_data`); marker `slow` w `conftest.py` |
| środowisko | Python 3.11.15, torch 2.14.1, MPS dostępne (`.venv` odtworzony przez `uv` 2026-11-14, te same wersje pakietów) |

**Dane gotowe na dysku:** genom 23 chromosomy / 3 031 042 417 nt · `S_all` 81 579 · **`S_main` 36 893** (31 292 B / 5 601 P, 6 478 genów, foldy 0–4) · **`T` 7 303** (etykiety zaplombowane) · `windows_S.npy` (36 893×512), `windows_T.npy` (7 303×512). Zgodność REF z genomem **100%**. Raport: `results/qc/data_report.md`.

**Trening:** akumulacja **4 × 16** (= partia 64; decyzja zespołu, 8 GB RAM). Próbny 800 kroków (MPS): val 1,624 → **1,307** (< ln 4), 2,37 s/krok → pełny 16 000 kroków ≈ **10,7 h** (< 12 h, §9.5 — liczba kroków bez zmian, chyba że zespół zdecyduje inaczej). Gotowe: `rand_s0…s2`, `smoke`, **`pre_s0…s2`** (val 1,1531 / 1,1536 / 1,1556 → 1,154 ± 0,001; 6,3–6,7 h każdy) (2026-11-14: val 1,1531, 1,41 s/krok → 6,3 h; szybciej niż w próbie, bo bez Jupyter/VS Code). Szczegóły: `checkpoints/README.md`.

**Uwaga do modelowania:** `S_main` jest mocno niezrównoważone — **5,6:1** (B:P), bo wykluczenie genów `T` usunęło głównie warianty chorobotwórcze. Stąd AUC jako metryka główna i `class_weight="balanced"` w sondzie (§12).

**E2 — model i pretraining (§8–9) zakończony 2026-11-15.** **K3 zaliczony 2026-11-24** (tag `prereg`) · **K4 zaliczony 2026-11-24** (tagi `prereg-a1`, `predictions-sealed`). **Wydanie `v1.0` — 2026-11-24.** `run_all.sh` nie powstanie (decyzja zespołu); sprawozdanie końcowe pisze zespół. „AUC wewnątrz genów” — analiza opisowa w prerejestracji. K2–K4 do przesunięcia (decyzja zespołu → dziennik).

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
python scripts/04_train_lm.py --config configs/default.yaml --tag rand_s0 --seed 0 --random   # model losowy, 0 kroków
python scripts/05_extract.py --config configs/default.yaml                       # Δ z warstw + LLR, 6 modeli × S_main, T
python scripts/06_baselines.py --config configs/default.yaml                      # cechy baseline'ów S_main + T
python scripts/07_probe.py --config configs/default.yaml --features baseline_kmer  # sonda → results/probe/
python scripts/07_probe.py --config configs/default.yaml --features pre_s0 --pool down   # warstwy 0–6 jednego modelu
python scripts/07b_layers_s.py --config configs/default.yaml                     # wszystkie sondy + H1/H2/LLR, T2, F1
python scripts/07c_combined.py --config configs/default.yaml                     # sondy łączone (trinuc + pre/rand/k-mery), Q1–Q3, T3
python scripts/07d_finetune.py --config configs/default.yaml [--measure]         # dostrajanie pre_s0/rand_s0 (~5 h MPS), F1–F3, T4
python scripts/07e_stage0.py --config configs/default.yaml [--extract-only]     # etap 0: near + RC, Z1–Z4 × 6 modeli (~3 h MPS), G1–G3, S5, T5
python scripts/07f_abs_readout.py --config configs/default.yaml [--extract-only] # odczyt bezwzględny: A1–A3 + M/K/W × 6 modeli (~2,5 h MPS), P1–P3, R5, T6
python scripts/07g_prereg.py --config configs/default.yaml [--dry-run]           # prerejestracja: results/prereg.json + prereg.md z wyników S_main (nie nadpisuje)
python scripts/08_predict_timetest.py --config configs/default.yaml --stage {addendum,features,rehearsal,predict}  # predykcje dla T (e8-predict-t); nie nadpisuje aneksu ani pliku predykcji
python scripts/09_evaluate_timetest.py --config configs/default.yaml --rehearsal   # próba ewaluacji na S_main (bez etykiet T); `--unseal` TYLKO na wyraźną prośbę zespołu i po tagu predykcji (zasada 1)
python scripts/10_mutagenesis.py --config configs/default.yaml                    # mutageneza in silico dla results/mutagenesis/selected.csv (~5 min MPS), F6
python scripts/11_figures.py --config configs/default.yaml                       # wykresy F2, F4, F5
python scripts/12_report_tables.py                                               # tabele do sprawozdania → docs/sprawozdanie_tabele.md (po każdej zmianie wyników)
```

## Konwencje

- Python 3.11, typowanie, docstringi; komentarze mogą być po polsku.
- Kodowanie liter: A=0, C=1, G=2, T=3, N=4. Pozycje VCF są 1-based, tablice genomu 0-based.
- Okno 512, wariant na indeksie 256. Warstwy do sondowania: 0 (osadzenie) … 6.
