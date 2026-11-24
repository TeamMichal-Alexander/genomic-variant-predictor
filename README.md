# Wyrocznia DNA

Uczniowski projekt badawczy (NAUKOLATEK 2026). Uczymy mały model językowy DNA
(GPT, PyTorch) na genomie człowieka GRCh38 — bez żadnych etykiet klinicznych —
a potem sprawdzamy prostą sondą liniową, czy jego reprezentacje odróżniają
warianty missense **łagodne** od **chorobotwórczych** (ClinVar) i czy przewidują
reklasyfikację historycznych VUS.

| Hipoteza | Treść |
|---|---|
| H1 | model po pretrainingu > ten sam model z losowymi wagami |
| H2 | informacja o patogenności nie jest równa we wszystkich warstwach |
| H3 | na historycznych VUS (2023 → 2026) AUC > 0,5 |

**Wynik w skrócie (2026-11-24):** H3 potwierdzona (AUC 0,545 na 7 303 wariantach), ale metoda główna
przegrywa z prostym baseline'em trinukleotydowym (0,594) i na zbiorze T nie różni się istotnie od
modelu losowego; wkład pretrainingu potwierdzają dwie hipotezy wtórne. Szczegóły: sekcja 5.

Dokumenty: **`TECHNICAL.md`** (specyfikacja), **`PLAN_REALIZACJI.md`** (harmonogram),
`CLAUDE.md` (zasady pracy z asystentem AI), `docs/dziennik.md` (dziennik projektu),
**`docs/teoria.html`** (cała teoria projektu od zera — otwórz w przeglądarce, działa offline).

---

## 1. Instalacja

Wymagany **Python 3.11**.

```bash
git clone https://github.com/TeamMichal-Alexander/genomic-variant-predictor.git
cd genomic-variant-predictor

python3.11 -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# kontrola, czy PyTorch widzi akcelerator (mps = Apple Silicon, cuda = GPU)
python -c "import torch; print(torch.backends.mps.is_available(), torch.cuda.is_available())"
pytest -q
```

Kod sam wybiera urządzenie: `cuda` → `mps` → `cpu` (`get_device()` w `src/wyrocznia/utils.py`),
więc te same polecenia działają na MacBooku, Windowsie i w Google Colab.

## 2. Dane (~4 GB po rozpakowaniu)

```bash
bash scripts/00_download.sh
```

Skrypt pobiera genom GRCh38 z Ensembl i bieżące wydanie ClinVar, liczy sumy
SHA-256 i wpisuje je do `data/MANIFEST.json`. **Archiwalne wydanie ClinVar ze
stycznia 2023 trzeba wybrać ręcznie** (katalog archiwum zawiera wiele wydań) —
skrypt napisze, skąd je wziąć, i po wrzuceniu pliku do `data/raw/` uzupełni manifest.
Jest idempotentny: pliki już obecne pomija.

**Pliki trzymamy spakowane (`.gz`) i nie rozpakowujemy ich ręcznie.** Archiwum gzip
ma w sobie sumę kontrolną, więc urwane pobieranie wychodzi natychmiast (`gzip -t`);
po rozpakowaniu tracimy i tę kontrolę, i sumy md5 z NCBI. Skrypt sprawdza trzy rzeczy
i do manifestu wpisuje **tylko** pliki, które przeszły kontrolę:

1. `gzip -t` + md5 z NCBI,
2. FASTA zawiera wszystkie chromosomy z configu (1–22, X),
3. każdy VCF ma co najmniej 100 000 wierszy danych.

Ucięty plik jest groźniejszy niż brak pliku: nic się nie wysypie, a wyniki byłyby
policzone na ułamku danych.

Samych danych nie commitujemy (są w `.gitignore`) — commitujemy **manifest**,
czyli dowód, na jakich dokładnie plikach policzono wyniki.

## 3. Potok przetwarzania — pełna procedura uruchomienia

Skrypty uruchamia się po kolei; każdy przyjmuje `--config configs/default.yaml` i zapisuje obok
wyników `meta.json` (config + commit Git + urządzenie + wersje bibliotek). Czasy zmierzone na
laptopie Apple Silicon z 8 GB RAM (MPS); na CPU będą wielokrotnie dłuższe.

| Krok | Polecenie | Wejście → wyjście | Czas | Sprzęt |
|---|---|---|---|---|
| 0 | `bash scripts/00_download.sh` | → `data/raw/` (genom, ClinVar 2023 i bieżący), `data/MANIFEST.json` | zależnie od łącza | — |
| 1 | `python scripts/01_prepare_genome.py` | FASTA → `data/genome/*.npy` | kilka minut | CPU |
| 2 | `python scripts/02_build_variants.py` | ClinVar → `S_main`, `T_ids`; **zapisuje etykiety 2026 pod plombę** | minuty | CPU |
| 3 | `python scripts/03_build_windows.py` | zbiory → okna 512 nt | < 1 min | CPU |
| 4 | `python scripts/04_train_lm.py --tag pre_s0 --seed 0` (także seedy 1, 2) | genom → `checkpoints/pre_s*` | 6,3–6,7 h na model | MPS/GPU |
| 4b | `python scripts/04_train_lm.py --tag rand_s0 --seed 0 --random` (także 1, 2) | → `checkpoints/rand_s*` (0 kroków) | sekundy | — |
| 5 | `python scripts/05_extract.py` | modele × okna → `features/<tag>/` | ok. 25 min | MPS/GPU |
| 6 | `python scripts/06_baselines.py` | okna → cechy trinukleotydu i k-merów | < 1 min | CPU |
| 7 | `python scripts/07_probe.py --features baseline_kmer` | sonda jednego zestawu cech → `results/probe/` | minuty | CPU |
| 7b | `python scripts/07b_layers_s.py` | wszystkie sondy na `S_main`, H1, H2 → T2, F1 | ok. 1 h | CPU |
| 7c | `python scripts/07c_combined.py` | sondy łączone → T3 (eksploracyjne) | ok. 20 min | CPU |
| 7d | `python scripts/07d_finetune.py` | dostrajanie → T4 (eksploracyjne) | ok. 5 h | MPS/GPU |
| 7e | `python scripts/07e_stage0.py` | więcej pozycji i druga nić → T5 (eksploracyjne) | ok. 3 h | MPS/GPU |
| 7f | `python scripts/07f_abs_readout.py` | odczyt bezwzględny → T6 (eksploracyjne) | ok. 2,5 h | MPS/GPU |
| 7g | `python scripts/07g_prereg.py` | wyniki `S_main` → `results/prereg.json` (**nie nadpisuje**) | sekundy | CPU |
| 8 | `python scripts/08_predict_timetest.py --stage addendum` / `features` / `rehearsal` / `predict` | aneks, cechy T, próba generalna, `results/timetest/predictions.parquet` (**nie nadpisuje**) | ok. 50 min łącznie | MPS/GPU |
| 9 | `python scripts/09_evaluate_timetest.py --rehearsal` | próba ewaluacji na `S_main` (bez etykiet T) | < 1 min | CPU |
| 9 | `python scripts/09_evaluate_timetest.py --unseal` | **odczyt etykiet T** → `metrics.json`, T7, F3 | < 1 min | CPU |
| 9 | `python scripts/09_evaluate_timetest.py --select-mutagenesis` | wybór 20 wariantów do mutagenezy (**nie nadpisuje**) | sekundy | CPU |
| 10 | `python scripts/10_mutagenesis.py` | mapy wrażliwości → `results/mutagenesis/`, F6 | ok. 5 min | MPS/GPU |
| 11 | `python scripts/11_figures.py` | wykresy F2, F4, F5 | sekundy | CPU |
| 12 | `python scripts/12_report_tables.py` | tabele do sprawozdania → `docs/sprawozdanie_tabele.md` | sekundy | CPU |

Skrypty pomocnicze kontroli danych: `scripts/qc_cross_check_sample.py`,
`scripts/qc_verify_sample_clinvar.py` (próbka 100 wariantów, K1).

Przydatne przełączniki `01_prepare_genome.py`: `--fasta <plik>` (inne źródło genomu),
`--skip-existing` (dokończenie przerwanego kodowania), `--skip-sha` (bez kontroli sumy).

**Nie ma `scripts/run_all.sh`** (decyzja zespołu z 2026-11-24, odstępstwo od `PLAN_REALIZACJI.md`
i TECHNICAL §18): pełny potok trwa ok. 32 godziny, a kroków 7g, 8 i 9 celowo nie da się powtórzyć
„na ślepo” — pliki planu i predykcji są chronione przed nadpisaniem. Procedurą uruchomienia jest
powyższa tabela.

### Co da się powtórzyć

- Kroki 0–8 i 10–12 da się odtworzyć z samych danych publicznych i kodu.
- Krok 9 w trybach `--unseal` i `--select-mutagenesis` wymaga pliku etykiet 2026, którego **nie
  ma w repozytorium** (powstaje w kroku 2 z bieżącego wydania ClinVar; jego suma SHA-256 jest
  w `data/MANIFEST.json`).
- Istniejące `results/prereg.json`, `results/prereg_addendum.json` i
  `results/timetest/predictions.parquet` są zamrożone tagami — skrypty odmawiają ich nadpisania,
  a `08 --stage predict` uruchomiony ponownie tylko porównuje sumy.

## 4. Plomba na etykietach z 2026 roku

Test czasowy (H3) ma sens tylko wtedy, gdy nikt nie podejrzał „przyszłości”.
Dlatego etykiety 2026 dla zbioru T leżą w `data/sealed/` i **otwiera je wyłącznie**
`scripts/09_evaluate_timetest.py`. Pilnuje tego automatyczny test `tests/test_sealed_access.py`,
a `CLAUDE.md` zabrania wstępu do tego katalogu także asystentowi AI.

**Stan:** etykiety zostały otwarte **raz, 2026-11-24**, po zamrożeniu predykcji. Kolejność
zdarzeń potwierdzają tagi wypchnięte na GitHub przed każdym następnym krokiem:

| Tag | Co zamraża |
|---|---|
| `data-v1` | zbiory `S_main` i `T`, okna; etykiety T pod plombą |
| `prereg` | `results/prereg.json`: metoda główna, komparatory, hipotezy H3, H1-T, W1–W4 |
| `prereg-a1` | `results/prereg_addendum.json`: parametry analiz wrażliwości, kontrole (bez hipotez) |
| `predictions-sealed` | `results/timetest/predictions.parquet`: wyniki dla 7 303 wariantów T |
| `v1.0` | komplet wyników, dokumentów i materiałów |

Między `prereg-a1` a `predictions-sealed` wypchnięty został też kod ewaluacji (sprawdzony próbą
na `S_main`), więc sposób liczenia wyników był ustalony przed powstaniem predykcji.

## 5. Wyniki — gdzie co jest

| Plik | Zawartość |
|---|---|
| `results/tables/T1_data.csv` | lejek filtrów, liczności zbiorów |
| `results/tables/T2_probe.csv` | sondy na `S_main`: model × warstwa × pooling |
| `results/tables/T3_combined.csv` … `T6_abs_readout.csv` | eksperymenty eksploracyjne E4–E7 |
| `results/tables/T7_timetest.csv` | **test czasowy na T**: metody i hipotezy z werdyktami |
| `results/figures/F1_layers` | AUC według warstwy |
| `results/figures/F2_roc_S`, `F4_confusion`, `F5_learning_curve` | ROC na `S_main`, macierze pomyłek, krzywe uczenia |
| `results/figures/F3_timetest` | test czasowy: ROC na T i test permutacyjny |
| `results/figures/F6_mutagenesis_*` | mutageneza in silico (opisowo) |
| `results/timetest/metrics.json` | wszystkie liczby testu czasowego |
| `results/prereg.md`, `results/prereg_addendum.md` | plan oceny w wersji czytelnej |
| `docs/sprawozdanie_tabele.md` | tabele do sprawozdania, generowane z wyników |
| `docs/sprawozdanie_szkic.md` | **szkic** sprawozdania — materiał roboczy dla zespołu |

Najkrótsze streszczenie wyników: `docs/teoria.html`, rozdział 12; pełna historia z datami
i powodami decyzji: `docs/dziennik.md`.

## 6. Struktura repozytorium

```
configs/        parametry (default.yaml)
data/           dane — poza repo; commitujemy tylko MANIFEST.json
  raw/          pobrane pliki, nietknięte
  genome/       genom zakodowany: A=0, C=1, G=2, T=3, N=4 (uint8, .npy)
  processed/    tabele wariantów i okna DNA
  sealed/       etykiety 2026 — czyta je tylko skrypt 09 (§13)
src/wyrocznia/  moduły: utils, genome, clinvar, windows, model, probe, metrics, analysis,
                combined, finetune, stage0, absread, prereg, timetest, evaluate, mutagenesis, report...
scripts/        00–12: kolejne kroki potoku
tests/          pytest — musi przechodzić przed każdym commitem na main
results/        tabele, wykresy, metryki, prereg.json, predykcje (commitowane)
openspec/       plany zmian (archiwum) i specyfikacje zachowań
docs/dziennik.md  co, kiedy i dlaczego zrobiliśmy
docs/teoria.html  teoria od zera dla zespołu i jury (liczby sprawdza tests/test_docs_teoria.py)
```

Tagi Git wyznaczają punkty, od których nic się już nie zmienia:
`data-v1` → `prereg` → `prereg-a1` → `predictions-sealed` → `v1.0`.
