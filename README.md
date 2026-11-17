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

## 3. Potok przetwarzania

```bash
python scripts/01_prepare_genome.py --config configs/default.yaml   # genom → data/genome/*.npy
python scripts/02_build_variants.py --config configs/default.yaml   # ClinVar → zbiory S_main / T
python scripts/03_build_windows.py  --config configs/default.yaml   # okna 512 nt
python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0
python scripts/05_extract.py ...                                    # reprezentacje 7 warstw
python scripts/06_baselines.py ... && python scripts/07_probe.py ...  # Eksp. 1–2
python scripts/08_predict_timetest.py ...                           # predykcje → tag predictions-sealed
python scripts/09_evaluate_timetest.py ...                          # Eksp. 3 (dopiero po tagu!)
```

Wszystkie parametry siedzą w `configs/default.yaml`; każdy skrypt zapisuje obok
wyników `meta.json` (config + commit Git + urządzenie + wersje bibliotek).
`scripts/run_all.sh` odtworzy całość od `data/raw/`.

Przydatne przełączniki `01_prepare_genome.py`: `--fasta <plik>` (inne źródło genomu),
`--skip-existing` (dokończenie przerwanego kodowania), `--skip-sha` (bez kontroli sumy).

## 4. Plomba na etykietach z 2026 roku

Test czasowy (H3) ma sens tylko wtedy, gdy nikt nie podejrzał „przyszłości”.
Dlatego etykiety 2026 dla zbioru T leżą w `data/sealed/` i **otwiera je wyłącznie**
`scripts/09_evaluate_timetest.py`, uruchamiany dopiero po zacommitowaniu predykcji
(tag `predictions-sealed`). Pilnuje tego automatyczny test `tests/test_sealed_access.py`,
a `CLAUDE.md` zabrania wstępu do tego katalogu także asystentowi AI.

## 5. Struktura repozytorium

```
configs/        parametry (default.yaml)
data/           dane — poza repo; commitujemy tylko MANIFEST.json
  raw/          pobrane pliki, nietknięte
  genome/       genom zakodowany: A=0, C=1, G=2, T=3, N=4 (uint8, .npy)
  processed/    tabele wariantów i okna DNA
  sealed/       etykiety 2026 — NIE OTWIERAĆ (§13)
src/wyrocznia/  moduły: utils, genome, clinvar, windows, model, probe, metrics...
scripts/        00–10: kolejne kroki potoku + run_all.sh
tests/          pytest — musi przechodzić przed każdym commitem na main
results/        tabele, wykresy, metryki, prereg.json (commitowane)
docs/dziennik.md  co, kiedy i dlaczego zrobiliśmy
docs/teoria.html  teoria od zera dla zespołu i jury (liczby sprawdza tests/test_docs_teoria.py)
```

Tagi Git wyznaczają punkty, od których nic się już nie zmienia:
`data-v1` → `prereg` → `predictions-sealed` → `v1.0`.
