# CLAUDE.md — Wyrocznia DNA

Uczniowski projekt badawczy (konkurs NAUKOLATEK): mały model językowy DNA (GPT, PyTorch) uczony na genomie GRCh38; sprawdzamy, czy jego reprezentacje odróżniają warianty missense łagodne od chorobotwórczych (ClinVar) i czy przewidują reklasyfikację historycznych VUS.

**Specyfikacja: `TECHNICAL.md` — przeczytaj odpowiednią sekcję przed każdym zadaniem i trzymaj się jej.** Plan: `PLAN_REALIZACJI.md`.

## Twarde zasady

1. **Nigdy nie otwieraj, nie czytaj, nie listuj i nie importuj niczego z `data/sealed/`.** Ścieżka `sealed` może wystąpić tylko w `scripts/02_build_variants.py` (zapis) i `scripts/09_evaluate_timetest.py` (odczyt). Nie uruchamiaj `09_evaluate_timetest.py`, chyba że użytkownik wprost o to poprosi i istnieje tag `predictions-sealed`.
2. Nie zmieniaj reguł filtrów, podziałów, hiperparametrów ani `results/prereg.json` bez wyraźnej prośby — to decyzje metodologiczne zespołu.
3. Kod niezależny od urządzenia: `get_device()` z `utils.py` (cuda → mps → cpu). Na MPS float32.
4. Wszystkie parametry z `configs/default.yaml`; skrypty przyjmują `--config` i zapisują `meta.json` (config + git commit).
5. Nie dodawaj zależności spoza `requirements.txt` bez pytania. Nie używaj pysam/cyvcf2.
6. Każda nowa funkcja = test w `tests/`. Po zmianach uruchom `pytest -q` i pokaż wynik.
7. Nie commituj `data/`, `checkpoints/`, `features/`.
8. Jedno zadanie na sesję; na koniec krótko wyjaśnij, co kod robi (zespół musi umieć to wytłumaczyć jury).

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
