## Why

Model (`model.py`) i sampler (`data_lm.py`) są gotowe, ale nie ma pętli treningowej, a pretraining
to ścieżka krytyczna projektu. K2 minął, a każdy model to ≈ 11 h na M1. Partia 64 × 512 z §9.2
nie mieści się w 8 GB RAM MacBooka (pomiar w dzienniku z 2026-10-21). **Zespół zdecydował się na
akumulację gradientu 4 × 16**, która matematycznie daje tę samą partię 64, więc hiperparametry
z §9.2 zostają bez zmian. Bez tej zmiany nie wystartuje ani trening próbny, ani nocny przebieg `pre_s0`.

## What Changes

- **Nowy moduł `src/wyrocznia/train_lm.py`**: logika treningu, importowalna i testowalna:
  - AdamW, β = (0,9; 0,95), weight decay 0,1 **bez decay dla LayerNorm, biasów i osadzeń**
    (osadzenie liter jest związane z głową wyjściową, więc ono też bez decay);
  - lr: rozgrzewka liniowa 500 kroków do 6e-4, potem cosinus do 6e-5;
  - **akumulacja gradientu:** jeden krok = `batch_size / micro_batch` mikropartii, strata dzielona
    przez liczbę mikropartii, przycinanie gradientu 1,0 na pełnym gradiencie po akumulacji;
  - walidacja co `eval_every` na stałym zbiorze 2000 okien (w mikropartiach, `no_grad`);
  - checkpoint co `ckpt_every` + ostatni, zawartość wg §9.4 **plus stan samplera**;
    wznawianie z checkpointu daje dokładnie ten sam przebieg;
  - log `log.csv` (`step, train_loss, val_loss, lr, tokens_seen, sec_per_step`), przy wznowieniu
    przycinany do kroku checkpointu;
  - kontrole z §9.5 wypisywane w trakcie: strata na starcie ≈ ln 5, porównanie z ln 4,
    szacowany czas pełnego treningu.
- **Nowy skrypt `scripts/04_train_lm.py`**: cienkie CLI: `--config`, `--tag`, `--seed`, `--smoke`
  (`smoke_steps` = 800), `--resume PATH`, `--random` (0 kroków, zapis samej inicjalizacji jako
  `rand_s<seed>`, §9.3). Zapisuje `meta.json`.
- **Config:** nowy klucz `train.micro_batch: 16`. `batch_size: 64` i wszystkie inne parametry bez
  zmian. Wpis do `TECHNICAL.md` §9.2/§18 i do dziennika.
- **Testy** `tests/test_train_lm.py` (w tym `test_train_resume` z §17): równoważność 4 × 16 ≡ 64,
  harmonogram lr, grupy decay, wznowienie 10 + 10 ≡ 20, `--random` ≡ inicjalizacja `pre`,
  zawartość checkpointu i logu. Wszystko na CPU, mini-modelu i sztucznym genomie.
- **Trening próbny** (800 kroków na MPS) w ramach zmiany: czy strata spada poniżej ln 4, ile s/krok,
  szacunek czasu pełnego treningu. Wynik idzie do dziennika i `checkpoints/README.md`.

**Liczba kroków zostaje 16 000** (config). §9.5 mówi: jeśli trening próbny pokaże > 12 h, zespół
zmniejsza do 8 000 i zapisuje decyzję w dzienniku. Skrypt tylko to sygnalizuje, nie decyduje sam.

**Poza zakresem:** pełne nocne przebiegi `pre_s0…s2` (uruchamia zespół), wykres krzywej uczenia
F5 (`plots.py`), ekstrakcja (§10), zapisywanie checkpointu przy Ctrl-C, `torch.compile`,
mieszana precyzja.

## Capabilities

### New Capabilities

- `lm-pretraining`: pętla pretrainingu DNA-GPT: optymalizator i harmonogram, akumulacja gradientu,
  walidacja, checkpointy i dokładne wznawianie, log, przebiegi `pre`/`rand`, trening próbny,
  CLI `04_train_lm.py` oraz testy tych gwarancji.

### Modified Capabilities

(brak; `lm-data-sampling` już daje `batch(n)` i stan RNG, `dna-gpt-model` daje stratę)

## Impact

- **Nowy kod:** `src/wyrocznia/train_lm.py`, `scripts/04_train_lm.py`, `tests/test_train_lm.py`.
- **Zmienione:** `configs/default.yaml` (+ `train.micro_batch`), `TECHNICAL.md` (§9.2, §18: jedno
  zdanie + klucz), `checkpoints/README.md` (polecenia, `--random`, `--smoke`), `CLAUDE.md` (polecenia).
- **Dane / dysk:** czyta `data/genome/*.npy`; zapisuje do `checkpoints/<tag>/` (w `.gitignore`).
  Checkpoint ≈ 60 MB (wagi + stan AdamW), 17 na przebieg → ≈ 1 GB / model, ≈ 3 GB na 3 seedy
  (wolne 19 GB).
- **Zależności:** brak nowych.
- **Konsumenci:** `05_extract.py` (wczytuje `checkpoints/<tag>/step_<n>.pt` → `model`).
