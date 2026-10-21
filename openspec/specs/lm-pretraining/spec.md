# lm-pretraining Specification

## Purpose
Pętla pretrainingu DNA-GPT (TECHNICAL §9.2–9.5, `train_lm.py`, `scripts/04_train_lm.py`): AdamW z grupami weight decay, rozgrzewka + cosinus, akumulacja gradientu (partia 64 = 4 × 16), walidacja na stałym zbiorze, checkpointy z dokładnym wznawianiem, log, przebiegi `pre_s*` / `rand_s*` i kontrole poprawności.

## Requirements
### Requirement: Efektywna partia przez akumulację gradientu

Jeden krok treningu MUST składać się z `batch_size / micro_batch` mikropartii po `micro_batch`
okien, ze stratą każdej mikropartii podzieloną przez ich liczbę, a przycinanie gradientu
(`grad_clip`) MUST działać na pełnym gradiencie po akumulacji. Wartości MUST pochodzić z
`train.batch_size` i `train.micro_batch`; `batch_size` niepodzielne przez `micro_batch` MUST dawać
`ValueError`.

#### Scenario: 4 × 16 równoważne 1 × 64

- **WHEN** ten sam model i ten sam seed wykonują jeden krok raz z `micro_batch = 16`, raz z
  `micro_batch = 64` (`batch_size = 64`, CPU)
- **THEN** wagi po kroku są równe z tolerancją `atol = 1e-6`

#### Scenario: Zły podział

- **WHEN** `batch_size = 64`, `micro_batch = 24`
- **THEN** trening zgłasza `ValueError` przed pierwszym krokiem

### Requirement: Optymalizator AdamW z grupami weight decay

Optymalizator MUST być AdamW z `betas` i `weight_decay` z configu. Weight decay MUST dotyczyć
wyłącznie wag warstw `nn.Linear`; parametry `nn.LayerNorm`, wszystkie biasy i osadzenia
(`tok`, `pos`, w tym związana z `tok` głowa) MUST mieć decay 0. Każdy parametr MUST należeć do
dokładnie jednej grupy.

#### Scenario: Podział parametrów

- **WHEN** zbudowano optymalizator dla pełnego modelu
- **THEN** suma rozmiarów obu grup = `count_params(model)`, a `tok.weight` i `pos.weight`
  są w grupie z decay 0

### Requirement: Harmonogram lr: rozgrzewka liniowa i cosinus

Współczynnik uczenia MUST rosnąć liniowo przez `warmup` kroków do `lr`, a potem maleć
cosinusowo do `min_lr` w ostatnim kroku przebiegu (`total_steps`). Harmonogram MUST mieć stan
zapisywalny w checkpoincie i MUST działać także dla `total_steps ≤ warmup`.

#### Scenario: Punkty charakterystyczne

- **WHEN** harmonogram ma `warmup = 500`, `total_steps = 16000`, `lr = 6e-4`, `min_lr = 6e-5`
- **THEN** lr w kroku 499 = 6e-4, w kroku 15 999 ≈ 6e-5, i nie rośnie po kroku 499

#### Scenario: Krótki przebieg

- **WHEN** `total_steps = 10`, `warmup = 500`
- **THEN** harmonogram nie dzieli przez zero i lr pozostaje w przedziale `(0, lr]`

### Requirement: Seed ustala inicjalizację i kolejność danych

Przebieg z seedem *k* MUST budować model po `set_seed(k)` bez innych losowań torch pomiędzy,
a sampler MUST dostać ten sam seed *k*. Przebieg z 0 kroków (`rand_s<k>`) MUST zapisać
wagi identyczne z wagami początkowymi przebiegu `pre_s<k>`.

#### Scenario: Model losowy = start modelu trenowanego

- **WHEN** wykonano `train(steps=0, seed=k)` oraz `build_model(cfg, k)`
- **THEN** wagi w `step_0.pt` są równe (`torch.equal`) wagom z `build_model`

### Requirement: Checkpoint i dokładne wznawianie

Checkpoint `out_dir/step_<n>.pt` MUST być zapisywany co `ckpt_every` kroków i po ostatnim kroku,
atomowo (plik tymczasowy + zamiana). MUST zawierać: `model`, `optimizer`, `scheduler`, `step`,
`config`, `git_commit`, stany RNG (python, numpy, torch), stan samplera, `seed`, `total_steps`.
Wznowienie MUST odtworzyć wszystkie te stany i MUST odrzucić (`ValueError`) checkpoint
o innym configu (poza `paths`), innym seedzie albo innej liczbie kroków.

#### Scenario: Wznowienie bit w bit na CPU

- **WHEN** mini-model trenuje 20 kroków ciągiem, a osobno 10 kroków, potem wznowienie
  z `step_10.pt` i kolejne 10
- **THEN** wagi końcowe są równe (`torch.equal`) i wiersze logu (poza `sec_per_step`) są identyczne

#### Scenario: Niezgodny config

- **WHEN** `--resume` wskazuje checkpoint z innym `lr` niż bieżący config
- **THEN** trening zgłasza `ValueError` i nie wykonuje żadnego kroku

### Requirement: Log treningu

Trening MUST pisać `out_dir/log.csv` z kolumnami `step, train_loss, val_loss, lr, tokens_seen,
sec_per_step`, po jednym wierszu na krok. `val_loss` MUST być wypełnione w kroku 1, w każdym
kroku podzielnym przez `eval_every` i w ostatnim; w pozostałych puste. Przy wznowieniu z kroku
*n* wiersze o `step > n` MUST zostać usunięte przed dopisywaniem.

#### Scenario: Wiersze po przerwaniu

- **WHEN** log zawiera kroki 1–14, a wznowienie startuje z `step_10.pt`
- **THEN** po zakończeniu log ma każdy krok dokładnie raz

### Requirement: Walidacja na stałym zbiorze

Strata walidacyjna MUST być liczona na zbiorze z `val_set_from_config`, w trybie `eval`,
bez gradientu, w mikropartiach `micro_batch`, jako średnia ważona liczbą okien.

#### Scenario: Niezależność od mikropartii

- **WHEN** strata walidacyjna jest liczona z `micro_batch` 16 i 64 dla tego samego modelu
- **THEN** wyniki są równe z tolerancją `1e-5`

### Requirement: Skrypt 04_train_lm.py

`scripts/04_train_lm.py` MUST przyjmować `--config`, `--tag`, `--seed`, `--smoke`
(`train.smoke_steps` kroków zamiast `train.steps`), `--resume PATH` i `--random` (0 kroków),
zapisywać do `<paths.checkpoints>/<tag>/` razem z `meta.json` (config, commit, urządzenie,
seed, kroki, `micro_batch`) i używać urządzenia z `get_device()`.

#### Scenario: Model losowy

- **WHEN** uruchomiono `04_train_lm.py --tag rand_s0 --seed 0 --random`
- **THEN** powstaje `checkpoints/rand_s0/step_0.pt` i `meta.json`, bez żadnego kroku treningu

### Requirement: Kontrole poprawności z §9.5

Skrypt MUST wypisać stratę walidacyjną po kroku 1 z ostrzeżeniem, gdy odbiega od ln 5 o więcej
niż 0,15, a po zakończeniu: stratę końcową wobec ln 4, medianę `sec_per_step` i szacowany czas
`mediana × train.steps`, z ostrzeżeniem, gdy przekracza 12 h. Skrypt MUST NOT zmieniać sam
liczby kroków ani przerywać treningu z powodu tych kontroli.

#### Scenario: Szacunek po treningu próbnym

- **WHEN** zakończył się przebieg `--smoke`
- **THEN** wypisany jest szacowany czas pełnego treningu w godzinach i ostrzeżenie, jeśli > 12 h

### Requirement: Testy w tests/test_train_lm.py

Projekt MUST mieć `tests/test_train_lm.py` pokrywający wymagania tej specyfikacji na CPU,
z mini-konfiguracją modelu i sztucznym genomem, bez plików z `data/`, w czasie rzędu sekund.

#### Scenario: Czysty klon

- **WHEN** `pytest -q tests/test_train_lm.py` uruchomiono bez katalogu `data/`
- **THEN** wszystkie testy przechodzą, żaden nie jest pomijany z powodu braku danych
