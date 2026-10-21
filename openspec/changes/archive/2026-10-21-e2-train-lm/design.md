## Context

Gotowe klocki:

```
 configs/default.yaml ─┬─► GPTConfig.from_config ─► DNAGPT(...)  forward(x, y) → (logits, loss, _)
                       ├─► LMSampler.from_config(cfg, genome, seed)  batch(n), state_dict()
                       └─► val_set_from_config(cfg, genome)          2000 × 512, stały
 utils: get_device, set_seed, write_meta, git_commit, resolve_path
 genome: load_genome (mmap)
```

Pomiary z dziennika (M1 8 GB, MPS): mikropartia 16 × 512 → 0,62 s / krok, 2,1 GB pamięci;
partia 64 nie mieści się (swap). Krok z akumulacją 4 × 16 ≈ 2,5 s, czyli 16 000 kroków ≈ 11 h,
tuż pod progiem 12 h z §9.5. Sampler: `batch(16)` ≈ 3 ms, pomijalny.

Wymagania z TECHNICAL: §9.2 (hiperparametry), §9.3 (`pre_s*`, `rand_s*`; seed ustala inicjalizację
**i** kolejność danych), §9.4 (zawartość checkpointu, log), §9.5 (kontrole), §17
(`test_train_resume.py`: 20 kroków == 10 + wznowienie + 10, CPU, mały model).

## Goals / Non-Goals

**Goals:**

- Pętla treningowa zgodna z §9.2–9.5, której efektywna partia to dokładnie 64 okna niezależnie
  od podziału na mikropartie.
- Wznowienie po przerwie (zamknięta pokrywa, restart, brak prądu) daje **bit w bit** ten sam
  przebieg na CPU, więc nocny trening można przerwać bez utraty powtarzalności.
- `rand_s<k>` = dokładnie inicjalizacja, od której startuje `pre_s<k>`. Porównanie H1 jest wtedy
  czyste: jedyna różnica to trening.
- Testowalność: logika w `src/`, skrypt tylko parsuje argumenty i ładuje genom.

**Non-Goals:**

- Uruchomienie pełnych przebiegów (robi to zespół, w nocy).
- Wykres F5, `plots.py`.
- Zapis checkpointu przy Ctrl-C / SIGTERM: strata ≤ 1000 kroków (≈ 40 min) jest do przyjęcia,
  a obsługa sygnałów to dodatkowe ryzyko błędu.
- `torch.compile`, autocast, wielu workerów: dopiero jeśli trening próbny pokaże > 12 h.

## Decisions

### D1. Logika w `src/wyrocznia/train_lm.py`, skrypt `04_train_lm.py` jako cienkie CLI

```python
def build_model(cfg, seed) -> DNAGPT                      # set_seed(seed) → DNAGPT(...)
def make_optimizer(model, cfg) -> torch.optim.AdamW       # dwie grupy (D3)
def make_scheduler(opt, cfg, total_steps) -> LambdaLR     # rozgrzewka + cosinus (D4)
def evaluate(model, x_val, y_val, micro_batch, device) -> float
def train(cfg, genome, out_dir, seed, steps, device, resume=None) -> Path   # ścieżka ostatniego ckpt
```

`train` dostaje genom jako argument, więc testy podają sztuczny genom i mini-config. Nazwa
z cyfrą na początku (`04_…`) nie da się zaimportować, a TECHNICAL §3 i tak przewiduje moduły
w `src/` i skrypty w `scripts/`.
*Alternatywa:* cała logika w skrypcie. Odrzucona, bo §17 wymaga testu wznowienia, a skryptu
nie da się wygodnie wywołać z testu.

### D2. Akumulacja: `accum = batch_size // micro_batch`, strata / `accum`

```
for step in range(start, steps):
    for _ in range(accum):                       # 4 ×
        x, y = sampler.batch(micro_batch)        # 16 okien
        _, loss, _ = model(x.to(dev), y.to(dev))
        (loss / accum).backward()                # średnia po 64 oknach, nie suma
    clip_grad_norm_(params, grad_clip)           # na PEŁNYM gradiencie
    opt.step(); sched.step(); opt.zero_grad(set_to_none=True)
```

Ponieważ `cross_entropy` uśrednia po tokenach, a wszystkie mikropartie mają równą liczbę tokenów,
suma `loss_i / accum` daje dokładnie stratę i gradient partii 64. Model nie ma dropoutu ani
BatchNorm, więc nic innego nie zależy od podziału. Sampler losuje okna kolejno, więc 4 × `batch(16)`
daje **te same 64 okna** co `batch(64)`. Test sprawdza równoważność jednego kroku 4 × 16 i 1 × 64
(wagi po kroku, `atol` ~1e-6 na CPU).
`batch_size % micro_batch ≠ 0` → `ValueError`. Na Colab/CUDA wystarczy config z `micro_batch: 64`
(`accum = 1`), bez zmian w kodzie.
*Alternatywa:* mniejsza partia 16 bez akumulacji. Odrzucona, bo to zmiana hiperparametru
(i lr zależy od partii).

### D3. Grupy weight decay po **typie modułu**, nie po liczbie wymiarów

Decay: tylko `weight` warstw `nn.Linear` poza głową. Bez decay: `nn.LayerNorm` (wagi i biasy),
wszystkie biasy, `nn.Embedding` (`tok`, `pos`). Głowa ma wagi związane z `tok.weight`, a
`named_parameters()` zwraca wspólny tensor raz, pod nazwą `tok.weight`, więc trafia on do grupy
bez decay. Popularna reguła „`ndim ≥ 2` → decay” wrzuciłaby osadzenia do decay, a §9.2 tego zabrania.
Test: każdy parametr jest w dokładnie jednej grupie, suma = `count_params`, `tok.weight` i
`pos.weight` nie podlegają decay.

### D4. Harmonogram jako `LambdaLR`, mnożnik względem `lr`

```
m(s) = (s + 1) / warmup                                   dla s < warmup
m(s) = min_lr/lr + (1 − min_lr/lr) · ½(1 + cos(π · p))    p = (s − warmup) / (total − warmup)
```

`LambdaLR` ma `state_dict`, więc wznawianie jest proste. `total` = liczba kroków przebiegu
(16 000 albo 800 przy `--smoke`): trening próbny to pełny, skrócony harmonogram, a nie początek
długiego. Przy `total ≤ warmup` (trening próbny ma 800 > 500, ale testy mogą mieć mniej) cosinus
liczy się od `p = 1` (od razu `min_lr` po rozgrzewce), bez dzielenia przez zero.
Test: `lr` w kroku `warmup − 1` = 6e-4, w ostatnim ≈ 6e-5, monotoniczny spadek po rozgrzewce.

### D5. Seed: `set_seed(seed)` tuż przed budową modelu; dane z osobnego generatora

Kolejność: `set_seed(seed)` → `DNAGPT(cfg)` → `LMSampler.from_config(cfg, genome, seed)`
(własny `np.random.Generator`) → `val_set_from_config` (własny seed 12345). Nic nie zużywa
generatora torch między `set_seed` a inicjalizacją, więc `build_model(cfg, k)` daje te same wagi
w `pre_s<k>` (krok 0) i w `rand_s<k>`.
`--random` = `train(steps=0)`: bez pętli, zapis `step_0.pt`. To ta sama ścieżka kodu, więc
nie ma osobnego „sposobu na model losowy”, który mógłby się rozjechać.

### D6. Checkpoint = §9.4 + stan samplera; wznowienie przywraca wszystko

```python
{"model", "optimizer", "scheduler", "step", "config", "git_commit",
 "rng": {"python", "numpy", "torch"}, "sampler": sampler.state_dict(), "seed", "total_steps"}
```

Stan samplera to klucz poza listą z §9.4, ale bez niego wznowienie losowałoby inne okna niż
przebieg ciągły. Przy `--resume` sprawdzamy, że `config` w checkpoincie == bieżący config
(z wyjątkiem `paths`), a `seed` się zgadza. Inaczej `ValueError`, bo cicha zmiana
hiperparametru w połowie przebiegu unieważniłaby model.
Plik: `out_dir/step_<n>.pt` co `ckpt_every` i na końcu (jeśli ostatni krok nie jest wielokrotnością).
Zapis atomowy: najpierw `step_<n>.pt.tmp`, potem `os.replace`, żeby przerwanie w trakcie zapisu
nie zostawiło uszkodzonego pliku.
Test (§17): 20 kroków ciągiem == 10 + wznowienie + 10. Na CPU wymagamy `torch.equal` wag
i równości wierszy logu (poza `sec_per_step`).

### D7. Log: wiersz co krok, `val_loss` tylko na krokach ewaluacji

`log.csv`: `step, train_loss, val_loss, lr, tokens_seen, sec_per_step`; `step` liczony od 1
(po wykonaniu kroku), `train_loss` = średnia z mikropartii, `tokens_seen = step · batch_size · window`.
`val_loss` puste poza krokami `step % eval_every == 0`, krokiem pierwszym (kontrola „≈ ln 5”) i ostatnim.
Przy wznowieniu z kroku *n* wiersze `step > n` są usuwane (przerwany przebieg mógł zalogować
kroki po ostatnim checkpoincie), więc log nie ma duplikatów.
16 000 wierszy ≈ 1 MB, bez problemu.

### D8. Walidacja w mikropartiach, `torch.no_grad`, `model.eval()`

2000 okien × mikropartia 16 = 125 przejść w przód. Zbiór walidacyjny trzymany na CPU (16 MB),
mikropartie przenoszone na urządzenie. Wynik to średnia ważona liczbą okien.
Szacunek: ≈ 125 × 0,2 s ≈ 25 s × 33 ewaluacje ≈ 14 min na przebieg (≈ 2% czasu).

### D9. Kontrole §9.5 jako komunikaty, nie przerwania

Skrypt wypisuje: `val_loss` w kroku 1 i ostrzeżenie, jeśli |strata − ln 5| > 0,15; po
`--smoke`: stratę końcową wobec ln 4 = 1,386 (ostrzeżenie „brak spadku poniżej ~1,38 = błąd”),
medianę `sec_per_step` i szacunek `mediana × steps` dla pełnego treningu, z ostrzeżeniem > 12 h
(„§9.5: rozważ 8 000 kroków, decyzja zespołu → dziennik”). Skrypt nie zmienia nic sam.
*Alternatywa:* automatyczne zakończenie przy złej stracie. Odrzucona, bo fałszywy alarm w nocy
kosztuje całą noc.

## Risks / Trade-offs

- [Pamięć: inne procesy wypełniają swap (Jupyter, VS Code) → trening 3× wolniejszy] → Polecenie
  w `checkpoints/README.md`: zamknąć je i uruchamiać przez `caffeinate -i`, żeby Mac nie
  zasnął w nocy.
- [MPS nie jest deterministyczny bit w bit] → Gwarancję dokładnego wznowienia testujemy na CPU.
  Na MPS wznowienie jest poprawne, ale różnice rzędu 1e-6 są możliwe; zapisujemy to w README.
- [Dysk: ~1 GB / przebieg, 19 GB wolne] → Akceptowalne. Gdyby zabrakło miejsca, osobna decyzja
  o kasowaniu pośrednich checkpointów (zostawić co 4000 + ostatni).
- [Dopisanie `micro_batch` do configu zmienia jego hash / `meta.json` wcześniejszych etapów] →
  Nie zmienia danych `data-v1` (01–03 nie czytają `train`). Wpis w dzienniku wyjaśnia, że to
  decyzja techniczna o pamięci, a nie metodologiczna.
- [Strata na plateau ln 4 przez kilkaset kroków (jak w teście przeuczenia)] → W treningu próbnym
  to normalne: 800 kroków to ~1,5 harmonogramu rozgrzewki. Kryterium próbnego treningu to spadek
  poniżej ln 4 na końcu; jeśli go nie będzie, analizujemy log, zanim uznamy to za błąd.

## Migration Plan

Nowe pliki + jeden klucz w configu. Wycofanie: usunięcie plików i klucza. Kolejność po wdrożeniu:
trening próbny (`--tag smoke --smoke`) → wpis w dzienniku (s/krok, decyzja 16k/8k) → `rand_s0…s2`
(`--random`, sekundy) → nocny `pre_s0`.

## Open Questions

- Liczba kroków (16 000 vs 8 000): rozstrzyga pomiar z treningu próbnego i zespół (§9.5).
- Czy uruchamiać seedy 1 i 2 na Colab równolegle z MacBookiem? Kod to obsługuje (`micro_batch`
  w osobnym configu dla CUDA), ale wtedy modele powstałyby na różnych urządzeniach. Decyzja
  zespołu, a jeśli zapadnie, trzeba ją zapisać w dzienniku.
