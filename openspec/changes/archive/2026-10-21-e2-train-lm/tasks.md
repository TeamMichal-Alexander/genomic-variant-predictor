## 1. Config

- [x] 1.1 Dodać `train.micro_batch: 16` do `configs/default.yaml` z komentarzem (akumulacja 4 × 16 = partia 64, decyzja zespołu z 2026-10-21, M1 8 GB); nic poza tym nie zmieniać
- [x] 1.2 Sprawdzić, że istniejące testy dalej przechodzą (`pytest -q`)

## 2. Testy najpierw (TDD, `tests/test_train_lm.py`)

- [x] 2.1 Fixture'y: mini-config (model z `test_model.TINY`-podobnymi parametrami, `window`/`ctx_len` 64, `batch_size` 8, `micro_batch` 4, `warmup` 5, `eval_every` 5, `ckpt_every` 10, `val_windows` 16), sztuczny losowy genom ACGT, `tmp_path` jako `out_dir`, CPU
- [x] 2.2 Test akumulacji: jeden krok `micro_batch = batch_size/4` ≡ `micro_batch = batch_size` (`atol 1e-6`); `ValueError` przy niepodzielnym
- [x] 2.3 Test grup decay: rozłączne, suma = `count_params`, `tok.weight` / `pos.weight` / LayerNorm / biasy bez decay
- [x] 2.4 Testy harmonogramu: punkty charakterystyczne dla 500/16 000, monotoniczność po rozgrzewce, krótki przebieg bez dzielenia przez zero
- [x] 2.5 Test `rand`: `train(steps=0)` → `step_0.pt` z wagami == `build_model(cfg, seed)`
- [x] 2.6 Test zawartości checkpointu (wszystkie klucze z D6) i zapisu co `ckpt_every` + ostatni
- [x] 2.7 `test_train_resume` (§17): 20 ciągiem == 10 + wznowienie + 10 (`torch.equal` wag, log bez `sec_per_step`); log z „nadmiarowymi” wierszami po checkpoincie jest przycinany
- [x] 2.8 Test odrzucenia wznowienia przy innym configu / seedzie / liczbie kroków
- [x] 2.9 Testy logu: kolumny, wiersz na krok, `val_loss` w kroku 1, co `eval_every` i na końcu; `tokens_seen`
- [x] 2.10 Test `evaluate`: wynik niezależny od mikropartii (`1e-5`)
- [x] 2.11 Uruchomić testy i potwierdzić, że padają z powodu braku `train_lm.py`

## 3. Implementacja `src/wyrocznia/train_lm.py` (D1–D8)

- [x] 3.1 `build_model`, `make_optimizer` (grupy po typie modułu, D3), `make_scheduler` (`LambdaLR`, D4)
- [x] 3.2 `evaluate` (D8)
- [x] 3.3 Zapis / odczyt checkpointu (atomowy, stany RNG, sampler, walidacja zgodności przy wznowieniu, D6)
- [x] 3.4 Log CSV z przycinaniem przy wznowieniu (D7)
- [x] 3.5 `train(...)`: pętla z akumulacją (D2), ewaluacje, checkpointy, `steps = 0` → sam `step_0.pt` (D5)
- [x] 3.6 Docstringi i komentarze po polsku (m.in. dlaczego strata / `accum`, dlaczego osadzenia bez decay, dlaczego stan samplera w checkpoincie)
- [x] 3.7 `pytest -q tests/test_train_lm.py` — wszystko przechodzi

## 4. Skrypt `scripts/04_train_lm.py`

- [x] 4.1 CLI: `--config`, `--tag`, `--seed`, `--smoke`, `--resume`, `--random` (wzajemnie wykluczające się tam, gdzie trzeba); ładowanie genomu `load_genome`, `get_device()`, `meta.json` z `write_meta`
- [x] 4.2 Kontrole §9.5 jako komunikaty (D9): strata po kroku 1 vs ln 5, końcowa vs ln 4, mediana s/krok, szacunek pełnego treningu z ostrzeżeniem > 12 h
- [x] 4.3 Docstring modułu z przykładami (próbny, pełny, losowy, wznowienie, `caffeinate -i`)

## 5. Trening próbny i modele losowe (na prawdziwym genomie, MPS)

- [x] 5.1 `python scripts/04_train_lm.py --config configs/default.yaml --tag smoke --seed 0 --smoke` (zamknięte inne aplikacje); zapisać: stratę po kroku 1, końcową, medianę s/krok, pamięć, szacunek 16 000 kroków
- [x] 5.2 Sprawdzić wznowienie na MPS: przerwać próbny po checkpoincie, wznowić, porównać log
- [x] 5.3 `--random` dla seedów 0, 1, 2 → `checkpoints/rand_s{0,1,2}/step_0.pt`

## 6. Weryfikacja i dokumentacja

- [x] 6.1 `pytest -q` na całym repo — pokazać wynik
- [x] 6.2 `TECHNICAL.md`: §9.2 jedno zdanie o akumulacji (`micro_batch`), §18 klucz w listingu configu
- [x] 6.3 `checkpoints/README.md`: polecenia (próbny, pełny z `caffeinate -i`, losowy, wznowienie), uwaga o determinizmie MPS, status `rand_s*` i wynik próbnego
- [x] 6.4 `CLAUDE.md`: polecenie `--random` w sekcji „Polecenia”, „Stan projektu” (trening gotowy, następny: nocny `pre_s0` + decyzja 16k/8k)
- [x] 6.5 Wpis w `docs/dziennik.md`: akumulacja 4 × 16 (decyzja zespołu, powód: pamięć), decyzje D2–D7, wyniki treningu próbnego, rekomendacja 16 000 vs 8 000 do decyzji zespołu, użyte narzędzia AI
- [x] 6.6 Krótkie wyjaśnienie dla zespołu, co robi `train_lm.py` (do obrony przed jury)
