# Checkpointy

Same pliki `.pt` są w `.gitignore` (po kilkadziesiąt MB) — commitujemy tylko ten opis.
Każdy checkpoint zawiera: `model`, `optimizer`, `scheduler`, `step`, `config`,
stany RNG (python, numpy, torch) i `git_commit` (TECHNICAL §9.4).

Wznowienie przerwanego treningu:

```bash
python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0 \
    --resume checkpoints/pre_s0/step_8000.pt
```

## Przebiegi (TECHNICAL §9.3)

| Tag | Opis | Status | Kto / kiedy | Uwagi |
|---|---|---|---|---|
| `pre_s0` | pełny pretraining, seed 0 (16 000 kroków) | — | | |
| `pre_s1` | pełny pretraining, seed 1 | — | | |
| `pre_s2` | pełny pretraining, seed 2 | — | | |
| `rand_s0` | ta sama architektura, inicjalizacja seed 0, **0 kroków** treningu | — | | |
| `rand_s1` | jak wyżej, seed 1 | — | | |
| `rand_s2` | jak wyżej, seed 2 | — | | |

Tabelę uzupełniamy po każdym przebiegu: data, urządzenie, liczba kroków,
`train_loss` / `val_loss` na końcu, czas na krok. Log każdego przebiegu:
`checkpoints/<tag>/log.csv`.

Kontrole poprawności (§9.5): strata na starcie ≈ ln 5 ≈ 1,61; po kilkuset krokach
≈ ln 4 ≈ 1,39; dalej wyraźnie **poniżej 1,39**. Brak spadku poniżej ~1,38 oznacza błąd
(najczęściej przesunięcie celu albo maska uwagi) — nie „trudne dane”.
