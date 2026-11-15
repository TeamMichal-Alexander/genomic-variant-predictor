# Checkpointy

Same pliki `.pt` są w `.gitignore` (19 MB model losowy, ≈ 56 MB z AdamW) — commitujemy tylko ten opis.
Każdy checkpoint zawiera: `model`, `optimizer`, `scheduler`, `step`, `config`, `git_commit`,
stany RNG (python, numpy, torch), **stan samplera**, `seed`, `total_steps` (TECHNICAL §9.4).
Zapis co 1 000 kroków i po ostatnim; ≈ 1 GB na pełny przebieg.

## Polecenia

```bash
# trening próbny (800 kroków, ≈ 33 min na M1): czy strata spada, ile s/krok
python scripts/04_train_lm.py --config configs/default.yaml --tag smoke --seed 0 --smoke

# pełny pretraining na noc (≈ 10,7 h na M1). Przed startem zamknąć Jupyter / VS Code
# (zapełniony swap spowalnia ~3×); caffeinate nie pozwala Macowi zasnąć.
caffeinate -i python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0

# model losowy: ta sama inicjalizacja co pre_s<k>, 0 kroków (sekundy)
python scripts/04_train_lm.py --config configs/default.yaml --tag rand_s0 --seed 0 --random

# wznowienie przerwanego treningu (ten sam config, seed i tag)
caffeinate -i python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0 \
    --resume checkpoints/pre_s0/step_8000.pt
```

Wznowienie odtwarza wagi, AdamW, harmonogram, generatory i sampler; log jest przycinany do
kroku checkpointu. Na CPU wynik jest identyczny bit w bit (test `test_resume_is_exact`), na MPS
wagi różnią się o ≤ 1e-8 (pomiar 2026-10-21) — MPS nie jest deterministyczny, to nie błąd.
Checkpoint z innym configem, seedem albo liczbą kroków jest odrzucany.

## Przebiegi (TECHNICAL §9.3)

| Tag | Opis | Status | Kto / kiedy | Uwagi |
|---|---|---|---|---|
| `pre_s0` | pełny pretraining, seed 0 (16 000 kroków) | gotowy | 2026-11-14 12:28–18:50, MPS | 16 000 kroków; train 1,1467 / val **1,1531**; mediana 1,41 s/krok (≈ 6,3 h) |
| `pre_s1` | pełny pretraining, seed 1 | gotowy | 2026-11-14 19:04 – 2026-11-15 01:47, MPS | 16 000 kroków; val **1,1536** (krok 1: 1,5987); mediana 1,50 s/krok (≈ 6,7 h) |
| `pre_s2` | pełny pretraining, seed 2 | gotowy | 2026-11-15 01:52–08:28, MPS | 16 000 kroków; val **1,1556** (krok 1: 1,5824); mediana 1,47 s/krok (≈ 6,5 h) |
| `rand_s0` | ta sama architektura, inicjalizacja seed 0, **0 kroków** treningu | gotowy | 2026-10-21, MPS | `step_0.pt` = wagi startowe `pre_s0` (sprawdzone) |
| `rand_s1` | jak wyżej, seed 1 | gotowy | 2026-10-21, MPS | |
| `rand_s2` | jak wyżej, seed 2 | gotowy | 2026-10-21, MPS | |
| `smoke` | trening próbny, seed 0, 800 kroków (nie do analiz) | gotowy | 2026-10-21, MPS | val 1,624 → 1,307; 2,37 s/krok; szacunek 16 000 kroków 10,5 h + ~10 min ewaluacji |

Tabelę uzupełniamy po każdym przebiegu: data, urządzenie, liczba kroków,
`train_loss` / `val_loss` na końcu, czas na krok. Log każdego przebiegu:
`checkpoints/<tag>/log.csv`.

Kontrole poprawności (§9.5): strata na starcie ≈ ln 5 ≈ 1,61; po kilkuset krokach
≈ ln 4 ≈ 1,39; dalej wyraźnie **poniżej 1,39**. Brak spadku poniżej ~1,38 oznacza błąd
(najczęściej przesunięcie celu albo maska uwagi) — nie „trudne dane”.
