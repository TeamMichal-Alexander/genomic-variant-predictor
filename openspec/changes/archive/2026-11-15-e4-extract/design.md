## Context

Motywacja: `proposal.md`. Wymagania: TECHNICAL §10, §11.3, §17 (`test_extract.py`).

```
 DNAGPT.forward(idx, return_hidden=True) → (logits (B,512,5), None, [h_0 … h_6] po (B,512,256))
 checkpoint: model, config, step, total_steps, seed, git_commit, …
 pre_s<k>: checkpoints/pre_s<k>/step_16000.pt   rand_s<k>: checkpoints/rand_s<k>/step_0.pt
```

Pomiar 2026-11-15 (MPS, `pre_s0`, REF+ALT w jednym przebiegu): 32 pary → 0,147 s, 1,1 GB;
64 pary → 0,398 s, 3,3 GB; max |Δ| na pozycjach 0–255 = **0,0** w obu przypadkach.

## Goals / Non-Goals

**Goals:** cechy dokładnie wg §10; dowód przyczynowości na prawdziwych danych zapisany w
`meta.json`; LLR z tego samego przebiegu; wynik niezależny od wielkości partii; mieści się w 8 GB.

**Non-Goals:** zapisywanie pełnych stanów `(N, 7, 512, 256)` (≈ 70 GB), sondowanie, wykresy.

## Decisions

### D1. REF i ALT w jednym przebiegu (`cat([ref, alt])`)

Ta sama partia, te same jądra obliczeniowe → pozycje 0–255 są liczone identycznie dla REF i ALT,
więc Δ przed wariantem wychodzi dokładnie 0 (pomiar). Dwa osobne przebiegi mogłyby dać różnice
rzędu 1e-7 z różnej kolejności sumowania i rozmyć kontrolę przyczynowości.

### D2. Pooling i typ zapisu

`down = mean(Δ_l[:, 256:512, :])`, `site = Δ_l[:, 256, :]`, dla l = 0…6 → `(B, 7, 256)`. Liczymy
w float32 na urządzeniu, na CPU zamieniamy na float16 (§10). Przed zapisem kontrola: wszystko
skończone i |wartość| < 65 504 (zakres float16) — przekroczenie = błąd, nie cicha nieskończoność.

### D3. Kontrola przyczynowości jako liczba w `meta.json` + próg

`causal_max = max |Δ_l[:, :256, :]|` po wszystkich partiach i warstwach. Próg 1e-4 (float32,
„z dokładnością numeryczną”, §10): powyżej → błąd i przerwanie ekstrakcji (coś jest nie tak z
maską uwagi albo oknami). Wartość zapisujemy zawsze — to dowód do sprawozdania.

### D4. Zero-shot LLR (§11.3)

`lp = log_softmax(logits)` (5 klas, z N). Kontekst przed wariantem jest wspólny, więc
`LLR_site = lp_REF[255, ALT] − lp_REF[255, REF]` (logity okna REF na pozycji 255 przewidują literę 256).
`LLR_seq = Σ_{t=1}^{511} lp_ALT[t−1, x^ALT_t] − Σ_{t=1}^{511} lp_REF[t−1, x^REF_t]` (pozycja 0 nie ma
predykcji). Zapisujemy surowe LLR; wynik do AUC = −LLR (mutacja mniej prawdopodobna dla modelu →
bardziej podejrzana) — znak stosuje ewaluacja, nie ekstrakcja.

### D5. Wybór checkpointu i kontrole

Domyślnie najwyższy `step_*.pt` w `checkpoints/<tag>/`. Dla `pre_*` wymagane `step == total_steps`
(trening kompletny), dla `rand_*` `step == 0`. Config modelu z checkpointu musi być równy
sekcji `model` z `configs/default.yaml` (inaczej cechy nie byłyby porównywalne). Do `meta.json`:
ścieżka, SHA-256 i krok checkpointu.

### D6. `batch_pairs` w configu (32)

Odstępstwo wykonawcze od „64 par” z §10 (pomiar wyżej). Test: wynik dla partii 3 i 32 równy z
tolerancją 1e-5 na CPU. Dopisek w §10 i dzienniku.

### D7. Kolejność i identyfikatory

Wiersze w kolejności tabeli zbioru; `<zbiór>_ids.npy` = `variation_id`. `07_probe.py` sprawdza go
przed sondą (`probe-runs`). Skrypt sprawdza też zgodność długości tabel, okien i ALT.

## Risks / Trade-offs

- [MPS niedeterministyczny bit w bit] → różnice rzędu 1e-7 nie zmieniają wyników sondy; ekstrakcja
  jest jednorazowa, cechy na dysku są źródłem prawdy.
- [Pamięć przy innych aplikacjach] → `batch_pairs` w configu, można zmniejszyć.
- [float16 traci precyzję] → zgodne z §10; sonda standaryzuje cechy, względny błąd ~1e-3 nie ma
  znaczenia dla regresji logistycznej.
