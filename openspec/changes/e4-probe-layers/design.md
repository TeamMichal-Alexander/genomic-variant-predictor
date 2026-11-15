## Context

Motywacja i decyzje metodologiczne: `proposal.md` i **plan analizy w `docs/dziennik.md` (D1–D6)** —
ten dokument opisuje tylko, *jak* je zaimplementować. Wymagania bazowe: TECHNICAL §12, §14, §16.

```
 features/<model>/S_main_{down,site}.npy  (36 893, 7, 256)   model ∈ pre_s0..2, rand_s0..2
 features/<model>/S_main_llr.npy          (36 893, 2)        [LLR_site, LLR_seq]
 features/baseline_{trinuc,kmer}/          + S_main_ids.npy w każdym katalogu
 probe.run_probe → OOF (variation_id, gene, label, fold, score, pred) + summary
 metrics.GeneBootstrap(genes, n_boot, seed) — te same próby dla tego samego ziarna
```

## Goals / Non-Goals

**Goals:** dokładna implementacja D1–D6; każda liczba w `h1_h2.json` odtwarzalna z plików OOF i
ziarna; jeden bootstrap dla wszystkich porównań (spójne tabele); obliczenia na CPU w minutach.

**Non-Goals:** zapis prereg, test na T, nowe analizy spoza planu.

## Decisions

### D1. Jedna macierz AUC z bootstrapu dla wszystkich metod

`analysis.boot_auc_matrix(y, scores: dict[name → array], genes, n_boot, seed) → (names, A)`, gdzie
`A[b, m]` = AUC metody m w powtórzeniu b (NaN dla powtórzeń jednoklasowych), plus AUC punktowe.
Liczone raz dla wszystkich 84 + 2 baseline'ów + 12 LLR (~100 kolumn × 1 000 powtórzeń; jedno AUC
≈ 1 ms → ≈ 2 min). Wszystkie testy (H1, H2, LLR, (i), (ii)) to proste operacje na kolumnach `A` —
gwarancja, że każde porównanie używa tych samych prób genów (plan D2).

`metrics.py` dostaje ogólne funkcje (wymagania `evaluation-metrics`):
- `paired_bootstrap_multi(y, scores_a: list, scores_b: list, genes, n_boot, seed)` — Δ = średnia
  par, CI, p, `p_floor`, Δ_k; dla K = 1 identyczne z `paired_bootstrap`;
- `simultaneous_ci(deltas_boot: (B, L), point: (L,), level)` — statystyka
  T_b = max_l |Δ_b,l − Δ̂_l| / SE_l, c = kwantyl 95% T, CI_l = Δ̂_l ± c·SE_l, p_l (skorygowane)
  = P(T ≥ |Δ̂_l| / SE_l);
- `classify_effect(delta, ci_low, ci_high, seeds_agree=True, margin=0.02)` → etykieta D5.

`analysis.py` używa macierzy `A` (wewnętrznie te same formuły), a funkcje `metrics.py` są testowane
na zgodność z nią.

### D2. Agregacja seedów i rozszerzony CI

Δ_b = średnia_k (A[b, pre_k] − A[b, rand_k]). Obok: Δ_k (punktowe i CI z tych samych prób),
`seed_summary(Δ_k)`, `all_positive`, SE_boot = SD_b(Δ_b), SD_seed = SD(Δ_k); jeśli SD_seed > SE_boot →
flaga i CI rozszerzony: Δ̂ ± 1,96·√(SE_boot² + SD_seed²/3).

### D3. Reguła warstwy (plan D3)

`select_layer(mean_auc_by_layer, tol=0.005)` → najwcześniejsza warstwa l z
`mean_auc[l] ≥ max − tol`. Zastosowana do `pre` (`down`, warstwy 0–6) → warstwa prereg; ta sama
reguła do `rand` → komparator „rand na swojej warstwie”. C prereg = moda z 15 wartości (5 foldów ×
3 seedy) na tej warstwie, remis → mniejsze.

Podsumowanie (ii): w każdym powtórzeniu `max_l mean_k A[b, pre_k,l] − max_l mean_k A[b, rand_k,l]`
(maksimum wewnątrz powtórzenia — wybór warstwy jest częścią niepewności).

### D4. H2

Dla każdego seeda `pre_k`: Δ = A[:, pre_k, l*] − A[:, pre_k, 0], CI i p; „tak” jeśli CI > 0 dla
wszystkich trzech. Wtórnie: średnia_k A[:, pre_k, l*] − A[:, trinuc] (wspólny bootstrap). Korekta
Holma na dwóch p: główne = max z trzech p seedów (test „wszystkie trzy” = przecięcie), wtórne.
Kontrola: |średnia_k AUC(pre_k, L0) − średnia_k AUC(rand_k, L0)| < 0,01, inaczej flaga w wyniku i
w wydruku skryptu.

### D5. LLR

Wynik = −LLR (§11.3). AUC + CI z macierzy `A` dla `pre_s*`/`rand_s*` × {site, seq}; średnia ± SD
seedów. Bez wyboru między site i seq.

### D6. Pliki i flaga krawędzi

- `probe.run_probe` dodaje do podsumowania `C_edge_folds` = liczba foldów z C równym min albo max
  siatki; `summary.csv` dostaje kolumnę (dopisywana na końcu, stare wiersze → puste).
- `results/probe/sensitivity/c_grid_v1/`: przeniesione obecne `summary.csv` i OOF baseline'ów.
- `scripts/07b_layers_s.py`: (1) sondy baseline'ów na nowej siatce, (2) 6 × 7 × 2 sond — pomija
  kombinacje, które już mają plik OOF z bieżącą siatką i commitem (`--force` liczy od nowa),
  (3) analiza → `h1_h2.json`, `layer_selection.json`, T2, F1. Wydruk: tabela AUC po warstwach i
  klasyfikacja D5 każdego testu.

### D7. Wykres F1

Oś x: warstwa 0–6; oś y: AUC. `pre`: średnia 3 seedów (linia) + pasmo 95% CI z bootstrapu średniej
(z macierzy `A`) + punkty pojedynczych seedów; `rand` analogicznie; poziome linie: trinuc, k-mery,
„gen” (0,564), 0,5. Dwa panele: `down` (główny), `site` („eksploracyjne”). Tytuł/podpis z liczbą
wariantów i genów. matplotlib (jest w `requirements.txt`).

## Risks / Trade-offs

- [Czas sond z siatką 7 C] → ~1,75× dłużej niż dotąd; nadal minuty na kombinację w najgorszym razie;
  pomijanie gotowych kombinacji przy ponownym uruchomieniu.
- [84 pliki OOF w Git (~85 MB)] → zgodne z §3; jeśli zespół woli, `.gitignore` dla OOF i commit tylko
  `summary.csv` + `h1_h2.json` (decyzja przed commitem wyników).
- [Jednoczesny CI zakłada przybliżoną normalność Δ_l / SE_l] → standardowe; przy 1 000 powtórzeń
  i AUC na 37 tys. wariantów rozkład jest bliski normalnemu; percentylowy CI per warstwa raportowany obok.
