## Context

Motywacja: `proposal.md`. Stan: istniejąca ekstrakcja zapisuje tylko Δ (`down`, `site`, a po E6
także `near`, RC). Stanów bezwzględnych nie ma na dysku. Reguła D3: `pre` → L2, `rand` → L1.

**Co już widzieliśmy (eksploracja 2026-11-22, skrypty poza repozytorium, `pre_s0` / `rand_s0`):**

| Odczyt | `pre_s0` | `rand_s0` |
|---|---|---|
| REF@255 | 0,570 | 0,551 |
| REF@257 | 0,589 | 0,555 |
| REF+ALT@257 | 0,598 | 0,562 |
| REF+ALT@256,257 | 0,602 | 0,579 |

`rand_s0` wybrał C = 1 (górna krawędź siatki) we wszystkich foldach. Rejestr poniżej to dokładnie
te trzy odczyty z wariantem; innych nie próbowano na sondzie liniowej. Seedy 1 i 2 nie były liczone.

## Goals / Non-Goals

**Goals:** potwierdzić albo obalić na 3 seedach, że sonda liniowa na stanach bezwzględnych przy
wariancie (a) przegania trinuc, (b) zawdzięcza to pretrainingowi; oddzielić sygnał „miejsca” od
sygnału wariantu; dać zespołowi liczby do decyzji o prerejestracji.

**Non-Goals:** zmiana głównej sondy, §10 lub prereg (decyzja zespołu po wynikach); nowe odczyty
poza rejestrem; sondy nieliniowe; warstwy inne niż z D3; T.

## Decisions

### R1. Warstwa: z reguły D3, bez przeglądu
`pre` L2, `rand` L1 — jak w E4 i E6. *Alternatywa:* przegląd warstw dla nowego odczytu — odrzucona
(7× więcej prób; reguła D3 została wybrana dla Δ `down`, więc dla nowego odczytu jest raczej
niekorzystna niż dopasowana).

### R2. Ekstrakcja (`features/<tag>/S_main_abs_{ref,alt,ids}.npy` + `S_main_abs_meta.json`, float16)
Jeden przebieg REF+ALT (jak `extract_pairs`), zapis h(REF) i h(ALT) w pozycjach 255, 256, 257
→ dwie tablice (N, 3, 256). Kontrole przerywające zapis:
- h(ALT)@255 = h(REF)@255 (przyczynowość, próg `CAUSAL_TOL`);
- h(ALT)@256 − h(REF)@256 = istniejące `site` tej warstwy (tolerancja jak `stage0.site_check`).

### R3. Rejestr prób (K = 3, zamknięty)
| Próba | Bloki | wymiar |
|---|---|---|
| A1 | REF@257 | 256 |
| A2 | REF@257 + ALT@257 | 512 |
| A3 | REF@256 + REF@257 + ALT@256 + ALT@257 | 1 024 |
Każda dla 6 modeli = 18 sond; `run_probe`, siatka `probe.C_grid`, foldy genowe — bez zmian.

### R4. Sondy pomocnicze (bez statusu próby, nie wchodzą do Holma ani do reguły R5)
- **M** „miejsce”: REF@255 (stan sprzed wariantu; nie zawiera REF, ALT ani prawego sąsiada) — 6 sond.
- **K** łączona: trinuc + A3 — 6 sond; porównanie z istniejącymi `C_k` (trinuc + `pre` `down`,
  0,610) i trinuc. A3 ustalone tu z góry (największy zestaw), nie „najlepsza próba”.
- **W** wrażliwość na siatkę: A3 z siatką `probe.C_grid` + [10, 100] — 6 sond; raportowane obok,
  nie zastępuje wyniku z siatki projektu. Powód: `rand_s0` na górnej krawędzi w eksploracji.
Razem: 18 (rejestr) + 6 (M) + 6 (K) + 6 (W) = 36 sond.

### R5. Analiza i reguła (wspólne próby bootstrapu po genach, `n_boot` z configu, średnia 3 seedów)
Dla każdej próby A:
- **P1** A(`pre`) − trinuc — p korygowane Holmem po 3 próbach;
- **P2** A(`pre`) − A(`rand`);
- **P3** A(`pre`) − `down`(`pre`) (sonda D3) — opisowo;
- to samo P1–P2 dla średniej **tylko seedów 1–2** (replikacja na seedach niewidzianych), bez Holma;
- AUC wewnątrz genów, wewnątrz klas trinuc × fold, „między klasami” (średnia klasy trinuc × fold).
Etykiety efektu: `metrics.classify_effect`.

A* = próba z najwyższym średnim AUC `pre`. **„Odczyt bezwzględny potwierdzony”**, jeśli
P1(A*) ≥ +0,010 przy p_Holm < 0,05 **i** CI P2(A*) > 0. W przeciwnym razie „niepotwierdzony”.
Zapisujemy też zawyżenie zwycięzcy ≈ SE·√(2 ln 3) i wynik reguły dla seedów 1–2.
Pomocnicze: K(`pre`) − `C` i K(`pre`) − K(`rand`); M(`pre`) − M(`rand`); W − A3 dla `pre` i `rand`.

**Reguła nie zmienia prerejestracji.** Wynik „potwierdzony” oznacza tylko, że zespół ma podstawę,
by wybrać: (a) nowy odczyt jako hipoteza wtórna na T przy głównej sondzie Δ `down`, albo
(b) jawna poprawka planu (§10, §13.3) przed otwarciem T. Wynik „niepotwierdzony” — bez zmian.

### R6. Interpretacja „miejsce vs wariant” (z góry)
Jeśli M(`pre`) wyraźnie > 0,5, część sygnału A pochodzi z położenia, nie z zamiany. Raportujemy
M obok A i nie nazywamy A „efektem mutacji”. AUC wewnątrz genów pokazuje, czy sygnał przeżywa po
usunięciu różnic między genami.

### R7. Skrypt i wznawianie
`scripts/07f_abs_readout.py --config [--extract-only]`: (1) ekstrakcja brakujących modeli,
(2) sondy z `run_state.json`, (3) analiza i zapis → `results/probe/abs/` (OOF, `abs.json`,
`meta.json`), `results/tables/T6_abs_readout.csv`. Kod w `src/wyrocznia/absread.py`.

## Risks / Trade-offs

- [Seed 0 widziany przed planem] → osobny wynik dla seedów 1–2; status „eksploracyjne”.
- [Rejestr = odczyty dobrane w eksploracji] → opisane wprost w Context; potwierdzenie ostateczne
  dopiero na T, jeśli zespół wpisze odczyt do prereg.
- [Sygnał „miejsca” może odzwierciedlać dobór wariantów w ClinVar] → sonda M, AUC wewnątrz genów.
- [Siatka C: `rand` na krawędzi zaniża `rand`, czyli zawyża P2] → analiza W; jeśli W zmienia znak
  CI P2, zapisujemy to jako zastrzeżenie przy wyniku reguły.
- [W `S_main` jest 346 wariantów kodonu start i 39 nonsense (filtr F4 patrzy na dowolny
  transkrypt)] → poza zakresem; wpis w dzienniku, decyzja zespołu. Obniża wszystkie metody o ~0,007.

## Migration Plan

Nowe pliki; istniejące cechy i wyniki bez zmian. Wycofanie = usunięcie `features/*/S_main_abs_*`,
`results/probe/abs/`, T6, sekcji `abs_readout` i nowego kodu.
