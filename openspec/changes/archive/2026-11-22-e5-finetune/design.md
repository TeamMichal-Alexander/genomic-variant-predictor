# Design: `e5-finetune`

## Context

Motywacja: `proposal.md`. Wymagania: `specs/variant-finetuning/spec.md`.

Stan wejściowy:
- checkpointy `checkpoints/pre_s0/step_16000.pt` (val 1,1531) i `checkpoints/rand_s0/` (krok 0);
  `extract.load_model` sprawdza config i kompletność treningu;
- `data/processed/S_main.parquet` (36 893 wariantów, kolumny `ref, alt, gene, label, fold`) i
  `windows_S.npy` (36 893 × 512, wariant na indeksie 256);
- odniesienia na `S_main` (ten sam seed): sonda `pre_s0` L2 `down` (`results/probe/oof_pre_s0_down_L2.parquet`),
  trinukleotyd 0,582, zestaw C_0 = trinuc + `pre_s0` L2 = 0,610 (`results/probe/combined/`), planka „gen” 0,564;
- `metrics.GeneBootstrap`, `analysis.boot_auc_matrix` / `pair_aggregate`, `combined.WithinGroupAUC`,
  `combined.within_groups`;
- pretraining: 1 krok 64 × 512 (forward + backward, 6 bloków) ≈ 1,4 s na MPS; 8 GB RAM → mikropartie 16 okien.

Wyniki dostrajania na `S_main` są nieznane. Ten dokument jest planem i musi być zacommitowany przed
pierwszym uruchomieniem na `S_main` (zadanie 1.1). Pomiar czasu (zadanie 4.1) nie liczy AUC.

## Goals / Non-Goals

**Goals:**
- Pytanie główne F2: czy pretraining pomaga dostrajaniu (FT(`pre_s0`) − FT(`rand_s0`) z CI).
- Opisowo: ile dostrajanie daje względem sondy liniowej, trinukleotydu i C_0.
- Diagnostyka „model uczy się genu, nie mutacji”.

**Non-Goals:**
- Najlepszy możliwy predyktor; przegląd hiperparametrów; seedy 1–2; zbiór T; prerejestracja.

## Decisions

### FT1. Obcięcie do 3 bloków, głowa na Δ `down`
Zachowujemy osadzenia (litera + pozycja) i bloki 1–3; bloki 4–6, `ln_f` i głowa LM są odrzucane.
Głowa: Δ = h_ALT − h_REF po bloku 3, średnia po pozycjach 256…511 → LayerNorm(256) → Linear(256 → 1).
Uzasadnienie: sondy mają pik na L2–L4 (`down`), głębsze warstwy nie dodają sygnału, a obcięcie
~połowi koszt. Δ i `down` jak w sondzie → wynik porównywalny z 0,558. Przed dostrajaniem Δ modelu =
cechy `down` L3 z ekstrakcji (test zgodności).
Alternatywy: pełne 6 bloków (2× drożej, bez przesłanki); głowa na stanie miejsca wariantu (`site`) —
w sondach słabsza; konkatenacja [h_REF, h_ALT] — dwa razy więcej wejść, odejście od Δ.

### FT2. Hiperparametry dostrajania — stałe, bez przeglądu
| Parametr | Wartość | Uzasadnienie |
|---|---|---|
| epoki (maks.) | 3 | typowy zakres dostrajania 2–4; wczesne zatrzymanie wybiera najlepszą |
| partia | 32 pary = 64 okna; mikropartie 8 par (16 okien) × 4 akumulacji | ta sama pamięć co pretraining (8 GB) |
| lr | sieć 1e-4, głowa 1e-3 | dostrajanie: lr ~10× mniejszy niż w pretrainingu (6e-4); głowa losowa → większy |
| harmonogram | rozgrzewka liniowa 5% kroków, potem liniowo do 0 do końca epoki maks. | standard dostrajania |
| AdamW | β = (0,9; 0,95), weight decay 0,01 tylko wagi `Linear` | jak w projekcie; słabszy decay przy krótkim uczeniu |
| przycinanie gradientu | 1,0 | jak w pretrainingu |
| strata | BCE z `pos_weight` = #B / #P w danych uczących foldu | odpowiednik `class_weight="balanced"` sondy |
| dropout, augmentacja RC | brak | spójność z sondą; mniej pokręteł |
| kolejność danych | tasowanie z ziarnem `seed` (0) na epokę | powtarzalność |
Te same wartości dla `pre_s0` i `rand_s0`. Sekcja `finetune` w `configs/default.yaml`.
Ryzyko: hiperparametry niedopasowane do `rand` (losowa sieć może potrzebować większego lr) — opisane
w Risks; nie stroimy, bo strojenie na `S_main` byłoby kolejną decyzją po wynikach.

### FT3. Foldy, walidacja, OOF
Fold testowy k (0–4), walidacyjny v = (k + 1) mod 5, uczący = pozostałe 3 foldy. Po każdej epoce AUC na
v; wybrana epoka = argmax (remis → wcześniejsza); predykcje dla k modelem z tej epoki. Bez douczania na
4 foldach po wyborze (prostsze i tańsze; uczciwe, bo test nie bierze udziału). Zapisujemy model
wybranej epoki każdego foldu (`checkpoints/ft_<model>/fold_<k>.pt`) i krzywe uczenia.

### FT4. Budżet czasu i reguła awaryjna (zapisana z góry)
`finetune.budget_hours` = 8 (łącznie `pre` + `rand`). Pomiar: 30 kroków uczenia + 1 ewaluacja na MPS
→ prognoza łącznego czasu dla 3 epok. Jeśli prognoza > budżet → 2 epoki; jeśli nadal > budżet → 1
epoka; jeśli nadal → stop i decyzja zespołu. Liczba epok zapisywana w `finetune.json`.

### FT5. Analiza
Wspólna macierz AUC z bootstrapu po genach (`stats.boot_seed`, `stats.n_boot`) dla: FT `pre_s0`,
FT `rand_s0`, sonda `pre_s0|down|L2`, trinuc, C_0 (jeśli plik istnieje).
- **F2 (główne):** Δ = AUC(FT `pre`) − AUC(FT `rand`), CI 95%, p, etykieta D5.
- **F1 (opisowe):** Δ = AUC(FT `pre`) − AUC(sonda `pre_s0` L2).
- **F3 (opisowe):** FT `pre` vs trinuc i vs C_0 (Δ z CI).
- **Diagnostyka:** AUC wewnątrz genów i wewnątrz klas trinukleotydu × fold dla FT `pre`/`rand`.
1 seed → brak oszacowania wariancji między treningami; `seeds_agree` z konstrukcji prawdziwe;
w raporcie zastrzeżenie, że CI obejmuje tylko losowość genów.

### FT6. Reguły interpretacji (przed uruchomieniem)
- F2 CI > 0 → „pretraining pomaga dostrajaniu” (skala D5); F2 „≈” → „w tym protokole pretraining nie
  pomaga dostrajaniu”; F2 CI < 0 → „szkodzi”; inaczej „nierozstrzygnięte”.
- F1 CI > 0 → „dostrajanie wydobywa więcej niż sonda liniowa”; „≈” → „nie więcej”.
- Flaga „sygnał genu”: AUC FT `pre` wewnątrz genów ≤ 0,51 przy AUC ogólnym > 0,564 → raportujemy, że
  przewaga pochodzi głównie z rozróżniania genów, nie mutacji.
- Wszystkie wnioski: „eksploracyjne, 1 seed”. Brak zmiany kandydata prereg i hipotez H1–H3.

### FT7. Urządzenie i powtarzalność
`get_device()` (MPS, float32). Testy na CPU z ziarnem: dwa przebiegi → identyczne OOF. Na MPS
dopuszczamy niedeterminizm na poziomie numerycznym (zapisujemy to w meta).

## Risks / Trade-offs

- [Przeuczenie / uczenie się genu] → foldy genowe, wczesne zatrzymanie, flaga „sygnał genu”,
  AUC wewnątrz genów i klas trinuc.
- [Hiperparametry lepiej pasują do `pre` niż do `rand`] → ta sama, z góry ustalona konfiguracja; F2
  opisane jako „przy tym protokole”; ewentualna wrażliwość = osobna zmiana.
- [1 seed] → wnioski wstępne; brak twierdzeń o stabilności.
- [Czas > budżet] → reguła FT4 bez ręcznego wyboru.
- [Walidacja na 1 foldzie (~7 tys. wariantów, ~1 100 P) jest szumna] → wybór epoki z 3 kandydatów;
  wpływ ograniczony.
- [Pamięć 8 GB] → mikropartie 16 okien jak w pretrainingu.

## Migration Plan

Nowe pliki i sekcja configu; istniejące wyniki bez zmian. Wycofanie = usunięcie `results/finetune/`,
T4, `checkpoints/ft_*`, sekcji `finetune` i nowego kodu.

## Open Questions

- Czy dostrajanie ma trafić na T jako hipoteza wtórna — decyzja zespołu przed `e4-prereg`; ta zmiana
  liczy tylko `S_main` i niczego nie przygotowuje dla T.
