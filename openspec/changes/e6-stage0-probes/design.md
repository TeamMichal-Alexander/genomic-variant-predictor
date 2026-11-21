## Context

Motywacja: `proposal.md`. Stan: istniejąca ekstrakcja (`05_extract.py`) zapisuje dla 6 modeli
Δ `down` (średnia z pozycji 256…511) i `site` (pozycja 256) z warstw 0–6 oraz LLR z przebiegu do
przodu. Reguła D3 (`results/probe/layer_selection.json`): `pre` → L2 `down` (AUC 0,558),
`rand` → L1 `down` (0,541). Sonda `site` L2 `pre_s0` = 0,544. Sondy na `S_main` trwają 3 s – 6 min
(`07b_run.log`, `07c_run.log`), ekstrakcja `S_main` ok. 3 min na model i przebieg (MPS).

## Goals / Non-Goals

**Goals:** jedno, z góry zaplanowane sprawdzenie, czy lepszy odczyt reprezentacji (najbliższe
otoczenie wariantu + RC) zwiększa informację w sondzie liniowej; weryfikacja dwóch twierdzeń
z badania (źródło sygnału trinuc, znak LLR); jasna reguła decyzji o etapie 1.

**Non-Goals:** szukanie warstwy lub poolingu poza rejestrem; nieliniowe sondy; dostrajanie; T.

## Decisions

### S1. Warstwa: z reguły D3, bez przeglądu
`pre` L2, `rand` L1 (ich warstwy z D3, jak w E4 — porównanie `pre` − `rand` jak Q2). Nowe cechy
liczymy **tylko** dla tej warstwy. *Alternatywa:* wszystkie warstwy — odrzucona: 7× więcej prób,
ścieżki rozwidlające się, a pytanie dotyczy odczytu, nie warstwy.

### S2. Nowe bloki cech (jedna warstwa, float16, `features/<tag>/S_main_s0_*.npy`)
- `near`: Δ na pozycjach 257, 258, 259 z przebiegu do przodu (3 × 256). W 257 stan pierwszy raz
  „widzi” wariant **i** prawego sąsiada.
- `rc_site`, `rc_down`: przebieg po RC okien REF i ALT. Wariant ląduje na indeksie 511 − 256 = 255;
  `rc_site` = Δ na 255, `rc_down` = średnia Δ z 255…511. W RC stan na pozycji wariantu widzi
  oryginalny **prawy** flank (lewy kontekst w RC).
- `rc_llr`: LLR w pozycji wariantu RC (ln p(ALT_rc | lewy RC) − ln p(REF_rc | lewy RC)); ALT_rc
  i REF_rc = komplementy liter.
- Kontrola zgodności: Δ na 256 z nowego przebiegu = istniejące `site` (float16) — jeden przebieg
  przodu liczy zarazem `near` i tę kontrolę.
*Alternatywa:* model dwukierunkowy / MLM — wymaga nowego pretrainingu (poza zakresem).
Pretraining używał augmentacji RC (§9.1), więc okna RC są dla modelu „swoje”.

### S3. Rejestr prób (K = 4, zamknięty)
| Próba | Bloki | wymiar |
|---|---|---|
| Z1 | `site` + `down` | 512 |
| Z2 | `site` + `near` + `down` | 1 280 |
| Z3 | `site` + `down` + `rc_site` + `rc_down` | 1 024 |
| Z4 | `site` + `near` + `down` + `rc_site` + `rc_down` | 1 792 |
Każda próba dla `pre_s0…s2` i `rand_s0…s2` = 24 sondy, protokół §12 bez zmian (`run_probe`, ta
sama siatka C, foldy genowe, StandardScaler, `class_weight="balanced"`). Bez trinukleotydu na
wejściu — pytanie dotyczy samego modelu.

### S4. Analiza (wspólne próby bootstrapu po genach, `boot_auc_matrix`, `n_boot` z configu)
Dla każdej próby Z (średnia 3 seedów, `pair_aggregate`):
- **G1** Z(`pre`) − `down`(`pre`) (sonda D3) — p korygowane Holmem po 4 próbach;
- **G2** Z(`pre`) − trinuc;
- **G3** Z(`pre`) − Z(`rand`);
- AUC wewnątrz klas trinuc × fold dla Z(`pre`) i Z(`rand`) (`combined.within_group_auc`);
  punkt odniesienia: k-mery 0,579, `pre` `down` 0,577.
Etykiety efektu: `metrics.classify_effect` (progi D5).

### S5. Reguła przejścia do etapu 1 (z góry)
Z* = próba z najwyższym średnim AUC `pre`. **„Etap 1 uzasadniony”**, jeśli G1(Z*) ≥ +0,010 przy
p_Holm < 0,05 **i** CI G3(Z*) > 0. W przeciwnym razie: „lepszy odczyt nie wystarcza — etap 1
w tej formie nieuzasadniony” (decyzja o etapie 2 należy do zespołu). Osobno raportujemy, czy
CI G2(Z*) > 0 („sonda przegania trinuc”). Z* wybrany z 4 prób jest zawyżony o ok. SE·√(2 ln 4)
≈ 0,003 — zapisujemy to w wyniku.

### S6. Diagnostyka (bez statusu próby)
- **D-trinuc:** klasy z `baseline_trinuc` (192) → typ zamiany (12), tranzycja/transwersja (2),
  CpG (1, jeśli REF=C i następna G albo REF=G i poprzednia C — z okna). Ocena wariantu z foldu k =
  odsetek P w tej klasie wśród foldów ≠ k (wygładzenie +1/+2 dla klas pustych); AUC OOF z CI.
- **D-LLR:** AUC `+LLR_fwd`, `+LLR_rc`, `+(LLR_fwd + LLR_rc)` ogółem i wewnątrz klas trinuc × fold,
  średnio dla 3 seedów `pre` i 3 `rand`. Znak „+” przyjęty wcześniej (eksploracja LLR w dzienniku),
  podajemy też AUC ze znakiem „−” dla przejrzystości.

### S7. Skrypt i wznawianie
`scripts/07e_stage0.py --config [--extract-only]`: (1) ekstrakcja brakujących bloków (pomija
istniejące pliki), (2) sondy z `run_state.json` (pomija gotowe), (3) analiza i zapis. Kod w
`src/wyrocznia/stage0.py`; testy na małym modelu (jak `test_finetune`).

## Risks / Trade-offs

- [Dobór prób po obejrzeniu wyników] → rejestr zamknięty, commit planu przed ekstrakcją.
- [Więcej kolumn = większa wariancja sondy] → wybór C zagnieżdżony jak dotąd; Z1 jako najmniejszy krok.
- [RC: okno nie jest symetryczne (wariant 256 vs 255)] → w RC lewy kontekst ma 255 nt zamiast 256;
  różnica 1 nt pomijalna, opisana.
- [Wynik pozytywny w sondzie ≠ sukces dostrajania] → reguła S5 mówi tylko „warto spróbować”.
- [Diagnostyka D-trinuc jest liczona na tych samych danych, które badanie już oglądało] → podajemy
  jako weryfikację liczb subagenta, nie nowy wniosek.

## Migration Plan

Nowe pliki; istniejące cechy i wyniki bez zmian. Wycofanie = usunięcie `features/*/S_main_s0_*`,
`results/probe/stage0/`, T5, sekcji `stage0` i nowego kodu.
