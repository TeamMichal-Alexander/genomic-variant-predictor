# Design: `e4-combined`

## Context

Motywacja: `proposal.md`. Wymagania: `specs/combined-probing/spec.md`.

Stan wejściowy (wszystko na dysku, nic nie trzeba liczyć od nowa poza nowymi sondami):
- cechy `features/{pre_s0..s2, rand_s0..s2}/S_main_{down,site}.npy` (N × 7 × 256, float16),
  `features/baseline_trinuc/S_main.npy` (192, one-hot), `features/baseline_kmer/S_main.npz`
  (5 780, CSR), każdy z `S_main_ids.npy`;
- `results/probe/oof_*.parquet` (86 sond pojedynczych, kolumny `variation_id, gene, label, fold,
  score, pred`), `results/probe/layer_selection.json` (reguła D3: `pre` L2 `down` C=1, `rand` L1
  `down` C=0,01);
- `probe.run_probe` (protokół §12, przyjmuje macierz gęstą lub rzadką), `probe.load_features`
  (kontrola kolejności), `metrics.GeneBootstrap`, `analysis.boot_auc_matrix` / `pair_aggregate`,
  `metrics.classify_effect` (progi D5).

Co już widzieliśmy na `S_main`: wszystkie sondy pojedyncze, H1/H2/LLR. **Nie** widzieliśmy żadnej
sondy łączonej ani AUC wewnątrz klas trinukleotydu. Ten dokument jest planem analizy i musi być
zacommitowany przed pierwszym uruchomieniem (zadanie 1.1).

## Goals / Non-Goals

**Goals:**
- Odpowiedzieć na dwa pytania z zapisaną z góry regułą interpretacji: czy `pre` wnosi informację
  ponad trinukleotyd (Q1) i czy wynika to z pretrainingu (Q2).
- Dać drugi, niezależny od nowych sond pomiar tego samego (AUC wewnątrz klas trinukleotydu).
- Rozkład wkładów źródeł cech w tabeli T3.

**Non-Goals:**
- Szukanie najlepszego modelu łączonego (bez przeglądu warstw, poolingów, wag bloków).
- Cokolwiek na zbiorze T (por. Open Questions).
- Zmiana kandydata do prerejestracji wyznaczonego regułą D3.

## Decisions

### P1. Zestawy cech — stałe, z reguły D3
| Zestaw | Bloki | Rola |
|---|---|---|
| A | trinuc | baza (istniejący OOF `oof_baseline_trinuc.parquet`) |
| B_k | trinuc + `rand_k` L1 `down` | kontrola: ile dodaje sama architektura |
| C_k | trinuc + `pre_k` L2 `down` | **główny** |
| D0 | trinuc + k-mery | baza dla Q3 |
| D_k | trinuc + k-mery + `pre_k` L2 `down` | wtórny |

Warstwy czytane z `layer_selection.json`, nie wpisywane na sztywno — jeśli reguła wskaże co innego,
zestawy podążą za nią. `rand` dostaje **swoją** najlepszą warstwę (jak komparator w H1), żeby nie
osłabiać kontroli.
Alternatywa: `rand` na L2 (ta sama warstwa co `pre`). Odrzucona: słabszy komparator zawyżałby Q2.

### P2. Łączenie: zwykła konkatenacja kolumn, bez wag bloków
Bloki są łączone kolumnowo; sonda standaryzuje każdą kolumnę osobno (jak dotąd) i używa jednego C z
zagnieżdżonego wyboru. Dla C_k bloki są porównywalnej wielkości (192 i 256 kolumn). Dla D_k k-mery
(5 780) mogą zdominować karę L2 — dlatego D jest **wtórny** i raportowany z tym zastrzeżeniem.
Macierz z blokiem rzadkim jest rzadka; standaryzacja wtedy bez odejmowania średniej (jak w sondzie
k-merów), co przy wyrazie wolnym nie zmienia modelu.
Alternatywy: (a) wagi bloków 1/√d po standaryzacji — wymaga własnego kroku potoku i jest kolejnym
„pokrętłem”, które trzeba by uzasadnić; (b) osobne C dla bloków — nie wspiera tego regresja
logistyczna sklearn. Obie odrzucone na rzecz najprostszego, z góry ustalonego wariantu.

### P3. Stacking na OOF — nie jako analiza główna
Uczenie modelu na istniejących OOF-ach ma subtelny przeciek (OOF wierszy treningowych meta-modelu
pochodzą z modeli, które widziały jego fold testowy). Konkatenacja przez `run_probe` jest czysta.
Stacking nie jest liczony w tej zmianie.

### P4. Statystyka przyrostu
Wspólna macierz AUC z bootstrapu po genach (`stats.boot_seed`, `stats.n_boot`) dla A, B_k, C_k, D0,
D_k — te same próby co w H1/H2, więc Δ są sparowane.
- Q1: Δ = średnia_k AUC(C_k) − AUC(A); Δ_k = AUC(C_k) − AUC(A).
- Q2: Δ = średnia_k [AUC(C_k) − AUC(B_k)].
- Q3: Δ = średnia_k AUC(D_k) − AUC(D0).
Dla każdej: CI 95% (percentyle), p jak w `paired_bootstrap` (z `p_floor`), Δ_k z CI, „wszystkie
Δ_k > 0”, etykieta D5 (`classify_effect`). Holm dla rodziny {Q1, Q2}; Q3 bez korekty, oznaczone
„wtórne”.

### P5. AUC wewnątrz klas trinukleotydu
Klasa wariantu = indeks jedynki w wierszu cech trinukleotydu (192 klasy: kontekst × zamiana, tak jak
w baseline, bez sklejania nici). **Grupa = klasa × fold zewnętrzny** (poprawka przed pierwszym
uruchomieniem na `S_main`, wykryta testem syntetycznym): OOF składa się z 5 modeli, więc ta sama klasa
dostaje w różnych foldach różne oceny; pary z różnych foldów mierzyłyby różnice kalibracji modeli,
a nie wariantów (kontrola trinukleotydu dawała 0,35 zamiast 0,5). W obrębie foldu i klasy sonda
trinukleotydu daje jedną ocenę, więc kontrola = dokładnie 0,5. AUC_wewn = (Σ_klas par P>B + ½ remisów) / Σ_klas par P×B, tylko klasy
z obiema etykietami. CI: bootstrap po genach z tymi samymi próbami — wariant wylosowanego genu
wchodzi z wagą równą liczbie wylosowań. Liczymy dla OOF: `pre_k` (warstwa z reguły), `rand_k` (jego
warstwa), k-mery, trinukleotyd (kontrola = 0,5), oraz Δ = średnia_k [AUC_wewn(pre_k) −
AUC_wewn(rand_k)]. Raport: liczba klas użytych / pominiętych i liczba par.
Uzasadnienie: pytanie „czy model rozróżnia warianty, których trinukleotyd nie rozróżnia” bez
dodatkowych sond i bez wyboru C; najbardziej czytelne dla jury.

### P6. Reguły interpretacji (zapisane przed uruchomieniem)
- **Q1 CI > 0 i Q2 CI > 0** → „model wnosi informację ponad trinukleotyd i jest ona efektem
  pretrainingu” (skala wg D5: „praktycznie istotne” od Δ ≥ 0,02).
- **Q1 CI > 0, Q2 CI zawiera 0** → „dodatek ponad trinukleotyd daje sama architektura / losowe
  rzutowanie kontekstu; pretraining nie dokłada pewnego przyrostu”.
- **Q1 „≈”** (CI w ±0,02) → „przy tej sondzie model nie dodaje istotnej informacji do trinukleotydu”.
- **Q1 nierozstrzygnięte** → raportujemy jako brak rozstrzygnięcia, bez dalszych prób.
- AUC wewnątrz klas: `pre` > 0,5 (CI) i Δ `pre` − `rand` > 0 (CI) wzmacnia odczyt Q1/Q2; sprzeczność
  z Q1/Q2 raportujemy wprost, bez wybierania korzystniejszej miary.
- Seedy niezgodne co do znaku Δ_k → etykieta „nierozstrzygnięte” niezależnie od CI średniej (jak D5).

### P7. Wyniki osobno od sond pojedynczych
`results/probe/combined/` (OOF `oof_<zestaw>.parquet`, `combined.json`, `meta.json`) i
`results/tables/T3_combined.csv`. `summary.csv` i T2 bez zmian — ich kontrakty (86 wierszy) zostają.

### P8. Konfiguracja
Sekcja `combined` w `configs/default.yaml`: nazwy zestawów i ich bloki (źródło cech, opcjonalnie
„warstwa z reguły dla pre/rand”), ścieżka pliku reguły, katalog wyników. Hiperparametry sondy
(`probe.*`) i statystyki (`stats.*`) wspólne z resztą projektu.

## Risks / Trade-offs

- [Analiza post hoc na znanym zbiorze] → plan commitowany przed uruchomieniem; brak wyboru najlepszej
  kombinacji; wynik opisany jako eksploracyjny; T nietknięty.
- [Dominacja k-merów w D] → D wtórny, z zastrzeżeniem; główny wniosek z C (bloki ~równe).
- [Konkatenacja zwiększa liczbę cech → przeuczenie sondy] → zagnieżdżony wybór C po genach, jak w
  każdej sondzie; flaga C na krawędzi siatki w T3.
- [Wolna sonda D (rzadka, 6 228 kolumn × 7 wartości C × 3 foldy wewn. × 5 foldów)] → pomiar czasu
  na pierwszym zestawie D; skrypt pomija zestawy z istniejącym wynikiem (wznawianie).
- [Klasy trinukleotydu z jedną etykietą lub bardzo małe] → pomijane i raportowane; AUC ważone parami,
  więc małe klasy mają mały wpływ.
- [Mieszanie gęstych float16 z rzadkimi] → rzutowanie do float64 jak w `run_probe`; test na
  zgodność wartości bloku po połączeniu.

## Migration Plan

Nowe pliki i nowa sekcja konfiguracji; istniejące wyniki i kontrakty bez zmian. Wycofanie = usunięcie
`results/probe/combined/`, T3, sekcji `combined` i nowego kodu.

## Open Questions

- Czy `e4-prereg` ma zawierać **hipotezę wtórną** „C > B na T” (trinukleotyd + `pre` lepsze niż
  trinukleotyd + `rand` na VUS z 2026)? Decyzja zespołu przed tagiem `prereg`; nie zmienia tej
  zmiany (tu liczymy tylko `S_main`), a cechy T dla zestawów są już wyekstrahowane.
