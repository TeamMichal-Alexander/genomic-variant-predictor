# Prerejestracja oceny na zbiorze T

Data: **2026-11-24** · commit `4eea7bc8bcd3f82cd17b93c450e44314cb3fd8ab` · plan: `openspec/changes/e4-prereg/design.md (G1–G8)`

Zapis sporządzony **przed** powstaniem jakichkolwiek predykcji dla zbioru T. Wszystkie parametry wynikają z walidacji krzyżowej na `S_main`; etykiety T są zaplombowane. Plik maszynowy: `results/prereg.json` (ta sama treść).

## 1. Metoda główna

- **Model:** sonda Δ down, pre_s0..s2 (średnia wyników 3 sond) (`main`)
- **Warstwa:** 2 · **pooling:** `down` · **C:** 1
- **Próg:** średnie prawdopodobieństwo z 3 sond ≥ 0,5 (odpowiednik predict() przy class_weight=balanced)
- **Metryka główna:** ROC-AUC na T · dodatkowe: macro-F1, PR-AUC, zrównoważona dokładność
- **Podział:** gene-disjoint (S_main); sondy końcowe uczone na całym S_main

## 2. Metody i parametry sond końcowych

Reguła C: moda C z foldów zewnętrznych i seedów na S_main; remis → mniejsze C (reguła D3). Siatka: 1e-06, 1e-05, 0.0001, 0.001, 0.01, 0.1, 1.

| Id | Metoda | Warstwa | Pooling | C | Głosy foldów |
|---|---|---|---|---|---|
| `main` | sonda Δ down, pre_s0..s2 (średnia wyników 3 sond) | 2 | down | 1 | 0.001 ×5, 0.01 ×3, 0.1 ×1, 1 ×6 (krawędź siatki: 40%) |
| `rand_same` | sonda Δ down, rand_s0..s2, ta sama warstwa | 2 | down | 0.1 | 0.001 ×2, 0.01 ×1, 0.1 ×9, 1 ×3 (krawędź siatki: 20%) |
| `rand_own` | sonda Δ down, rand_s0..s2, własna najlepsza warstwa | 1 | down | 0.01 | 0.001 ×2, 0.01 ×7, 0.1 ×5, 1 ×1 (krawędź siatki: 7%) |
| `trinuc` | baseline_trinuc | — | — | 1 | 1e-06 ×1, 0.01 ×1, 1 ×3 (krawędź siatki: 80%) |
| `kmer` | baseline_kmer | — | — | 1e-05 | 1e-05 ×4, 0.0001 ×1 (krawędź siatki: 0%) |
| `llr` | zero-shot −LLR seq, pre_s0..s2 (średnia), bez sondy | — | — | — | — |
| `comb_pre` | trinuc + pre Δ down (zestaw C) | 2 | down | 0.01 | 0.001 ×5, 0.01 ×7, 0.1 ×2, 1 ×1 (krawędź siatki: 7%) |
| `comb_rand` | trinuc + rand Δ down (zestaw B) | 1 | down | 0.1 | 0.01 ×2, 0.1 ×8, 1 ×5 (krawędź siatki: 33%) |
| `abs_pre` | odczyt bezwzględny A3, pre_s0..s2 | 2 | — | 0.1 | 0.001 ×1, 0.01 ×6, 0.1 ×8 (krawędź siatki: 0%) |
| `abs_rand` | odczyt bezwzględny A3, rand_s0..s2 | 1 | — | 1 | 0.1 ×6, 1 ×9 (krawędź siatki: 60%) |
| `abs_tri_pre` | trinuc + A3, pre_s0..s2 | 2 | — | 0.01 | 0.001 ×4, 0.01 ×9, 0.1 ×2 (krawędź siatki: 0%) |

Komparatory metody głównej: `rand_same`, `trinuc`, `kmer`, `llr`; dodatkowo raportowany: `rand_own`.

## 3. Hipotezy

Poziom istotności α = 0.05. potwierdzona = kierunek zgodny z zadeklarowanym i p < alpha (wtórne: p po korekcie Holma); wszystkie hipotezy raportowane niezależnie od wyniku.

Korekta wielokrotności — potwierdzające: bez korekty (dwie hipotezy z TECHNICAL §1, obie p raportowane); wtórne: Holm po całej rodzinie W.

| Id | Rola | Treść | Metoda | Kierunek | Komparator | Test |
|---|---|---|---|---|---|---|
| **H3** | potwierdzająca | AUC metody głównej na T > 0,5 | `main` | > | 0,5 | permutacyjny, 10 000 permutacji, jednostronny (§14.5) |
| **H1-T** | potwierdzająca | metoda główna > model losowy na tej samej warstwie | `main` | > | `rand_same` | sparowany bootstrap po genach, 1 000 powtórzeń (§14.3) |
| **W1** | wtórna | odczyt bezwzględny A3(pre) > trinuc | `abs_pre` | > | `trinuc` | sparowany bootstrap po genach, 1 000 powtórzeń (§14.3) |
| **W2** | wtórna | odczyt bezwzględny A3(pre) > A3(rand) | `abs_pre` | > | `abs_rand` | sparowany bootstrap po genach, 1 000 powtórzeń (§14.3) |
| **W3** | wtórna | trinuc + pre > trinuc + rand | `comb_pre` | > | `comb_rand` | sparowany bootstrap po genach, 1 000 powtórzeń (§14.3) |
| **W4** | wtórna | AUC wyniku −LLR seq na T < 0,5 (znak z §11.3 bez zmian) | `llr` | < | 0,5 | permutacyjny, 10 000 permutacji, jednostronny w zadeklarowanym kierunku |

## 4. Zapisane oczekiwania

- metoda główna < trinuc na T (na S_main 0,558 vs 0,582) — porównanie opisowe, bez reguły decyzyjnej

## 5. Analizy opisowe (bez reguły decyzyjnej)

- metoda główna vs trinuc, k-mery, −LLR, rand na własnej najlepszej warstwie: ΔAUC, CI 95%, p, etykieta efektu
- trinuc + A3 (abs_tri_pre) vs trinuc
- AUC wewnątrz genów i wewnątrz klas trinukleotydu dla każdej metody, z liczbą grup mających obie klasy
- wyniki pojedynczych seedów: średnia ± SD (§14.6)
- liczności VUS→B i VUS→P, macierz pomyłek (§13.5)

## 6. Analizy wrażliwości

- podział wariantowy zamiast genowego (§13.6)
- pooling site zamiast down (§13.6)
- tylko warianty ze stars ≥ 2 (§13.6)

## 7. Znane ograniczenia

- W S_main jest 346 wariantów kodonu start (79% P) i 39 nonsense, które przeszły filtr F4; dane bez zmian (tag data-v1); ich usunięcie obniżało AUC wszystkich metod o ok. 0,007 (eksploracja 2026-11-22).
- Hipotezy wtórne W1–W4 oparto na wynikach eksploracyjnych z S_main (E4, E7, eksploracja LLR); rejestr odczytów A1–A3 powstał po obejrzeniu seeda 0.
- Część sygnału odczytu bezwzględnego to położenie, nie zamiana: stan REF przed wariantem daje AUC 0,571 na S_main.
- S_main jest niezrównoważone 5,6 : 1 (B : P); skład klas T jest nieznany do chwili ewaluacji.
- Próbki 100 wariantów (K1) nie sprawdził ręcznie człowiek: 100 automatycznie wobec ClinVar, 10 wzrokowo.
- C sond końcowych jest stałe (moda z foldów S_main), nie wybierane ponownie na całym S_main.

Wszystko, co zostanie policzone na T poza punktami 1–6, ma w sprawozdaniu etykietę „eksploracyjne”.

## 8. Odstępstwa od TECHNICAL

| Data | Co | Powód |
|---|---|---|
| 2026-11-24 | data prerejestracji późniejsza niż w planie (2026-10-23) | przesunięcie harmonogramu, eksperymenty E4–E7 |
| 2026-11-15 | warstwa i C z reguły D3 zamiast wartości przykładowych z §13.3 | §13.3 podaje tylko format; wartości z walidacji krzyżowej na S_main |
| 2026-11-15 | siatka C rozszerzona w dół do 1e-6 dla wszystkich metod | metody wybierały C na dolnej krawędzi starej siatki |
| 2026-11-24 | dodane hipotezy wtórne W1–W4 i analizy opisowe | wyniki eksploracyjne E4, E7 i LLR; zapisane przed predykcjami dla T |
| 2026-11-24 | komparator rand: ta sama warstwa (hipoteza H1-T) oraz dodatkowo własna najlepsza warstwa (opisowo) | zgodność z §13.3 i z planem analizy S_main |

## 9. Dowód pochodzenia (SHA-256 plików źródłowych)

- `results/probe/summary.csv`: `e96bd6fdc23b003f159a80d1c05cee5afa07c863eafa84cfd4b7f4218b7a3385`
- `results/probe/combined/run_state.json`: `442e088dca5b0a2917b9d1d34796d33c4106b78117e658cf840f5e0199c36a3e`
- `results/probe/abs/run_state.json`: `b12d17e1fcb76f4ba4dda0208694c9a5b698381b6d8ab2f2e3caacb0af6736d4`
- `results/probe/layer_selection.json`: `d0bf4e52eb225dae8af2d4153062c5668eb7cf59fef3c3c37c1010c708e518ed`
