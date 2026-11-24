# Aneks nr 1 do prerejestracji oceny na zbiorze T

Data: **2026-11-24** · commit `79de47af8b9216e6c9393a208fd25d9270a69a19` · plan: `openspec/changes/e8-predict-t/design.md (T1–T9)`

**Aneks nie dodaje i nie zmienia żadnej hipotezy; results/prereg.json pozostaje bez zmian. Doprecyzowuje parametry analiz, które TECHNICAL §13.6 wymienia bez parametrów, oraz sposób wykonania predykcji.**

Prerejestracja: `results/prereg.json` (tag `prereg`, data 2026-11-24), SHA-256 `a73fc28134058dbbe862023258a954663a99e452746ef4aa35ad0c40a3afbdbb`.
Aneks sporządzony przed ekstrakcją cech T dla odczytu bezwzględnego i przed jakimikolwiek predykcjami dla T. Hipotezy: **bez zmian** (lista hipotez aneksu jest pusta).

## 1. Analizy wrażliwości (TECHNICAL §13.6)

### 1.1 Pooling `site`

pooling site zamiast down (§13.6): ta sama warstwa co metoda główna, C z reguły prerejestracji; sondy pre_s0..s2 i rand_s0..s2.

| Model | Warstwa | C | Głosy foldów |
|---|---|---|---|
| `pre_s0..s2` | 2 | 0.001 | 0.0001 ×2, 0.001 ×8, 0.01 ×1, 0.1 ×1, 1 ×3 |
| `rand_s0..s2` | 2 | 0.1 | 0.1 ×11, 1 ×4 |

### 1.2 Tylko `stars ≥ 2`

tylko stars ≥ 2 (§13.6): podzbiór T przy ewaluacji — warianty z gwiazdkami 2026 ≥ 2; te same predykcje, AUC wszystkich metod; bez dodatkowych predykcji.

### 1.3 Podział wariantowy

podział wariantowy (§13.6): sondy uczone na całym S_all (geny T dozwolone, warianty T nie); C z prereg.json; zmienia się tylko zbiór uczący.

Zbiór uczący: `S_all` = 81579 wariantów (`S_main` 36893 + 44686 dodatkowych, z czego 44686 w genach T). Wspólnych wariantów z T: 0.

| Metoda | Warstwa | C (z prerejestracji) |
|---|---|---|
| `main` — sonda Δ down, pre_s0..s2 (średnia wyników 3 sond) | 2 | 1 |
| `rand_same` — sonda Δ down, rand_s0..s2, ta sama warstwa | 2 | 0.1 |
| `trinuc` — baseline_trinuc | — | 1 |
| `kmer` — baseline_kmer | — | 1e-05 |

Zastrzeżenie: wynik mierzy także pamiętanie okolicy — okna wariantów z tego samego genu nachodzą na siebie; nie zastępuje wyniku głównego.

## 2. Próba generalna na `S_main`

próba generalna: ten sam kod co dla T przewiduje każdy fold S_main z sond uczonych na pozostałych foldach ze stałym C z prerejestracji; AUC każdej metody (średnia seedów) porównane z AUC walidacji krzyżowej; przekroczenie progu = stop i wyjaśnienie w dzienniku, bez zmiany metody, parametrów i progu.

**Próg zgodności: |różnica AUC| ≤ 0.010 dla każdej metody.**

## 3. Definicja wyników

- sonda końcowa: ten sam potok co w walidacji krzyżowej (standaryzacja dopasowana tylko na zbiorze uczącym, regresja logistyczna class_weight=balanced), uczona na całym S_main ze stałym C z prereg.json
- wynik sondy = prawdopodobieństwo klasy P; wynik metody = średnia prawdopodobieństw seedów; predykcja binarna = średnia ≥ 0,5
- zestawy łączone i odczyt bezwzględny: seed k modelu z seedem k; trinuc i k-mery: jedna sonda
- zero-shot: −LLR seq, średnia po pre_s0..s2; bez progu i bez predykcji binarnej

## 4. Zawartość pliku predykcji

- variation_id, gene — jeden wiersz na wariant T, w kolejności listy wariantów T
- score_<metoda> — wynik średni każdej z 11 metod z prereg.json
- score_<metoda>_s<k> — wynik każdego seeda dla metod opartych na modelach
- pred_<metoda> — predykcja binarna dla metod z sondą
- sens_site_* i sens_varsplit_* — wyniki analiz wrażliwości

## 5. Błędy — zatrzymują pracę

- wartości puste w cechach lub wynikach
- wynik sondy poza przedziałem (0, 1)
- kolejność variation_id w bloku cech inna niż lista wariantów T
- wspólne warianty zbioru uczącego i T; w podziale genowym także wspólne geny
- results/prereg.json na dysku inny niż pod tagiem prereg; brak aneksu
- niezaliczona próba generalna
- cechy bezwzględne T: ALT − REF w pozycji wariantu różne od zapisanego site albo naruszona przyczynowość
- ponowne uruchomienie etapu predykcji daje inną sumę SHA-256 pliku

## 6. Obserwacje — tylko do raportu, nie zmieniają metody

- średni wynik i udział predykcji P na T wobec S_main
- korelacje wyników między seedami i między metodami
- rozkład klas trinukleotydu T wobec S_main
- liczba ostrzeżeń o zbieżności

## 7. Błąd wykryty po odsłonięciu etykiet

- wynik z predykcji pod tagiem z TECHNICAL §13.4 jest publikowany zawsze
- błąd w kodzie ewaluacji: poprawka i ponowne liczenie (predykcje zamrożone), wpis w dzienniku
- błąd w predykcjach: poprawka, nowe predykcje pod nowym tagiem, w sprawozdaniu oba wyniki z opisem błędu

## 8. Dowód pochodzenia

- `results/probe/summary.csv`: `e96bd6fdc23b003f159a80d1c05cee5afa07c863eafa84cfd4b7f4218b7a3385`
