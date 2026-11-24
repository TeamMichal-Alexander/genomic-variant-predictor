## Context

Motywacja: `proposal.md` — Why. Stan wyjściowy (sprawdzony 2026-11-24):

- `results/prereg.json` pod tagiem `prereg`: 11 metod z warstwą i C, hipotezy H3, H1-T, W1–W4,
  analizy opisowe i trzy analizy wrażliwości z §13.6 wymienione bez parametrów.
- T: 7 303 warianty w 1 134 genach (`T_ids.parquet`, bez etykiet); 0 wspólnych wariantów i genów
  z `S_main`. Cechy T gotowe: Δ `down` i `site` (warstwy 0–6), LLR `[site, seq]`, trinuc, k-mery.
  Brak cech odczytu bezwzględnego dla T — `absread` ma na stałe nazwę zbioru `S_main`.
- `S_all` = `S_main` + 44 686 wariantów (22 535 P, 22 151 B), wszystkie w genach T; okien i cech
  dla nich nie ma.
- `probe.run_probe` robi wyłącznie walidację krzyżową; model sondy buduje `probe._make_model`.
- Gwiazdki z 2026 roku dla T są w pliku etykiet (TECHNICAL §6.4), więc „`stars ≥ 2`” da się
  zastosować dopiero przy ewaluacji.
- `tests/test_sealed_access.py` zabrania słowa zastrzeżonego dla katalogu etykiet w `src/`
  i `scripts/` poza skryptami 02 i 09 — tag z §13.4 zawiera to słowo, więc kod go nie wymienia.

## Goals / Non-Goals

**Goals:**

- Plik predykcji, z którego ewaluacja policzy wszystko, co obiecuje prerejestracja i aneks, bez
  uczenia modeli i bez czytania cech.
- Każda decyzja uzupełniająca zapisana i otagowana przed powstaniem predykcji.
- Kontrola poprawności całej ścieżki na danych, które wolno oglądać (`S_main`).
- Pełny dowód pochodzenia: sumy plików, parametry, współczynniki.

**Non-Goals:**

- Ewaluacja, etykiety T, wykres F3; nowe hipotezy; zmiana `prereg.json`.
- Analizy wrażliwości dla hipotez wtórnych (A3, zestawy łączone).
- Ponowny wybór C lub warstwy; jakakolwiek decyzja zależna od tego, jak wyglądają wyniki na T.

## Decisions

### T1. Aneks zamiast zmiany prerejestracji

`results/prereg_addendum.json` + `.md`, budowane z sekcji `timetest` konfiguracji i z wyników
`S_main`, chronione jak prerejestracja (odmowa nadpisania, suma SHA-256 `prereg.json` w środku).
Aneks zawiera T2–T8, ma pustą listę hipotez i zdanie „nie dodaje ani nie zmienia hipotez”.
Commit + tag `prereg-a1` przed ekstrakcją cech T i przed predykcjami.

*Alternatywa odrzucona:* doprecyzowanie tylko w kodzie — nie zostawia datowanego śladu przed
predykcjami; zmiana `prereg.json` — plik jest pod tagiem.

### T2. Pooling `site` (§13.6)

Warstwa 2 (ta sama co metoda główna — zmienia się tylko pooling), C z reguły prerejestracji
(moda z foldów i seedów `S_main`, remis → mniejsze) policzonej z `results/probe/summary.csv`:
oczekiwane `pre` 0,001, `rand` 0,1 — wartości wpisuje do aneksu kod, nie ręka. Liczone dla
`pre_s0…s2` i `rand_s0…s2`.

### T3. „Tylko `stars ≥ 2`” (§13.6)

Podzbiór T przy ewaluacji: warianty z gwiazdkami 2026 ≥ 2, te same predykcje, AUC wszystkich
metod. Nie wymaga predykcji. *Alternatywa odrzucona:* filtr zbioru uczącego (1 737 P w `S_main`)
— to inny model, nie analiza wrażliwości wyniku głównego.

### T4. Podział wariantowy (§13.6)

Zbiór uczący = całe `S_all` (81 579; geny T dozwolone, warianty T nie — asercja 0 wspólnych
`variation_id`). Metody: główna, `rand` na tej samej warstwie, trinuc, k-mery — komparatory są
konieczne, bo z dodatkowych danych skorzysta także baseline. C z `prereg.json` (zmienia się tylko
zbiór uczący). Zbiór dodatkowy „X” = `S_all` minus `S_main`: okna przez istniejące
`windows.extract_windows` z kontrolą zgodności REF, cechy Δ `down` tylko dla warstwy 2 (ok. 23 MB
na model), trinuc i k-mery przez istniejące funkcje. Zapisane zastrzeżenie: wynik tej analizy
mierzy także „pamiętanie okolicy” (okna wariantów z tego samego genu nachodzą na siebie).

### T5. Sondy końcowe i definicja wyników

- Model sondy: `probe._make_model(C, sparse, max_iter)` — ten sam potok co w walidacji
  krzyżowej (StandardScaler dopasowany na zbiorze uczącym, regresja logistyczna
  `class_weight="balanced"`). Jedno dopasowanie na metodę i seed.
- Wynik sondy = prawdopodobieństwo klasy P. Wynik metody = średnia prawdopodobieństw seedów;
  predykcja binarna = średnia ≥ 0,5. Metody bez seedów (trinuc, k-mery): jedna sonda.
- Zestawy łączone i odczyt bezwzględny: bloki cech składane istniejącymi funkcjami
  (`combined.stack_blocks`, `absread.build_matrix`) — seed k modelu z seedem k.
- Zero-shot: −LLR `seq` (kolumna 1 pliku LLR), średnia po `pre_s0…s2`; bez progu.
- `absread`: nazwa zbioru staje się parametrem ścieżek (domyślnie `S_main`, zachowanie bez zmian).

### T6. Próba generalna na `S_main`

Dla każdej metody z sondą: dla k = 0…4 sonda końcowa (ten sam kod co dla T) uczona na foldach
≠ k ze stałym C z prerejestracji przewiduje fold k; AUC z połączonych predykcji, średnia po
seedach. Porównanie z AUC walidacji krzyżowej zapisanym w `results/` (zagnieżdżony wybór C).
**Próg: |różnica| ≤ 0,010 dla każdej metody.** Wynik w `results/timetest/rehearsal.json`.
Przekroczenie = stop: szukamy błędu; kontynuacja wymaga wpisu w dzienniku z wyjaśnieniem.
Metody, parametrów ani progu z tego powodu nie zmieniamy.

### T7. Kontrole bez etykiet T

**Błędy (zatrzymują):** wartości puste; wynik sondy poza (0, 1); kolejność `variation_id`
w bloku cech ≠ lista T; wspólne warianty (i geny w podziale genowym) zbioru uczącego z T;
`prereg.json` na dysku ≠ wersja pod tagiem `prereg`; brak aneksu; niezaliczona próba generalna;
dla cech bezwzględnych T: ALT − REF w pozycji wariantu ≠ zapisane `site` albo naruszona
przyczynowość; drugie uruchomienie daje inną sumę SHA-256 pliku.

**Obserwacje (tylko do raportu `checks.json`):** średni wynik i udział predykcji P na T vs
`S_main`; korelacje wyników między seedami i między metodami; rozkład klas trinukleotydu T vs
`S_main`; liczba ostrzeżeń o zbieżności. Żadna obserwacja nie zmienia metody.

### T8. Błąd wykryty po odsłonięciu etykiet

Wynik z predykcji pod tagiem z §13.4 jest publikowany zawsze. Błąd w kodzie ewaluacji:
poprawiamy i liczymy ponownie (predykcje są zamrożone), wpis w dzienniku. Błąd w predykcjach:
poprawka → nowe predykcje pod nowym tagiem → w sprawozdaniu oba wyniki z opisem błędu.

### T9. Pliki, etapy, tagi

`scripts/08_predict_timetest.py --config --stage {addendum,features,rehearsal,predict}`:

| Etap | Wyjście |
|---|---|
| `addendum` | `results/prereg_addendum.json`, `.md` |
| `features` | `features/<tag>/T_abs_*`, `data/processed/windows_X.npy`, `alt_X.npy`, `features/<tag>/X_down_L2.npy`, `features/baseline_*/X.*` |
| `rehearsal` | `results/timetest/rehearsal.json` |
| `predict` | `results/timetest/predictions.parquet`, `manifest.json`, `checks.json`, `models/*.npz`, `meta.json` |

`predictions.parquet`: `variation_id`, `gene`, `score_<metoda>`, `score_<metoda>_s<k>`,
`pred_<metoda>`; analizy wrażliwości z prefiksem `sens_site_` i `sens_varsplit_`.
Kolejność tagów: `prereg` (jest) → `prereg-a1` (aneks) → tag z §13.4 (ręcznie, po akceptacji
zespołu, na commicie z plikiem predykcji). Każdy tag wypychany na GitHub przed następnym krokiem,
jeśli zespół o to poprosi — zewnętrzny znacznik czasu.

## Risks / Trade-offs

- [Aneks po prerejestracji może wyglądać na zmianę planu] → nie zawiera hipotez, powstaje przed
  predykcjami, ma własny tag i sumę niezmienionego `prereg.json`.
- [Próba generalna może przekroczyć próg bez błędu, bo stałe C ≠ C wybierane w foldach] →
  próg 0,010 jest szeroki względem znanej płaskości AUC po C; przekroczenie wymaga wyjaśnienia,
  nie zmiany metody.
- [Podział wariantowy podwaja zbiór uczący i zmienia proporcję klas] → to celowa analiza
  wrażliwości z TECHNICAL; opisana z zastrzeżeniem, nie zastępuje wyniku głównego.
- [Ekstrakcja na MPS nie jest bitowo powtarzalna między maszynami] → powtarzalność sprawdzamy
  dla etapu predykcji na zapisanych cechach; sumy plików cech są w manifeście.
- [Ktoś uruchomi ewaluację przed tagiem] → poza zakresem tej zmiany; skrypt 09 nie istnieje,
  a CLAUDE.md zabrania jego uruchamiania bez taga i wyraźnej prośby.
- [Szacunki czasu i miejsca niezmierzone] → etap `features` raportuje czas i rozmiar; wpis do dziennika.
