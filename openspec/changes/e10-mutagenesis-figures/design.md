## Context

Motywacja: `proposal.md` — Why. Stan wyjściowy:

- Test czasowy policzony: `results/timetest/metrics.json`; plik predykcji pod tagiem
  `predictions-sealed` ma `score_main`, `pred_main` dla 7 303 wariantów T; współczynniki sond
  końcowych w `results/timetest/models/` (`main_s{k}`, `rand_same_s{k}`).
- Kategorie metody głównej na T: TN 2 741, FP 2 412, FN 1 023, TP 1 127 — każda ma dość
  wariantów, więc dobieranie z `S_main` (dopuszczone w §15) nie będzie potrzebne.
- Rozrzut `score_main` na T: SD 0,076; kwartyle 0,453 / 0,538.
- Metoda główna: Δ = h(ALT) − h(REF), warstwa 2, pooling `down` (średnia z pozycji od wariantu
  do końca okna), średnia prawdopodobieństw 3 sond. `extract.extract_pairs` liczy Δ dla par okien.
- `tests/test_sealed_access.py`: katalog etykiet wolno wymieniać tylko w skryptach 02 i 09.
- Logi treningu: `checkpoints/pre_s{k}/log.csv` (strata treningowa co krok, walidacyjna co 500
  kroków) — poza repozytorium. Dla `S_main` zapisany jest wynik próby ewaluacji
  (`results/timetest/rehearsal_eval/metrics.json`) i wszystkie OOF.

## Goals / Non-Goals

**Goals:**

- Wybór wariantów mechaniczny i powtarzalny, zapisany przed losowaniem.
- Mapy, które da się uczciwie zinterpretować: kontrola losowa, skala, z góry opisane artefakty.
- Komplet wykresów z TECHNICAL §16, odtwarzalnych z plików w repozytorium.

**Non-Goals:**

- Wnioski przyczynowe lub biologiczne; testy istotności; mutageneza innych sond (A3, zestawy
  łączone); zmiana czegokolwiek w teście czasowym.

## Decisions

### M1. Wybór wariantów — tryb w skrypcie 09

`scripts/09_evaluate_timetest.py --select-mutagenesis`: te same kontrole dostępu co `--unseal`
(`evaluate.check_access`), potem czysta funkcja wyboru z `mutagenesis.py` (nie zna ścieżki etykiet).

Reguła: kategorie w kolejności TP, TN, FP, FN według `pred_main` i etykiety 2026; w każdej
kategorii warianty tasowane generatorem o ziarnie `[seed, numer kategorii]` (`seed` z configu,
domyślnie 0); brane kolejno te, których gen nie został jeszcze wybrany, aż do 5. Za mało
wariantów → błąd z nazwą kategorii (dobieranie z `S_main` nie jest implementowane, bo liczności
T je wykluczają — zapis w dzienniku). Wynik: `results/mutagenesis/selected.csv` (`variation_id`,
`gene`, `chrom`, `pos`, `ref`, `alt`, `category`, `label_2026`, `pred_main`, `score_main`).
Istniejącej listy tryb nie nadpisuje. Uruchomienie dopisuje wiersz do `eval_runs.jsonl`.

*Alternatywy odrzucone:* dopisanie skryptu 10 do listy uprawnionych (osłabia strażnika);
warianty o skrajnych wynikach (wyraźniejsze mapy, ale dobór skrajności); wybór ręczny.

### M2. Obliczenie map

Dla wariantu: okno REF z `windows_T`, litera ALT. Dla przesunięć −50…+50 bez 0 (pozycje 206…306
bez 256) i każdej z 3 liter różnych od litery referencyjnej w tej pozycji: ta sama zamiana w REF
i ALT → para okien → `extract_pairs` → Δ `down` warstwy 2 → wynik sondy z zapisanych
współczynników (`timetest.score_from_coefs`) → średnia po seedach →
`Δscore(j, b) = wynik' − wynik bazowy`. 300 zamian + 1 para bazowa na wariant; wszystkie
warianty jednego modelu w jednym przebiegu. Litera N w oknie nie jest zamieniana ani wstawiana.

Grupa `pre`: modele `pre_s0…s2`, sondy `main_s{k}`. Grupa `rand` (kontrola, M4): modele
`rand_s0…s2`, sondy `rand_same_s{k}`, ta sama warstwa.

### M3. Kontrola poprawności

Wynik bazowy grupy `pre` policzony na nowo musi być równy `score_main` z pliku predykcji,
a grupy `rand` — `score_rand_same`; tolerancja 0,005 (cechy w pliku predykcji pochodziły
z float16, tu z float32). Przekroczenie = błąd z identyfikatorem wariantu. To sprawdza całą
ścieżkę: okno, indeks wariantu, warstwę, pooling i współczynniki.

### M4. Kontrola losowa i skala

Mapy `rand` liczone identycznie. Podsumowanie (`results/mutagenesis/summary.json`):
- `max_b |Δscore|` w funkcji przesunięcia, średnia i mediana po 20 wariantach, osobno `pre`
  i `rand`, osobno lewa i prawa strona;
- skala odniesienia: SD `score_main` (odpowiednio `score_rand_same`) na T z pliku predykcji;
  udział zamian z |Δscore| większym od tej SD; największa zmiana na wariant;
- to samo w podziale na kategorie TP/TN/FP/FN (po 5 wariantów — tylko opisowo).
Pełne mapy: `results/mutagenesis/delta_scores.parquet` (wariant, grupa, przesunięcie, litera, Δscore).

### M5. Zasady interpretacji zapisane z góry

1. Analiza jest opisowa: 20 wariantów, bez testów, bez werdyktów.
2. Asymetria lewo/prawo wynika częściowo z konstrukcji: zamiana na lewo od wariantu zmienia
   kontekst wszystkich pozycji wchodzących do poolingu `down`; zamiana na prawo w pozycji j
   wpływa tylko na pozycje ≥ j, czyli na coraz mniejszą część średniej. Samej asymetrii nie
   interpretujemy biologicznie.
3. Wzorzec obecny tak samo w `pre` i `rand` przypisujemy architekturze i sondzie, nie
   pretrainingowi. Różnicę `pre` − `rand` opisujemy, nie testujemy.
4. Metoda główna ma na T AUC 0,546 i nie różni się istotnie od modelu losowego — mapy pokazują,
   na co reaguje słaba sonda, a nie mechanizm patogenności.

### M6. Wykresy

- **F2** `F2_roc_S.{png,pdf}`: ROC na `S_main` dla metod z `evaluate.roc_methods`, wyniki
  uśrednione po seedach z OOF (ten sam sposób co w próbie ewaluacji); AUC zgodne
  z `rehearsal_eval/metrics.json`.
- **F4** `F4_confusion.{png,pdf}`: dwa panele (`S_main` — OOF, T) metody głównej, liczby
  i udziały w wierszach, z `rehearsal_eval/metrics.json` i `metrics.json`. Bez etykiet.
- **F5** `F5_learning_curve.{png,pdf}`: strata treningowa (średnia krocząca) i walidacyjna
  3 seedów, linia ln 4; dane przerzedzone zapisane w `results/tables/F5_learning_curve.csv`;
  gdy logów nie ma, wykres powstaje z tego pliku.
- **F6**: `F6_mutagenesis_<variation_id>.{png,pdf}` — dwie mapy 3 × 100 (`pre`, `rand`) we
  wspólnej, symetrycznej skali barw, z kategorią i wynikiem w tytule; `F6_mutagenesis_summary`
  — krzywe z M4 dla `pre` i `rand`.
- Skrypty: `scripts/10_mutagenesis.py` (mapy, podsumowanie, F6), `scripts/11_figures.py`
  (F2, F4, F5). Styl jak F1 i F3: opisy po polsku, przecinek dziesiętny tylko w liczbach.

## Risks / Trade-offs

- [Mapy słabej sondy mogą zostać nadinterpretowane] → zasady M5 w wynikach i w podpisach,
  kontrola losowa obok, skala w jednostkach rozrzutu wyników.
- [20 wariantów to mało] → status opisowy; liczby zbiorcze bez przedziałów ufności i bez testów.
- [Etykiety 20 wariantów T w repozytorium] → wymagane przez §15, dane publiczne; reszta etykiet
  pozostaje poza repozytorium.
- [Tolerancja wyniku bazowego 0,005 może okazać się za ciasna przy float16] → wtedy stop
  i wyjaśnienie; tolerancji nie zmieniamy bez wpisu w dzienniku.
- [Szacunek czasu niezmierzony] → skrypt raportuje czas; wpis w dzienniku.
- [40 plików map] → małe pliki; do sprawozdania wystarczy wykres zbiorczy i kilka przykładów.
