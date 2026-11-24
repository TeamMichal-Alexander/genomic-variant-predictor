## Context

Motywacja i decyzje zespołu: `proposal.md` — Why. Stan wyjściowy:

- TECHNICAL §13.3 podaje format `prereg.json` i wymaga, by decyzje wynikały wyłącznie z walidacji
  krzyżowej na `S_main`. §13.6 dopuszcza analizy dodatkowe „obok” wyniku głównego.
- Reguła D3 już wybrała kandydata: `pre` warstwa 2, pooling `down`, C = 1
  (`results/probe/layer_selection.json`); dla `rand` najlepsza własna warstwa to 1.
- Wyniki `S_main`, które znamy (wszystkie zapisane w `results/`): sonda główna 0,558; trinuc 0,582;
  k-mery 0,584; −LLR 0,467 (czyli sygnał o odwrotnym znaku); trinuc + `pre` 0,610 vs trinuc +
  `rand` 0,600; odczyt bezwzględny A3 0,606 vs `rand` 0,575. E4–E7 mają status eksploracyjny.
- Dla T istnieją okna i cechy Δ (`features/*/T_*.npy`), ale **nie** cechy odczytu bezwzględnego.
  Etykiety T są zaplombowane; ta zmiana nie dotyka niczego z T.
- `tests/test_sealed_access.py` zabrania słowa zastrzeżonego dla katalogu z etykietami w `src/`
  i `scripts/` — nowy kod odwołuje się do kolejnego taga przez „§13.4”, nie przez nazwę.

## Goals / Non-Goals

**Goals:**

- Jeden plik, z którego jednoznacznie wynika, co policzy skrypt predykcji i skrypt ewaluacji.
- Każda liczba w pliku odtwarzalna regułą z plików `S_main` (bez ręcznego wpisywania).
- Lista hipotez zamknięta przed powstaniem predykcji; jawny podział: potwierdzające / wtórne /
  opisowe / eksploracyjne.
- Plik chroniony przed cichą zmianą (odmowa nadpisania, sumy SHA-256, test).

**Non-Goals:**

- Predykcje i ewaluacja na T, ekstrakcja cech T dla A3, wykres F3.
- Zmiana metody głównej, filtrów, danych lub siatki C.
- Wybór „najlepszej” metody na T — plan nie przewiduje żadnego wyboru po odsłonięciu etykiet.

## Decisions

### G1. Metoda główna i komparatory (TECHNICAL §13.3 bez zmian)

- **Główna:** średnia prawdopodobieństw z trzech sond `pre_s0…s2`, Δ `down`, warstwa 2, C = 1;
  sondy uczone na całym `S_main`. Próg klasyfikacji: średnie prawdopodobieństwo ≥ 0,5
  (odpowiednik `predict()` przy `class_weight="balanced"`).
- **Komparatory:** `rand_s0…s2` na **tej samej warstwie** (2), `baseline_trinuc`, `baseline_kmer`,
  zero-shot −LLR `seq` (znak z §11.3, średnia z `pre_s0…s2`).
- **Dodatkowo raportowany:** `rand` na własnej najlepszej warstwie (1) — ostrzejsze porównanie,
  tak jak (ii) w planie analizy `S_main`.
- Metryka główna ROC-AUC; dodatkowe macro-F1, PR-AUC, zrównoważona dokładność (§14.1).

*Alternatywa odrzucona:* A3 jako metoda główna — plan zmieniałby się po obejrzeniu `S_main`
(decyzja zespołu 2026-11-24).

### G2. Hipotezy potwierdzające na T

| Id | Treść | Test | Wniosek „potwierdzona” |
|---|---|---|---|
| H3 | AUC metody głównej na T > 0,5 | permutacyjny, 10 000 permutacji, jednostronny (§14.5) | p < 0,05 |
| H1-T | metoda główna > `rand` (ta sama warstwa) na T | sparowany bootstrap po genach, 1 000 powtórzeń (§14.3) | ΔAUC > 0 i p < 0,05 |

H2 (warstwy) została rozstrzygnięta na `S_main` i nie jest powtarzana na T. Bez korekty
wielokrotności między H3 i H1-T: to dwie hipotezy z TECHNICAL §1, każda z własnym testem; obie
liczby p są raportowane.

Porównania metody głównej z trinuc, k-merami, −LLR i `rand` L1: ΔAUC z CI 95% i p, etykieta
efektu z `metrics.classify_effect`. Są to **porównania opisowe** — nie mają reguły „potwierdzona”.
Zapisane oczekiwanie na podstawie `S_main`: metoda główna < trinuc.

### G3. Hipotezy wtórne — rodzina 4, korekta Holma

| Id | Treść | Metody | Test |
|---|---|---|---|
| W1 | odczyt bezwzględny A3(`pre`) > trinuc | A3: h(REF), h(ALT) w pozycjach 256, 257, warstwa 2; średnia 3 seedów | sparowany bootstrap |
| W2 | A3(`pre`) > A3(`rand`) | `rand` warstwa 1 (jak w E7) | sparowany bootstrap |
| W3 | trinuc + `pre` Δ `down` > trinuc + `rand` Δ `down` | zestawy C i B z `e4-combined` | sparowany bootstrap |
| W4 | AUC wyniku −LLR `seq` na T < 0,5 | zero-shot, bez sondy, znak z §11.3 | permutacyjny, jednostronny w zadeklarowanym kierunku |

„Potwierdzona” = kierunek zgodny z zadeklarowanym i p po korekcie Holma (po 4) < 0,05.
Wszystkie cztery są raportowane niezależnie od wyniku.

Uzasadnienie doboru („żeby nie było pytań”):

- **Mało i każda z osobnym pytaniem:** W1 — czy nowy odczyt przebija prosty baseline; W2 — czy to
  zasługa pretrainingu; W3 — czy pretraining wnosi coś ponad trinuc; W4 — czy odwrócony znak LLR
  się powtarza. Każda wynika z wyniku eksploracyjnego zapisanego w dzienniku przed tą zmianą.
- **W4 nie odwraca znaku.** Wynik −LLR zostaje taki jak w §11.3 i jest komparatorem z G1;
  hipoteza mówi tylko, że jego AUC będzie poniżej 0,5. Odwrócenie znaku po fakcie byłoby
  dopasowaniem do danych.
- **Nie wchodzą do rodziny:** trinuc + A3 (silnie zależne od W1 i W3, powiększałoby korektę bez
  nowego pytania) i AUC wewnątrz genów (na T nie wiadomo, ile genów ma obie klasy) — obie rzeczy
  są w analizach opisowych (G4).
- **Prior genu** nie jest komparatorem: geny T są rozłączne z `S_main`, więc częstości z `S_main`
  nie da się przenieść.

### G4. Analizy opisowe i wrażliwości (bez reguły decyzyjnej)

- **Opisowe:** trinuc + A3 vs trinuc; AUC wewnątrz genów i wewnątrz klas trinukleotydu dla każdej
  metody (z liczbą grup mających obie klasy); wyniki pojedynczych seedów (średnia ± SD, §14.6);
  liczności VUS→B i VUS→P, macierz pomyłek (§13.5).
- **Wrażliwości z TECHNICAL §13.6:** podział wariantowy, pooling `site`, `stars ≥ 2`.
- Cokolwiek policzone na T spoza G1–G4 ma w sprawozdaniu etykietę „eksploracyjne”.

### G5. Parametry sond końcowych — jedna reguła

Dla każdej metody z sondą: C = moda wartości wybranych w foldach zewnętrznych (dla metod
z seedami — z foldów wszystkich seedów razem), remis → mniejsze C. To reguła D3 rozciągnięta na
wszystkie metody. Źródła:

| Metoda | Plik źródłowy |
|---|---|
| główna, `rand` L2, `rand` L1, trinuc, k-mery | `results/probe/summary.csv` (`C_per_fold`) |
| trinuc + `pre` (C), trinuc + `rand` (B) | `results/probe/combined/run_state.json` |
| A3 `pre`, A3 `rand`, trinuc + A3 | `results/probe/abs/run_state.json` |

Skrypt sprawdza, że wynik reguły dla metody głównej jest równy `layer_selection.json`
(warstwa 2, `down`, C = 1) — w razie niezgodności przerywa. Siatka C i protokół sondy §12 bez
zmian. Plik zapisuje też udział foldów z C na krawędzi siatki (informacja, nie zmienia wyboru).

*Alternatywa odrzucona:* ponowny wybór C walidacją krzyżową na całym `S_main` przy uczeniu sond
końcowych — działa, ale wartości nie byłyby znane w chwili prerejestracji.

### G6. Budowa i ochrona pliku

- Deklaracje (hipotezy, komparatory, analizy, ograniczenia, odstępstwa) są w sekcji `prereg`
  konfiguracji; wartości liczbowe wyprowadza moduł z plików źródłowych. `prereg.json` = deklaracje
  + parametry + sumy SHA-256 źródeł + commit + data.
- Walidacja przed zapisem: komplet pól hipotezy, unikalne identyfikatory, każda metoda z hipotezy
  ma parametry, metoda główna = sonda Δ `down` na `pre`, żadne źródło spoza wyników `S_main`.
- Skrypt `07g_prereg.py`: `--dry-run` wypisuje plan bez zapisu; zwykłe uruchomienie zapisuje oba
  pliki i `meta.json`; przy istniejącym `prereg.json` odmawia (brak flagi wymuszającej — zmiana
  pliku wymaga świadomego usunięcia i wpisu w dzienniku, zasada 2 w CLAUDE.md).
- Test stały `test_prereg`: jeśli `results/prereg.json` istnieje, to przechodzi walidację, zgadza
  się z `layer_selection.json` i ma aktualne sumy SHA-256 źródeł.

### G7. Ograniczenia i odstępstwa zapisane w pliku

Ograniczenia: (1) 346 wariantów kodonu start (79% P) i 39 nonsense w `S_main` przeszło filtr F4;
dane bez zmian (`data-v1`), usunięcie obniżało AUC wszystkich metod o ok. 0,007; (2) hipotezy
wtórne oparto na wynikach eksploracyjnych, rejestr odczytów A1–A3 powstał po obejrzeniu seeda 0;
(3) część sygnału odczytu bezwzględnego to położenie, nie zamiana (REF@255: 0,571); (4) `S_main`
niezrównoważone 5,6 : 1; (5) setki wariantów z K1 nie sprawdził ręcznie człowiek.

Odstępstwa od TECHNICAL (z datą i powodem): data prerejestracji późniejsza niż w planie;
warstwa i C z reguły D3 zamiast wartości przykładowych; dodane hipotezy wtórne W1–W4 i analizy
opisowe; doprecyzowany komparator `rand` (ta sama warstwa + dodatkowo własna najlepsza); siatka C
rozszerzona 2026-11-15.

### G8. Kolejność i tag

Plan (ten dokument) jest commitowany przed zbudowaniem pliku. Po zbudowaniu zespół czyta
`results/prereg.md`; tag `prereg` powstaje dopiero po akceptacji i wskazuje commit z plikiem.
Predykcje dla T mogą powstać wyłącznie po tym tagu.

## Risks / Trade-offs

- [Hipotezy wtórne mogą wyglądać na dobrane pod wynik] → są zapisane przed predykcjami, mają
  kierunek, test i korektę; plik mówi wprost, że pochodzą z eksploracji `S_main`.
- [Metoda główna prawdopodobnie przegra z trinuc na T] → oczekiwanie zapisane z góry (G2); to
  uczciwy wynik, nie porażka planu.
- [W1/W2 wymagają cech T dla odczytu bezwzględnego, których jeszcze nie ma] → ekstrakcja używa
  tylko okien T (bez etykiet) i należy do zmiany z predykcjami; parametry są już ustalone tutaj.
- [T może mieć mało wariantów jednej klasy] → CI z bootstrapu po genach z raportem pominiętych
  powtórzeń (§14.2); liczności raportowane zawsze; plan nie zmienia się zależnie od liczności.
- [Stałe C z mody może być gorsze niż wybór na całym `S_main`] → koszt przyjęty za pełną jawność
  parametrów przed predykcjami.
- [Ktoś zmieni plik po tagu] → odmowa nadpisania, sumy SHA-256, test, tag Git.
