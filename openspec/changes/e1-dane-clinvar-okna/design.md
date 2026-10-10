## Context

Po etapie E0 mamy na dysku genom zakodowany do 23 tablic `uint8` (`data/genome/<chrom>.npy`,
czytane przez `mmap`) oraz dwa zweryfikowane wydania ClinVar: `clinvar_20230107.vcf.gz`
(1 577 987 rekordów) i `clinvar_20261004.vcf.gz` (4 588 517 rekordów). Istnieją `utils.py`
(config, `meta.json`, SHA-256) i `genome.py` (kodowanie liter, `base_at`, `load_chrom`, `count_n`).

Ograniczenia, które kształtują projekt tego etapu:

- **Zakaz bibliotek kompilowanych** (TECHNICAL §2): parser VCF piszemy sami, bez `pysam`/`cyvcf2`.
- **Rozmiar wejścia**: 4,6 mln rekordów × 6 pól INFO to przy naiwnym `DataFrame` kilkadziesiąt GB
  obiektów Pythona. Pamięć jest realnym ograniczeniem, nie teoretycznym.
- **Plomba** (§13): etykiety 2026 wolno zapisać tylko z `02_build_variants.py`, a słowo `sealed`
  nie może pojawić się w żadnym innym pliku w `src/` i `scripts/` — pilnuje tego istniejący
  `tests/test_sealed_access.py`.
- **Zero magicznych liczb** (§18): okno, indeks wariantu, próg gwiazdek, liczba foldów i ziarna
  pochodzą z `configs/default.yaml`.
- **K1 (15.10)**: ≥ ~95% wariantów zgodnych z genomem, znane liczności klas.

## Goals / Non-Goals

**Goals:**

- Powtarzalna droga od dwóch plików `.vcf.gz` do `S_main`, `T` i okien DNA, z jawnym lejkiem
  odrzuceń na każdym kroku.
- Plomba, której nie da się naruszyć przez nieuwagę: etykiety 2026 w jednym pliku, pod jedną
  ścieżką, z sumą kontrolną w manifeście i testem pilnującym dostępu.
- Bardzo gęste testy: każdy filtr F1–F10 ma własny przypadek na ręcznie napisanym VCF.
- Raport jakości i próbka 100 wariantów, które pozwalają zespołowi domknąć K1 bez grzebania
  w kodzie.

**Non-Goals:**

- Model, trening, ekstrakcja reprezentacji (E2) — E1 kończy się na oknach `uint8`.
- Analizy wrażliwości z §13.6 (podział wariantowy, `stars ≥ 2`) — wykonujemy je w E6.
- Odpieczętowanie etykiet 2026 i jakakolwiek ewaluacja na `T` (E5).
- Nadanie taga `data-v1` — to decyzja człowieka, wymagająca ręcznej kontroli 100 wariantów.

## Decisions

### 1. Dwie ścieżki przetwarzania o dowodzonej równoważności

TECHNICAL §6.1 opisuje `parse_clinvar_vcf(path) -> DataFrame`, a §6.2 filtry działające na tej
tabeli. Dla 4,6 mln rekordów taki przebieg nie wchodzi w grę pamięciowo. Zamiast wybierać między
zgodnością ze specyfikacją a wykonalnością, implementujemy **oba** warianty:

- `parse_clinvar_vcf(path, max_records=None)` → `DataFrame` — dokładnie jak w §6.1; używana
  w testach i do ręcznej eksploracji małych plików;
- `apply_filters(df, genome, cfg)` → `(DataFrame, Funnel)` — filtry F1–F10 na tabeli, czytelne
  i testowalne osobno;
- `parse_and_filter(path, genome, cfg)` → `(DataFrame, Funnel)` — ścieżka produkcyjna: filtry
  F1–F7 (wszystkie są predykatami jednego wiersza) stosowane **w trakcie** czytania pliku,
  dopiero potem F8–F10 na tym, co zostało.

Filtry F1–F7 są lokalne wierszowo, więc kolejność i liczniki lejka wychodzą identyczne niezależnie
od tego, czy stosujemy je strumieniowo, czy na gotowej tabeli. Tę równoważność sprawdza test
(`test_both_paths_agree`), więc nie jest to obietnica w komentarzu, a sprawdzane zachowanie.
Odstępstwo od §6.1 wpisujemy do `docs/dziennik.md`, zgodnie z zasadą nadrzędną TECHNICAL.

*Rozważane alternatywy:* (a) tylko ścieżka tabelaryczna z `chunksize` — wymagałaby i tak
sklejania lejków i byłaby wolniejsza; (b) tylko ścieżka strumieniowa — rozjechałaby się ze
specyfikacją i utrudniła testowanie filtrów w izolacji.

### 2. Lejek jako obiekt, nie luźne liczniki

`Funnel` jest cienką klasą z listą kroków `(nazwa, pozostało, odrzucono, uwagi)`. Daje trzy
rzeczy naraz: kolejność kroków wymuszoną konstrukcją, zapis do CSV jednym wywołaniem i możliwość
porównania dwóch lejków w testach. Osobne liczniki w zmiennych lokalnych rozjechałyby się przy
pierwszej zmianie kolejności filtrów.

Dla F3 trzymamy dodatkowo osobny licznik „brak pola ORIGIN”, bo §6.2 wprost tego wymaga — brak
pochodzenia to inna sytuacja niż pochodzenie somatyczne i chcemy wiedzieć, ile jest każdego.

### 3. Filtr F8/F9 w jednym przejściu po genomie, chromosom po chromosomie

Zgodność REF (F8) i sprawdzenie okna (F9) wymagają genomu. Zamiast otwierać `mmap` dla każdego
wariantu, grupujemy warianty po chromosomie i dla każdego chromosomu raz wczytujemy tablicę,
a potem działamy wektorowo: `genome[chrom][pos - 1] == code(ref)` dla całej grupy. Kontrolę N
w oknie liczymy jako sumę po wycinkach — dla kilkuset tysięcy wariantów to sekundy, a nie minuty.

### 4. Plomba: jeden zapis, jedna suma, jeden test

`02_build_variants.py` jest jedynym miejscem, które zna ścieżkę `data/sealed/`. Moduł
`clinvar.py` **nie zawiera** tego słowa i nie wie o istnieniu etykiet 2026 jako czegoś
szczególnego — dostaje je jako zwykłą tabelę wariantów 2026. Dzięki temu test
`test_sealed_access.py` ma realną siłę: żaden przyszły moduł nie „odziedziczy” dostępu.

Skrypt wypisuje wyłącznie łączną liczność `T`. Raport QC również podaje tylko tę liczbę —
rozkład klas w `T` jest informacją z przyszłości i nie wolno jej pokazać przed E5.

### 5. Foldy: StratifiedGroupKFold z grupami po genach

Warianty z jednego genu nie są niezależne (ten sam kontekst sekwencyjny, często ta sama choroba),
więc podział losowy po wariantach zawyżałby wynik. `StratifiedGroupKFold` trzyma gen w jednym
foldzie i jednocześnie pilnuje proporcji klas. Parametry (`n_folds = 5`, `fold_seed = 0`)
pochodzą z configu. Rozłączność genową foldów sprawdza `test_leakage.py`.

### 6. Okna: osobny moduł z funkcją sprawdzającą, nie tylko wycinającą

`windows.py` udostępnia `window_bounds()` (liczy `start`/`end` z configu), `window_is_valid()`
(mieści się w chromosomie i bez N — to jest treść F9) oraz `extract_windows()` (buduje tablicę
N×512). Rozdzielenie „sprawdź” od „wytnij” pozwala użyć tej samej logiki w filtrze F9 i w skrypcie
03 — bez duplikowania reguły w dwóch miejscach, co jest klasycznym źródłem cichego rozjechania się.

Litery ALT zapisujemy jako osobną tablicę `(N,)`, a pełne okno ALT składamy w locie: różni się
od REF jednym bajtem, więc zapisywanie go podwajałoby miejsce bez żadnego zysku.

### 7. Skrypty 02 i 03 rozdzielone

Budowa zbiorów (02) jest droga i zawiera plombę; wycinanie okien (03) jest tanie i powtarzalne.
Rozdzielenie pozwala przeliczyć okna bez ponownego dotykania plomby — a każde dotknięcie plomby
to ryzyko.

## Risks / Trade-offs

- **Zbiór `T` wyjdzie za mały (< ~300 wariantów)** → plan przewiduje wcześniejsze wydanie
  archiwalne; po E0 to zmiana jednej linii w configu (`data.clinvar_archive_year`) plus wpis
  w dzienniku **przed** ewaluacją. Skrypt wypisuje ostrzeżenie, gdy `T` jest mniejsze od progu.
- **`S_main` < 30% `S_all`** po wykluczeniu genów `T` → ostrzeżenie w skrypcie i w raporcie;
  wariant bez wykluczenia genów liczymy osobno jako analizę wrażliwości (§13.6), nigdy jako wynik
  główny.
- **Nowe słownictwo ClinVar** w wydaniu 2026 (np. nowe wartości `CLNREVSTAT`) → nieznane wartości
  dają 0 gwiazdek **i ostrzeżenie z treścią wartości**, więc cicha utrata danych jest wykluczona;
  liczbę takich przypadków raportujemy.
- **Pamięć przy wydaniu 2026** → ścieżka strumieniowa trzyma w pamięci tylko rekordy, które
  przeszły F1–F7 (oczekiwane setki tysięcy, nie miliony).
- **Odstępstwo od §6.1** (dwie ścieżki zamiast jednej) → udokumentowane w dzienniku i pokryte
  testem równoważności; specyfikacja pozostaje prawdą o zachowaniu, kod dodaje tylko drogę szybszą.
- **Niezgodności REF poniżej progu K1** → raport liczy ten odsetek wprost i mówi, czy warunek
  ≥ 95% jest spełniony, więc decyzja go/no-go nie wymaga ręcznych obliczeń.

## Migration Plan

E1 tworzy nowe pliki i nie zmienia niczego, co już działa. Kolejność wdrożenia:

1. `clinvar.py` + `tests/test_clinvar.py` — parser, normalizacja, gwiazdki, filtry F1–F10,
   równoważność ścieżek. Sprawdzenie: `pytest -q`.
2. `windows.py` + `tests/test_windows.py` — granice okna, poprawność REF/ALT, krawędzie, N.
3. `scripts/02_build_variants.py` — zbiory, foldy, plomba, lejki, raport QC, próbka 100.
4. `scripts/03_build_windows.py` — `windows_*.npy`, `alt_*.npy`.
5. `tests/test_leakage.py` — audyt przecieku na prawdziwych danych.
6. Uruchomienie na pełnych wydaniach, uzupełnienie raportu, wpis do dziennika i migawki.

Wycofanie: usunięcie `data/processed/`, `data/sealed/` i wygenerowanych plików w `results/qc/`
przywraca stan po E0 — żaden plik z E0 nie jest nadpisywany poza polem `sealed_labels_sha256`
w `MANIFEST.json`.

## Open Questions

- Liczności `S_all`, `S_main` i `T` są nieznane z góry — wpisujemy je do dziennika po pierwszym
  pełnym przebiegu. Dopiero wtedy wiadomo, czy uruchamiamy plan awaryjny dla `T`.
- Tag `data-v1` zostaje do nadania człowiekowi: wymaga ręcznej kontroli 100 wariantów
  (K1), której kod nie może wykonać za zespół.
