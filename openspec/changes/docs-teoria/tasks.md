# Tasks: `docs-teoria`

## 1. Szkielet strony i test

- [x] 1.1 Napisać `tests/test_docs_teoria.py`: 12 rozdziałów o stałych id (D5) w kolejności i w spisie treści; bloki `intuicja`/`u-nas` w rozdziałach 1–10 (`u-nas` z odwołaniem do TECHNICAL, `src/` albo `results/`); brak zasobów `http(s)` w `script src`/`link stylesheet`/`img src`/`url(`; weryfikacja: test uruchomiony na pustym szkielecie najpierw czerwony, potem zielony
- [x] 1.2 W tym samym teście: sprawdzanie liczb `data-src` (JSON przez klucze z kropkami, CSV z filtrem, zaokrąglenie wg `data-digits`, przecinek → kropka) i zakaz źródeł `results/timetest/`; weryfikacja: testy jednostkowe na syntetycznym fragmencie HTML (zgodna liczba przechodzi, zmieniona → błąd z nazwą źródła, źródło `results/timetest/` → błąd)
- [x] 1.3 Utworzyć `docs/teoria.html`: szkielet z tokenami kolorów (jasny/ciemny), typografią, spisem treści (przyklejony / rozwijany), pustymi sekcjami 12 rozdziałów z blokami `intuicja` i `u-nas`; weryfikacja: `pytest -q tests/test_docs_teoria.py` zielony, strona otwiera się offline w przeglądarce

## 2. Podstawy (rozdziały 1–3)

- [x] 2.1 Rozdział `dna`: DNA, litery A/C/G/T, nici i odwrotny komplement, gen → kodony → aminokwasy → białko, SNV, missense, GRCh38, współrzędne 1-based vs 0-based; rysunek SVG „litera → kodon → aminokwas”; weryfikacja: test struktury zielony, każdy termin z §19 tego rozdziału ma definicję lub link do słowniczka
- [x] 2.2 Rozdział `klinika`: ClinVar, klasy B/LB/VUS/LP/P, gwiazdki, germline, VariationID, reklasyfikacja (po co przewidywać los VUS); „u nas” → TECHNICAL §4, §6; weryfikacja jak w 2.1
- [x] 2.3 Rozdział `prawdopodobienstwo`: prawdopodobieństwo, rozkład, logarytm (dlaczego log z iloczynu robi sumę), bity, entropia, dlaczego ln 4 ≈ 1,386 to „zgadywanie”, nasze 1,154 ≈ 1,67 bita/nt (liczby z `checkpoints/README.md` jako ilustracja bez `data-src` albo z `results/`, jeśli tam są); weryfikacja: test zielony, przykłady liczbowe przeliczone ręcznie w komentarzu

## 3. Uczenie maszynowe i metryki (rozdziały 4–5)

- [x] 3.1 Rozdział `ml`: cechy/etykiety, trening/test, przeuczenie, walidacja krzyżowa, przeciek danych i podział po genach (rysunek), regresja logistyczna i sigmoida z przykładem, regularyzacja C, niezrównoważone klasy i `class_weight`, OOF; „u nas” → §12, `probe.py`; weryfikacja: test zielony
- [x] 3.2 Rozdział `metryki`: macierz pomyłek, dlaczego trafność myli przy 5,6:1, czułość/swoistość, ROC i AUC jako „P wyżej niż B”, PR-AUC, macro-F1, balanced accuracy; demonstracja 1 (suwak progu, D6) z opisem statycznym; weryfikacja: test zielony, demonstracja działa w przeglądarce, z wyłączonym JS widoczny opis

## 4. Model i metoda (rozdziały 6–7)

- [x] 4.1 Rozdział `model-jezykowy`: przewidywanie następnej litery, osadzenia, uwaga, maska przyczynowa (demonstracja 3), strumień rezydualny, warstwy, GPT, strata i softmax z przykładem, AdamW, rozgrzewka + cosinus, akumulacja gradientu, seedy; „u nas” → §8–9, `model.py`; weryfikacja: test zielony, demonstracja z opisem statycznym
- [x] 4.2 Rozdział `metoda`: okno 512 i wariant na 256, REF/ALT, Δ ALT−REF, pooling `down`/`site`, warstwy 0–6 (L0 = 12 wektorów), sondowanie, model losowy jako kontrola, zero-shot LLR (znak −LLR ustalony z góry), baseline'y trinuc/k-mery, planka „gen”; schemat potoku 00 → 09 jako SVG; weryfikacja: test zielony

## 5. Wnioskowanie i uczciwość (rozdziały 8–9)

- [x] 5.1 Rozdział `statystyka`: średnia, SD, SE, seedy; bootstrap i dlaczego po genach (demonstracja 2); CI 95%; p i test permutacyjny; porównanie sparowane; wielokrotne testowanie (Holm, jednoczesne CI); progi praktycznej istotności D5 i etykiety; weryfikacja: test zielony, demonstracja z opisem statycznym
- [x] 5.2 Rozdział `uczciwosc`: hipotezy H1–H3, test czasowy T, plomba (opis procedury, bez danych), prerejestracja, plan analizy przed wynikami (commit `4339faf`), dlaczego wynik ujemny jest wynikiem; weryfikacja: test zielony, test źródeł bez `results/timetest/`

## 6. Wyniki, słowniczek, pytania jury (rozdziały 10–12)

- [x] 6.1 Rozdział `wyniki`: tabela AUC po warstwach i F1 jako inline SVG, H1 (Δ, CI, etykieta), H2, pre vs trinuc, LLR < 0,5, kandydat prereg; wszystkie liczby z `data-src` do `results/probe/h1_h2.json` / `summary.csv`; otwarte pytanie „prior genu” jako pytanie do zespołu; weryfikacja: test liczb zielony, celowa zmiana jednej liczby na stronie daje czerwony test
- [x] 6.2 Rozdział `slowniczek`: wszystkie terminy TECHNICAL §19 + nowe (AUC, CI, seed, warstwa, osadzenie, uwaga, prior genu…), definicja 1–2 zdania + link do rozdziału; test pokrycia §19 (czyta tabelę z TECHNICAL.md); weryfikacja: test zielony
- [x] 6.3 Rozdział `pytania`: ≥ 15 pytań jury z odpowiedziami 2–5 zdań i linkiem do rozdziału; test liczby pytań i linków; weryfikacja: test zielony

## 7. Integracja

- [ ] 7.1 (rozszerzone 2026-11-24, `e11-docs-release`: obejmuje także nowe rozdziały 11 „Dalsze eksperymenty na S_main” i 12 „Test czasowy na T”, osadzone wykresy F3 i F6 oraz nowe pytania jury) Przegląd całości: kolejność wprowadzania pojęć (żaden termin przed definicją), czas czytania przy rozdziałach, wygląd w jasnym/ciemnym motywie i na szerokości telefonu; weryfikacja: ręczny przegląd w przeglądarce + `pytest -q` całego projektu zielony
- [x] 7.2 Odnośnik do `docs/teoria.html` w README.md i w CLAUDE.md (tabela modułów / dokumenty), wpis w `docs/dziennik.md`; weryfikacja: linki prowadzą do istniejącego pliku

## Workflow follow-up

- Przegląd merytoryczny strony przez członka zespołu przed archiwizacją (zasada: każdy merge przegląda druga osoba).
- Ewentualna publikacja jako prywatny Artifact (pytanie otwarte w design.md).
- `/opsx:archive docs-teoria` i commit na prośbę użytkownika.
