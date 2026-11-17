# Proposal: `docs-teoria` — strona z teorią projektu „od zera”

## Why

Na finale NAUKOLATEK jury będzie pytać każdego członka zespołu o to, co robi kod i dlaczego
(PLAN_REALIZACJI §1 p. 2). Teoria jest dziś rozproszona po TECHNICAL.md (pisanym dla wykonawcy), dzienniku
i specyfikacjach OpenSpec i zakłada wiedzę, której uczeń bez rozszerzonej biologii, statystyki i ML nie ma.
Pytania S_main są już rozstrzygnięte (E4), a przed prerejestracją (K3) i testem T zespół musi rozumieć,
co oznaczają AUC, CI, bootstrap po genach, H1/H2 i „wynik ujemny”. To dobry moment, żeby zebrać całą
teorię w jednym miejscu.

## What Changes

- Nowa strona `docs/teoria.html`: jeden samodzielny plik HTML (działa offline, bez CDN) z teorią
  potrzebną do zrozumienia i obrony projektu. Poziom wejścia to uczeń 11 klasy bez przygotowania
  („dwójkowicz”). Każdy rozdział zaczyna się od intuicji z życia codziennego i kończy akapitem
  „Jak to jest u nas”, który wskazuje plik/sekcję TECHNICAL i nasze liczby.
- Zakres (rozdziały, kolejność od podstaw do wyników):
  1. DNA, geny, białka, kod genetyczny; mutacja punktowa, missense; genom referencyjny GRCh38.
  2. Genetyka kliniczna: ClinVar, klasy B/LB/VUS/LP/P, gwiazdki, reklasyfikacja VUS.
  3. Prawdopodobieństwo i logarytmy: rozkład, log, bity, entropia, „ln 4” jako poziom zgadywania.
  4. Uczenie maszynowe: cechy i etykiety, trening/test, przeuczenie, walidacja krzyżowa, przeciek
     danych i podział po genach, regresja logistyczna, regularyzacja C, niezrównoważone klasy.
  5. Metryki: macierz pomyłek, dlaczego nie „trafność”, krzywa ROC i AUC, PR-AUC, macro-F1.
  6. Modele językowe: przewidywanie następnej litery, osadzenia, uwaga (attention), maska
     przyczynowa, warstwy, transformer/GPT, funkcja straty, optymalizacja (AdamW, rozgrzewka, cosinus).
  7. Nasza metoda: okna 512, Δ ALT−REF, pooling `down`/`site`, sondowanie (probing) warstw, model
     losowy jako kontrola, zero-shot LLR, baseline'y (trinukleotyd, k-mery, planka „gen”).
  8. Statystyka wnioskowania: średnia/SD, seedy, bootstrap (po genach), CI 95%, p, test permutacyjny,
     porównanie sparowane, wielokrotne testowanie (Holm, jednoczesne CI), progi praktycznej istotności.
  9. Uczciwość badania: hipotezy H1–H3, test czasowy T, plomba, prerejestracja, wynik ujemny.
  10. Nasze wyniki S_main i jak je czytać (F1, H1, H2, LLR < 0,5) + otwarte pytania (prior genu).
  11. Słowniczek PL (rozszerzenie TECHNICAL §19) i „pytania jury” z krótkimi odpowiedziami.
- Interaktywne mini-demonstracje (czysty JS, opcjonalne do zrozumienia): suwak progu → macierz
  pomyłek i punkt na krzywej ROC; „rzut kośćmi” bootstrapu; maska przyczynowa.
- Liczby wyników na stronie oznaczone atrybutem źródła; test sprawdza je z `results/` (żeby strona
  nie rozjechała się z wynikami po zmianach).
- **Bez** treści z `data/sealed/` i bez wyników T (jeszcze nie istnieją).

## Capabilities

### New Capabilities
- `theory-guide`: materiał teoretyczny projektu dla zespołu i jury — zakres rozdziałów, poziom
  wejścia, samodzielność pliku (offline), zgodność liczb z `results/` sprawdzana testem, zakaz treści
  zaplombowanych.

### Modified Capabilities
<!-- brak: strona nie zmienia zachowania kodu analizy -->

## Impact

- Nowe pliki: `docs/teoria.html`, `tests/test_docs_teoria.py`.
- Brak zmian w `src/`, `scripts/`, `configs/`, `results/`; brak nowych zależności (test używa
  `html.parser` ze standardowej biblioteki).
- Dokumentacja: odnośnik w README/CLAUDE.md („Polecenia” → nie; sekcja dokumentów), wpis w dzienniku.
- Opcjonalnie: publikacja strony jako prywatny Artifact do wygodnego czytania na telefonie (decyzja
  użytkownika; plik w repo pozostaje źródłem).
