# Design: `docs-teoria`

## Context

Motywacja i zakres: `proposal.md`; wymagania: `specs/theory-guide/spec.md`. Istniejące źródła treści:
TECHNICAL.md (§1–19, pisany dla wykonawcy, ze słowniczkiem §19), `docs/dziennik.md` (plan analizy D1–D6,
wyniki E4), specyfikacje OpenSpec. Wyniki liczbowe S_main są w `results/probe/h1_h2.json` (H1, H2, LLR,
baseline'y, reguła warstwy) i `results/probe/summary.csv`. Konwencja projektu: dokumentacja po polsku.
Strona musi dać się otworzyć na laptopie na konkursie bez internetu.

## Goals / Non-Goals

**Goals:**
- Jeden plik HTML, który członek zespołu przeczyta od początku do końca w ~2–3 h i po którym obroni każdy
  krok potoku przed jury.
- „Drabina” trudności: w każdym rozdziale ten sam rytm intuicja → pojęcie → (ewentualnie) wzór →
  „Jak to jest u nas”.
- Liczby z wyników nie mogą się rozjechać z `results/` bez czerwonego testu.

**Non-Goals:**
- Nie zastępuje TECHNICAL.md (spec wykonawczy) ani sprawozdania końcowego.
- Bez wyników testu czasowego T (wymaganie „Brak wyników testu czasowego”).
- Bez generatora stron (Jinja, Markdown → HTML, bundler): strona pisana ręcznie.
- Bez wersji rosyjskiej/angielskiej w tej zmianie.

## Decisions

### D1. Język: polski
Zespół i jury są polskojęzyczne, a terminy na stronie muszą się zgadzać z TECHNICAL, kodem i
sprawozdaniem. Angielskie terminy fachowe w nawiasie przy pierwszym użyciu (np. „pole pod krzywą
(AUC)”), bo jury i literatura ich używają. Alternatywa: wersja rosyjska dla prowadzącego sesje.
Odrzucona w tej zmianie; jeśli potrzebna, osobna zmiana z tym samym testem liczb.

### D2. Format: jeden samodzielny plik `docs/teoria.html`
CSS i JS wbudowane w plik, czcionki systemowe, rysunki jako inline SVG. Działa offline, otwiera się
podwójnym kliknięciem, diff w Git jest czytelny.
Alternatywy:
- Markdown: brak demonstracji i rysunków z kontrolą skali; odrzucone.
- Zestaw stron / MkDocs: nowa zależność (zasada 5) i build; odrzucone.
- Notebook: wymaga Pythona do czytania; odrzucone.

### D3. Ciemny i jasny motyw, czytanie na telefonie
Kolory jako zmienne CSS z wariantem `prefers-color-scheme: dark`. Jedna kolumna ~70 znaków,
spis treści przyklejony z boku na szerokim ekranie, rozwijany na wąskim.

### D4. Liczby z wyników: znaczniki + test
Każda liczba z `results/` to `<span data-src="results/probe/h1_h2.json#h2.layer" data-digits="3">0,558</span>`.
Ścieżka po `#` to klucze JSON rozdzielone kropkami; dla CSV forma `plik.csv#kolumna?filtr=wartość`.
Test `tests/test_docs_teoria.py` parsuje stronę `html.parser`, czyta źródło, zaokrągla i porównuje
(przecinek dziesiętny → kropka).
Alternatywa: strona generowana skryptem z `results/` (zawsze zgodna). Odrzucona: dodaje skrypt i
szablon do utrzymania, a liczb jest ~30. Test daje tę samą gwarancję przy prostszym pliku.

### D5. Struktura rozdziału w HTML
`<section id="…" class="rozdzial">` → pierwszy blok `<div class="intuicja">`, ostatni
`<div class="u-nas">` z odnośnikiem/ścieżką. Stałe identyfikatory: `dna`, `klinika`, `prawdopodobienstwo`,
`ml`, `metryki`, `model-jezykowy`, `metoda`, `statystyka`, `uczciwosc`, `wyniki`, `slowniczek`,
`pytania`. Test sprawdza je wprost (wymaganie „Zakres rozdziałów”).

### D6. Demonstracje: małe, w czystym JS, z opisem statycznym
Trzy demonstracje na danych syntetycznych, nie na danych projektu (bez dostępu do `data/`):
1. Suwak progu na 20 wymyślonych wariantach → macierz pomyłek, czułość/swoistość, punkt na ROC.
2. Bootstrap: 10 „genów” z kulkami B/P, przycisk „losuj ze zwracaniem” → histogram AUC i CI.
3. Maska przyczynowa: siatka 8×8, najechanie na pozycję podświetla, co model „widzi”.
Każda ma obok rysunek i zdanie opisu z przykładowymi wartościami (działa bez JS).

### D7. Kolejność i „drabina” treści
Biologia → klinika → prawdopodobieństwo → ML → metryki → model językowy → metoda → statystyka →
uczciwość → wyniki. Uzasadnienie: każde pojęcie jest użyte dopiero po wprowadzeniu (np. AUC przed
H1, logarytm przed stratą i LLR, przeciek danych przed podziałem po genach). Wzory tylko tam, gdzie
pojawiają się w kodzie (sigmoida, log-strata, softmax, LLR, AUC jako prawdopodobieństwo), zawsze z
przykładem liczbowym.

### D8. Rozdział „Wyniki” uczciwie i z kontekstem
Pokazuje F1 (przerysowany jako inline SVG z liczb oznaczonych źródłem), H1 „istotne, ale małe”,
pre < trinuc, LLR < 0,5 i co to znaczy. Otwarte pytanie o prior genu (z eksploracji przed prereg)
jest opisane jako pytanie do zespołu, bez liczb z T.

## Risks / Trade-offs

- [Strona długa, nikt jej nie przeczyta] → spis treści, czas czytania przy każdym rozdziale, ramki
  „Najważniejsze w 1 zdaniu”; pytania jury jako szybka powtórka.
- [Uproszczenia stają się nieprawdą (np. „gen = przepis na białko”)] → przy uproszczeniach ramka
  „W rzeczywistości…”; przegląd merytoryczny przez osobę z zespołu przed archiwizacją.
- [Liczby się zdezaktualizują po prereg/T] → test D4; nowe wyniki wymagają świadomej aktualizacji.
- [Ręcznie przerysowany F1 różni się od `results/figures/F1_layers.png`] → punkty F1 też są oznaczonymi
  liczbami, więc obejmuje je test.
- [Treść T przedostanie się na stronę] → wymaganie i test źródeł; strona nie czyta niczego z `data/`.

## Migration Plan

Nowe pliki, brak migracji. Wycofanie = usunięcie `docs/teoria.html` i testu.

## Open Questions

- Czy publikować stronę dodatkowo jako prywatny Artifact (czytanie na telefonie)? Decyzja przy
  zakończeniu; plik w repo pozostaje źródłem.
