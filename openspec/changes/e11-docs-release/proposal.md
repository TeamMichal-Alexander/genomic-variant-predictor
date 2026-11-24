## Why

Eksperymenty są zakończone (K4: test czasowy policzony, mutageneza i wykresy F1–F6 gotowe), ale
materiały dla zespołu i jury zatrzymały się na etapie `S_main`:

- `docs/teoria.html` kończy się na „Nasze wyniki na S_main” — nie ma w niej sond łączonych,
  dostrajania, odczytu bezwzględnego, prerejestracji z aneksem, wyników testu czasowego ani
  mutagenezy;
- test strony **zabrania** liczb z `results/timetest/` (wymaganie „Brak wyników testu czasowego”
  w `docs-teoria`: „dopóki zespół tego nie zleci osobną zmianą po tagu”) — ta zmiana jest takim
  zleceniem, po tagu `predictions-sealed` i po odsłonięciu etykiet;
- `README.md` opisuje potok tylko do wczesnych etapów; brak procedury dla skryptów 05–11;
- nie ma żadnego zebranego materiału do sprawozdania konkursowego ani taga `v1.0`.

**Decyzje zespołu (2026-11-24):** nie robimy `scripts/run_all.sh` — procedurę uruchomienia opisuje
README (odstępstwo od `PLAN_REALIZACJI.md` i TECHNICAL §18, zapisane jawnie); sprawozdanie,
poster i prezentacja pozostają pracą zespołu — tu powstaje tylko szkic i tabele.

Regulaminu konkursu NAUKOLATEK nie ma w repozytorium, więc format sprawozdania (objętość, układ,
terminy) jest nieznany. Szkic jest materiałem roboczym, nie dokumentem do złożenia.

## What Changes

- **`docs/teoria.html`**: nowe rozdziały „Dalsze eksperymenty na S_main” (sondy łączone,
  dostrajanie, odczyt bezwzględny, dlaczego trinuc wygrywa, dlaczego model losowy > 0,5) i „Test
  czasowy na T” (hipotezy, werdykty, tabela metod, F3, analizy wrażliwości, mutageneza opisowo);
  rozszerzony rozdział „Uczciwość badania” (oś czasu z tagami); nowe pytania jury; słowniczek.
- **Test strony**: zakaz źródeł `results/timetest/` zastąpiony wymogiem odwrotnym — każda liczba
  o T musi mieć `data-src` wskazujące plik wyników i zgadzać się z nim; strona nadal nie zawiera
  etykiet pojedynczych wariantów T. Wymaganie w `docs-teoria` zmienione jawnie.
- **`README.md`**: pełna procedura uruchomienia (skrypty 00–11 w kolejności, czasy, co wymaga
  GPU/MPS), zasady plomby po odsłonięciu, tagi, mapa wyników (tabele T1–T7, wykresy F1–F6).
- **Materiały do sprawozdania**: `scripts/12_report_tables.py` → `docs/sprawozdanie_tabele.md`
  (tabele liczbowe generowane z `results/`, sprawdzane testem) oraz `docs/sprawozdanie_szkic.md`
  (szkic: pytanie, dane, metoda, wyniki, ograniczenia, użycie AI — z wyraźnym oznaczeniem
  „SZKIC, do przepisania przez zespół”).
- **Porządki**: dopiski z datą w `PLAN_REALIZACJI.md` (faktyczne daty K1–K4, odstępstwa)
  i TECHNICAL §16/§18 (T7, brak `run_all.sh`).
- **Tag `v1.0`** po akceptacji zespołu, z listą znanych odstępstw w dzienniku.

**Poza zakresem:** `scripts/run_all.sh`; sprawozdanie końcowe, poster, prezentacja; kontrola na
„czystym” komputerze i przegląd strony w przeglądarce (zadania dla człowieka); nowe eksperymenty;
zmiana wyników, prerejestracji lub predykcji.

## Capabilities

### New Capabilities

- `project-release`: materiały końcowe projektu — wyniki testu czasowego na stronie teorii ze
  sprawdzalnymi źródłami, procedura uruchomienia w README, tabele do sprawozdania generowane
  z wyników, warunki taga wydania.

### Modified Capabilities

Brak w `openspec/specs/`. Specyfikacja strony (`theory-guide`) istnieje tylko w aktywnej zmianie
`docs-teoria`; jej wymaganie „Brak wyników testu czasowego” zostaje tam zmienione w ramach zadań
tej zmiany (design D2).

## Impact

- Zmienione: `docs/teoria.html`, `tests/test_docs_teoria.py`, `README.md`, `PLAN_REALIZACJI.md`,
  `TECHNICAL.md` (dopiski), `openspec/changes/docs-teoria/specs/theory-guide/spec.md`
  i `tasks.md`, `docs/dziennik.md`, `CLAUDE.md`.
- Nowe: `scripts/12_report_tables.py`, `src/wyrocznia/report.py`, `tests/test_report.py`,
  `docs/sprawozdanie_tabele.md`, `docs/sprawozdanie_szkic.md`.
- Tylko odczyt wyników; żadnych obliczeń na modelach, żadnego dostępu do etykiet T.
- Tag `v1.0` lokalnie; wypchnięcie na prośbę zespołu.
