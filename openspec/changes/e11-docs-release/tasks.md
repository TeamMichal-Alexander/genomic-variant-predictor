# Tasks: `e11-docs-release`

## 1. Plan

- [x] 1.1 Zacommitować plan (`proposal.md`, `design.md` D1–D7, spec) i wpis „PLAN — materiały końcowe” w `docs/dziennik.md` z decyzjami zespołu (bez `run_all.sh`; zniesienie zakazu wyników T na stronie; szkic zamiast sprawozdania); weryfikacja: commit planu przed zmianą `docs/teoria.html`

## 2. Test strony i specyfikacja `theory-guide`

- [ ] 2.1 `tests/test_docs_teoria.py`: źródła z `results/timetest/` dozwolone (poza `rehearsal_eval/`), nowy test kompletu hipotez i werdyktów względem `metrics.json` i `prereg.json`, test istnienia tagów wymienionych na stronie; weryfikacja: testy jednostkowe funkcji sprawdzających na katalogu tymczasowym (liczba niezgodna → błąd ze źródłem, źródło z próby → błąd)
- [ ] 2.2 `openspec/changes/docs-teoria/specs/theory-guide/spec.md`: wymaganie „Brak wyników testu czasowego” zastąpione wymaganiem o wynikach ze źródeł, z datą i odwołaniem do tej zmiany; w `docs-teoria/tasks.md` zadanie 7.1 rozszerzone o nowe rozdziały; weryfikacja: `openspec validate docs-teoria --strict`

## 3. Strona teorii

- [ ] 3.1 Rozdział „Dalsze eksperymenty na S_main” (E4–E7, dlaczego trinuc wygrywa, dlaczego model losowy > 0,5) z plakietkami statusu i liczbami z `data-src`; weryfikacja: testy strony zielone (kolejność rozdziałów, układ rozdziału, zgodność liczb)
- [ ] 3.2 Rozdział „Test czasowy na T” (hipotezy, metody, analizy wrażliwości, mutageneza opisowo, wykresy F3 i zbiorczy F6 osadzone w pliku); weryfikacja: wszystkie hipotezy z werdyktami, liczby zgodne z `metrics.json` i `summary.json`, brak zasobów zewnętrznych, rozmiar strony ≤ ok. 1 MB
- [ ] 3.3 „Uczciwość badania” (oś czasu z tagami, aneks, zasada po odsłonięciu), nowe pytania jury, słowniczek; aktualizacja rozdziału „Nasze wyniki na S_main” o odsyłacze do nowych rozdziałów; weryfikacja: testy słowniczka, pytań jury i tagów zielone

## 4. README i porządki

- [ ] 4.1 `README.md`: pełny potok 00–11 (wejście, wyjście, czas, sprzęt), co da się powtórzyć, stan plomby i tagi, mapa wyników, odstępstwa; test `tests/test_report.py::test_readme_lists_all_scripts`; weryfikacja: test zielony
- [ ] 4.2 Dopiski z datą w `PLAN_REALIZACJI.md` (stan faktyczny, odstępstwa) i TECHNICAL §16, §18 (T7, brak `run_all.sh`); weryfikacja: `git diff` pokazuje wyłącznie dopiski

## 5. Materiały do sprawozdania

- [ ] 5.1 `src/wyrocznia/report.py` + `scripts/12_report_tables.py` → `docs/sprawozdanie_tabele.md`; weryfikacja: testy — ponowna generacja identyczna z plikiem, każda hipoteza z prerejestracji w tabeli, format liczb polski
- [ ] 5.2 `docs/sprawozdanie_szkic.md` (nagłówek „SZKIC”, rozdziały z D5, odwołania do tabel, puste miejsca na wkład zespołu); weryfikacja: test obecności nagłówka szkicu, rozdziału o ograniczeniach i o użyciu AI

## 6. Wydanie

- [ ] 6.1 Wpis w `docs/dziennik.md` (co zrobiono, lista odstępstw i rzeczy niezrobionych), „Stan projektu”, tabela modułów, lista testów i polecenia w CLAUDE.md; `pytest -q` całego projektu zielone; commit; weryfikacja: `git status` czysty
- [ ] 6.2 Po akceptacji zespołu: tag `v1.0` (adnotowany) na commicie z materiałami; weryfikacja: `git tag` pokazuje `v1.0`

## Workflow follow-up

- Wypchnięcie commitów i taga `v1.0` — na prośbę zespołu.
- Dla człowieka: przegląd `docs/teoria.html` w przeglądarce (zadanie 7.1 w `docs-teoria`), kontrola na czystym komputerze, sprawozdanie według regulaminu konkursu.
- `/opsx:archive` dla `docs-teoria` i `e11-docs-release` na prośbę użytkownika.
