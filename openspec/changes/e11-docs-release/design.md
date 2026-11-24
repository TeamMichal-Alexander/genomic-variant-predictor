## Context

Motywacja: `proposal.md` — Why. Stan wyjściowy:

- `docs/teoria.html`: jedna samodzielna strona (bez zasobów zewnętrznych), 12 rozdziałów,
  29 liczb z `data-src` (plik#klucz) sprawdzanych przez `tests/test_docs_teoria.py`; test pilnuje
  też kolejności rozdziałów i spisu treści, układu rozdziału (intuicja na początku, powiązanie
  z projektem na końcu), słowniczka i pytań jury oraz **zabrania** źródeł `results/timetest/`.
- Specyfikacja strony (`theory-guide`) jest tylko w aktywnej zmianie `docs-teoria` (16/17; zostało
  zadanie 7.1 — ręczny przegląd w przeglądarce).
- Wyniki do opisania: `results/probe/combined/combined.json`, `results/finetune/`,
  `results/probe/stage0/stage0.json`, `results/probe/abs/abs.json`, `results/prereg.json`,
  `results/prereg_addendum.json`, `results/timetest/metrics.json`,
  `results/mutagenesis/summary.json`; tabele T1–T7, wykresy F1–F6.
- Tagi: `data-v1`, `prereg`, `prereg-a1`, `predictions-sealed`.
- `README.md` (114 linii): instalacja, dane, wczesny potok, plomba.

## Goals / Non-Goals

**Goals:**

- Strona, z której zespół nauczy się całej historii projektu i odpowie jury — także na pytania
  o wyniki niepotwierdzone.
- Każda liczba o wynikach sprawdzana automatycznie względem plików w `results/`.
- Gotowe tabele i szkic, od których zespół zaczyna pisać sprawozdanie.

**Non-Goals:**

- Sprawozdanie końcowe, poster, prezentacja; `run_all.sh`; nowe obliczenia; upiększanie wyników.

## Decisions

### D1. Uczciwa narracja zamiast „sukcesu”

Układ treści o wynikach, ten sam na stronie i w szkicu:
1. pytanie i plan zapisany z góry;
2. `S_main`: metoda główna działa słabo (0,558) i przegrywa z trinuc (0,582);
3. eksploracja „dlaczego” (Δ odejmuje kontekst) → odczyt bezwzględny — **eksploracyjne**;
4. prerejestracja: metoda główna bez zmian, nowy odczyt jako hipoteza wtórna;
5. T: H3 potwierdzona (0,546), H1-T niepotwierdzona, W2 i W3 potwierdzone, W1 i W4 nie;
6. co z tego wynika i czego nie wolno twierdzić.
Wyniki niepotwierdzone mają to samo miejsce i ten sam krój co potwierdzone. Zakazane sformułowania:
„model przewiduje patogenność”, „przegoniliśmy baseline” bez kwalifikacji.

### D2. Zniesienie zakazu wyników T na stronie

W `tests/test_docs_teoria.py` stała zakazu i testy z nią związane zostają zastąpione:
źródła z `results/timetest/` są dozwolone; nowy test wymaga, by strona zawierała wszystkie
identyfikatory hipotez z `results/prereg.json` z werdyktami równymi `metrics.json`. Zakaz zostaje
dla `results/timetest/rehearsal_eval/` (to próba na `S_main`, nie wynik) i dla etykiet wariantów.
W `openspec/changes/docs-teoria/specs/theory-guide/spec.md` wymaganie „Brak wyników testu
czasowego” zostaje zastąpione wymaganiem „Wyniki testu czasowego ze źródeł” (ta sama treść co
w specyfikacji `project-release`), z adnotacją o dacie i tej zmianie.

### D3. Zmiany na stronie

- Nowy rozdział „Dalsze eksperymenty na S_main” po „Nasze wyniki na S_main”: sondy łączone (E4),
  dostrajanie (E5), etap 0 (E6), odczyt bezwzględny (E7), „dlaczego trinuc wygrywa”, „dlaczego
  model losowy ma AUC > 0,5”. Każdy wynik z plakietką statusu „eksploracyjne”.
- Nowy rozdział „Test czasowy na T”: czym jest reklasyfikacja VUS; tabela hipotez (H3, H1-T,
  W1–W4: wynik, CI, p, werdykt); tabela metod; analizy wrażliwości; mutageneza jako obserwacja
  opisowa; wykresy F3 i zbiorczy F6 osadzone jako dane w pliku (strona pozostaje samodzielna).
- „Uczciwość badania”: oś czasu z tagami i datami; aneks; zasada postępowania po odsłonięciu.
- „Pytania jury”: m.in. „dlaczego metoda główna przegrała z trinuc”, „H1 na `S_main` tak, na T
  nie”, „po co hipoteza wtórna, skoro się nie potwierdziła”, „dlaczego model losowy > 0,5”,
  „co zrobiło AI, a co zespół”, „czy to ma zastosowanie kliniczne” (nie).
- Słowniczek: reklasyfikacja, hipoteza potwierdzająca / wtórna, korekta Holma, zespół seedów,
  analiza opisowa, aneks.
- Rozdziały zachowują układ wymagany testem (intuicja → treść → powiązanie z projektem).
- Wykresy osadzane jako PNG w `data:` URI w zmniejszonej rozdzielczości; rozmiar strony rośnie —
  dopuszczalne do ok. 1 MB.

### D4. README

Sekcje: instalacja i dane (bez zmian), **pełny potok** — tabela skrypt → wejście → wyjście → czas
→ sprzęt dla 00–11; **co da się powtórzyć**: wszystko do predykcji; ewaluacja wymaga pliku etykiet,
którego nie ma w repozytorium; **stan plomby**: etykiety odsłonięte 2026-11-24, tagi i ich
znaczenie; **mapa wyników**: T1–T7, F1–F6, `prereg`, aneks; **odstępstwa**: brak `run_all.sh`.
Test: każdy skrypt `scripts/NN*.py|sh` jest wymieniony w README.

### D5. Tabele i szkic sprawozdania

- `src/wyrocznia/report.py` + `scripts/12_report_tables.py`: czyta pliki z `results/` i pisze
  `docs/sprawozdanie_tabele.md` — dane (liczności), wyniki `S_main`, hipotezy na T, metody na T,
  analizy wrażliwości, mutageneza, oś czasu tagów. Format liczb polski; wynik deterministyczny
  (bez dat uruchomienia). Test: ponowna generacja = plik w repozytorium.
- `docs/sprawozdanie_szkic.md`: pisany ręcznie, nagłówek „SZKIC — materiał roboczy; format
  konkursu nieznany (brak regulaminu w repozytorium); do przepisania przez zespół”. Rozdziały:
  pytanie, dane, model, metoda oceny, wyniki, ograniczenia, użycie narzędzi AI, co dalej, podział
  pracy (puste miejsce dla zespołu). Liczby tylko przez odwołania do tabel albo z podaniem pliku.

### D6. Porządki w dokumentach

`PLAN_REALIZACJI.md`: dopisek „Stan faktyczny” — daty K1–K4, lista odstępstw (przesunięcie
harmonogramu, eksperymenty E4–E7, brak `run_all.sh`, brak kontroli na czystym komputerze).
`TECHNICAL.md`: dopiski z datą w §16 (tabela testu czasowego = T7; komplet F1–F6) i §18 (brak
`run_all.sh`, procedura w README). Treść planu i specyfikacji poza dopiskami bez zmian.

### D7. Tag `v1.0`

Warunki: `pytest -q` zielone; strona, README, tabele i szkic zacommitowane; wpis w dzienniku
z listą odstępstw i rzeczy niezrobionych (przegląd strony w przeglądarce, kontrola na czystym
komputerze, sprawozdanie); **akceptacja zespołu**. Tag adnotowany, lokalnie; wypchnięcie osobno.

## Risks / Trade-offs

- [Strona może brzmieć jak sukces albo jak porażka] → układ D1; pytania jury o wyniki
  niepotwierdzone z gotowymi, rzeczowymi odpowiedziami.
- [Dużo nowej treści bez przeglądu człowieka] → zadanie 7.1 z `docs-teoria` pozostaje otwarte
  i obejmuje nowe rozdziały; `v1.0` zapisuje to jako rzecz niezrobioną, jeśli nie nastąpi wcześniej.
- [Szkic sprawozdania może zostać złożony bez przepisania] → nagłówek „SZKIC”, puste miejsca na
  wkład zespołu, brak dopasowania do formatu konkursu.
- [Brak `run_all.sh` wbrew planowi] → decyzja zespołu zapisana w README, planie i dzienniku;
  procedura krok po kroku w README.
- [Osadzone wykresy powiększają stronę] → zmniejszona rozdzielczość, limit ok. 1 MB.
