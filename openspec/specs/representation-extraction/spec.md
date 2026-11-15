# representation-extraction Specification

## Purpose
Ekstrakcja reakcji modelu na mutację (TECHNICAL §10, §11.3, `extract.py`, `scripts/05_extract.py`): Δ ALT − REF ze wszystkich warstw z poolingiem `down`/`site`, kontrola przyczynowości na prawdziwych danych, zero-shot LLR i zapis cech z identyfikatorami dla `S_main` i `T` — wejście sondy warstw (H1, H2).

## Requirements

### Requirement: Reakcja modelu na mutację z każdej warstwy

Dla par okien (REF, ALT różniących się tylko na pozycji wariantu) system MUST liczyć
`Δ_l = H_l(ALT) − H_l(REF)` dla warstw l = 0…6 i zwracać dwa poolingi o kształcie `(N, 7, d_model)`:
`down` = średnia Δ z pozycji od wariantu do końca okna, `site` = Δ na pozycji wariantu
(TECHNICAL §10). Wiersze MUST być w kolejności wejścia. Para z ALT równym REF MUST dawać `ValueError`.

#### Scenario: Kształt

- **WHEN** wyekstrahowano N par z modelu o 6 blokach i `d_model = 256`
- **THEN** oba poolingi mają kształt `(N, 7, 256)`

#### Scenario: Zgodność z definicją

- **WHEN** porównano wynik z Δ policzonym ręcznie z pełnych stanów ukrytych modelu
- **THEN** `down` = średnia Δ z pozycji 256–511, `site` = Δ na pozycji 256 (tolerancja 1e-5, CPU)

#### Scenario: Niezależność od wielkości partii

- **WHEN** te same pary policzono partiami po 3 i po 32
- **THEN** wyniki są równe z tolerancją 1e-5 (CPU)

### Requirement: Kontrola przyczynowości na prawdziwych danych

System MUST mierzyć największe |Δ| na pozycjach przed wariantem we wszystkich warstwach i partiach,
zapisywać tę wartość w metadanych ekstrakcji, a przy wartości powyżej 1e-4 MUST przerwać ekstrakcję
z błędem.

#### Scenario: Model przyczynowy

- **WHEN** ekstrakcja dla poprawnego modelu
- **THEN** zapisane max |Δ| przed wariantem ≤ 1e-4

#### Scenario: Złamana przyczynowość

- **WHEN** model widzi przyszłe pozycje (np. maska uwagi wyłączona w teście)
- **THEN** ekstrakcja kończy się błędem

### Requirement: Zero-shot LLR

System MUST zwracać dla każdej pary `LLR_site` = log p(ALT) − log p(REF) z rozkładu przewidywanego
na pozycji wariantu z kontekstu przed nim, oraz `LLR_seq` = suma log-prawdopodobieństw kolejnych
liter okna ALT minus ta sama suma dla okna REF (TECHNICAL §11.3). Wartości MUST być surowymi LLR
(bez zmiany znaku).

#### Scenario: Zgodność z ręcznym wyliczeniem

- **WHEN** porównano LLR z wartościami policzonymi ręcznie z logitów modelu
- **THEN** są równe z tolerancją 1e-4 (CPU)

### Requirement: Wczytanie modelu z checkpointu

System MUST budować model z configu zapisanego w checkpoincie i MUST zgłosić błąd, gdy ten config
różni się od sekcji `model` bieżącego configu albo gdy checkpoint modelu wytrenowanego nie jest
ostatnim krokiem jego treningu.

#### Scenario: Wagi z checkpointu

- **WHEN** wczytano checkpoint modelu losowego (krok 0)
- **THEN** wagi są identyczne z zapisanymi

#### Scenario: Niepełny trening

- **WHEN** wskazano checkpoint `pre` z krokiem mniejszym niż `total_steps`
- **THEN** błąd

### Requirement: Zapis cech i metadanych

Skrypt MUST zapisać dla każdego modelu i zbioru (`S_main`, `T`): oba poolingi w float16, LLR,
identyfikatory wariantów w kolejności wierszy i `meta.json` (checkpoint, jego SHA-256 i krok,
git commit, max |Δ| przed wariantem, czas). Wartości niemieszczące się w float16 albo nieskończone
MUST dawać błąd. Skrypt MUST NOT czytać niczego z `data/sealed/`.

#### Scenario: Pliki gotowe dla sondy

- **WHEN** ekstrakcja zakończona
- **THEN** `07_probe.py --features <model> --pool down` wczytuje cechy bez błędu kolejności
