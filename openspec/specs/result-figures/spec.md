# result-figures Specification

## Purpose
Wykresy i tabele wyników (TECHNICAL §16, `plots.py`): F1 „AUC vs warstwa” dla `pre`/`rand` z baseline'ami i tabela T2 ze wszystkimi uruchomieniami sondy.

## Requirements

### Requirement: Wykres F1 „AUC vs warstwa”

System MUST tworzyć wykres AUC w funkcji warstwy (0–6) z dwoma panelami (`down` — główny, `site` —
oznaczony jako eksploracyjny): dla `pre` i `rand` średnia 3 seedów z pasmem 95% CI i punktami
pojedynczych seedów, poziome linie baseline'ów (trinukleotyd, k-mery, „liczba wariantów genu”, 0,5),
opisy po polsku i liczność (warianty, geny) w podpisie. MUST zapisywać PNG 300 dpi i PDF.

#### Scenario: Pliki

- **WHEN** wykres wygenerowano z danych syntetycznych
- **THEN** istnieją `F1_layers.png` i `F1_layers.pdf`, a PNG ma rozdzielczość 300 dpi

### Requirement: Tabela T2

System MUST zapisywać `results/tables/T2_probe.csv`: wiersz na (źródło cech, pooling, warstwa) z AUC,
CI, PR-AUC, macro-F1, licznościami, C w foldach i flagą krawędzi siatki, posortowany po źródle,
poolingu i warstwie.

#### Scenario: Komplet wierszy

- **WHEN** wykonano wszystkie sondy
- **THEN** T2 ma 6 × 7 × 2 + 2 = 86 wierszy
