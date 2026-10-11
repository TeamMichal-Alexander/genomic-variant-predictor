# Audyt wzrokowy próby K1: 10 wariantów

Data kontroli: 2026-10-11  
Źródło: renderowane strony NCBI ClinVar, otwarte pod linkami z `manual_check_100.csv`  
Zakres: gen, konsekwencja molekularna, klasyfikacja germline i lokalizacja GRCh38.

| Variation ID | Oczekiwany gen | GRCh38 / REF>ALT | Widok ClinVar | Konsekwencja | Klasyfikacja germline | Wynik |
|---:|---|---|---|---|---|---|
| 103355 | NLRC3 | chr16:3563450 C>T | NLRC3 | missense | Benign | zgodne |
| 66094 | FBXL4 | chr6:98875423 T>C | FBXL4 | missense | Likely pathogenic | zgodne |
| 781358 | ELP2 | chr18:36159822 T>C | ELP2 | missense | Benign/Likely benign | zgodne |
| 1098725 | ANKLE2 | chr12:132730124 C>T | ANKLE2 | missense | Benign | zgodne |
| 224872 | TGFB2 | chr1:218436119 C>T | TGFB2 | missense | Pathogenic/Likely pathogenic | zgodne |
| 1164523 | OPLAH | chr8:144059941 C>T | OPLAH | missense | Benign | zgodne |
| 944812 | SLC12A3 | chr16:56885363 C>T | SLC12A3 | missense | Pathogenic | zgodne |
| 707756 | PGAP1 | chr2:196841356 T>C | PGAP1 | missense | Benign/Likely benign | zgodne |
| 1534567 | SLC9A3R1 | chr17:74762108 C>T | NHERF1 | missense | Likely benign | zgodne; zmiana symbolu genu |
| 773370 | KRTAP6-3 | chr21:30592588 G>T | KRTAP6-3 | brak na bieżącej stronie | Benign | zgodne z wyjątkiem adnotacji; VCF 2023 ma `missense_variant` |

## Wniosek

Nie znaleziono rozbieżności genu, allelu ani pozycji GRCh38. Dziewięć stron bieżącego
ClinVar pokazuje `missense`; dla `773370` bieżąca strona nie ma adnotacji molekularnej,
ale archiwalny VCF 2023, z którego pochodzi etykieta, zawiera `MC=...missense_variant`.
Przypadek `1534567` to zmiana symbolu `SLC9A3R1` → `NHERF1`, nie zmiana genu biologicznego.

To jest niezależny, wzrokowy spot-check 10 rekordów, a nie twierdzenie, że cała setka
została sprawdzona ręcznie. Pełna tabela wyników API pozostaje w `manual_check_100.csv`.