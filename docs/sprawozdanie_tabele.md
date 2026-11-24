# Tabele do sprawozdania

Plik generowany przez `scripts/12_report_tables.py` z plików w `results/` — **nie edytować ręcznie**.
Test `tests/test_report.py` sprawdza, że ponowna generacja daje ten sam plik.
Źródła: `results/probe/h1_h2.json`, `results/probe/combined/combined.json`, `results/finetune/finetune.json`, `results/probe/stage0/stage0.json`, `results/probe/abs/abs.json`, `results/prereg.json`, `results/prereg_addendum.json`, `results/timetest/metrics.json`, `results/mutagenesis/summary.json`.

## 1. Zbiory

| Zbiór | Warianty | Geny | Łagodne (B) | Chorobotwórcze (P) |
|---|---|---|---|---|
| S_main (etykiety z 2023) | 36 893 | 6 478 | 31 292 | 5 601 |
| T (VUS z 2023, etykiety z 2026) | 7 303 | 1 134 | 5 153 | 2 150 |

Lejek filtrów: `results/tables/T1_data.csv`; raport jakości danych: `results/qc/data_report.md`.

## 2. Wyniki na S_main (walidacja krzyżowa po genach)

### 2.1 Metoda główna i proste cechy

| Metoda | AUC [CI 95%] |
|---|---|
| sonda Δ `down`, model po pretrainingu, warstwa 2 | 0,558 |
| sonda Δ `down`, model losowy, najlepsza warstwa | 0,541 |
| trinukleotyd | 0,582 [0,573; 0,593] |
| k-mery | 0,584 [0,572; 0,596] |

H1 na S_main (pre − rand, warstwa z reguły): +0,017 [+0,010; +0,024]. Metoda główna − trinukleotyd: −0,025 [−0,038; −0,012].

### 2.2 Eksperymenty eksploracyjne (plan po obejrzeniu wyników S_main)

| Eksperyment | Wynik | Porównanie | Różnica [CI 95%] |
|---|---|---|---|
| sondy łączone: trinukleotyd + pre | 0,610 | − trinukleotyd | +0,027 [+0,021; +0,034] |
| sondy łączone: trinukleotyd + pre | 0,610 | − (trinukleotyd + rand) | +0,009 [+0,006; +0,013] |
| dostrajanie (1 ziarno): pre | 0,568 | − dostrojony rand | +0,034 [+0,023; +0,045] |
| więcej pozycji i druga nić (najlepsza próba) | 0,564 | − sonda Δ `down` | +0,006 [+0,000; +0,012] |
| odczyt bezwzględny A3: pre | 0,606 | − trinukleotyd | +0,023 [+0,012; +0,033] |
| odczyt bezwzględny A3: pre | 0,606 | − A3 rand | +0,030 [+0,021; +0,040] |

Status: eksploracyjne. Na T sprawdzono W1–W3 (tabela 3).

## 3. Test czasowy na T — hipotezy z prerejestracji

Poziom istotności 0,05; hipotezy wtórne z korektą Holma po całej rodzinie.

| Id | Rola | Hipoteza | Wynik [CI 95%] | p | p po korekcie | Werdykt |
|---|---|---|---|---|---|---|
| H3 | potwierdzająca | AUC metody głównej na T > 0,5 | AUC 0,545 [0,528; 0,566] | 0,0001 | — | potwierdzona |
| H1-T | potwierdzająca | metoda główna > model losowy na tej samej warstwie | Δ +0,007 [−0,008; +0,023] | 0,386 | — | niepotwierdzona |
| W1 | wtórna | odczyt bezwzględny A3(pre) > trinuc | Δ +0,004 [−0,015; +0,023] | 0,678 | 1,000 | niepotwierdzona |
| W2 | wtórna | odczyt bezwzględny A3(pre) > A3(rand) | Δ +0,024 [+0,010; +0,039] | < 0,001 | 0,004 | potwierdzona |
| W3 | wtórna | trinuc + pre > trinuc + rand | Δ +0,008 [+0,002; +0,013] | 0,006 | 0,018 | potwierdzona |
| W4 | wtórna | AUC wyniku −LLR seq na T < 0,5 (znak z §11.3 bez zmian) | AUC 0,526 [0,508; 0,544] | 1,000 | 1,000 | niepotwierdzona |

## 4. Test czasowy na T — metody

| Id | Metoda | AUC [CI 95%] | AUC ziaren (średnia ± SD) | PR-AUC | macro-F1 |
|---|---|---|---|---|---|
| `main` | sonda Δ down, pre_s0..s2 (średnia wyników 3 sond) | 0,545 [0,528; 0,566] | 0,543 ± 0,003 | 0,310 | 0,505 |
| `rand_same` | sonda Δ down, rand_s0..s2, ta sama warstwa | 0,538 [0,516; 0,563] | 0,538 ± 0,004 | 0,315 | 0,494 |
| `rand_own` | sonda Δ down, rand_s0..s2, własna najlepsza warstwa | 0,543 [0,520; 0,568] | 0,543 ± 0,004 | 0,320 | 0,496 |
| `trinuc` | baseline_trinuc | 0,594 [0,579; 0,610] | — | 0,377 | 0,533 |
| `kmer` | baseline_kmer | 0,565 [0,546; 0,589] | — | 0,343 | 0,535 |
| `llr` | zero-shot −LLR seq, pre_s0..s2 (średnia), bez sondy | 0,526 [0,508; 0,544] | 0,525 ± 0,002 | 0,313 | — |
| `comb_pre` | trinuc + pre Δ down (zestaw C) | 0,603 [0,588; 0,619] | 0,603 ± 0,001 | 0,369 | 0,546 |
| `comb_rand` | trinuc + rand Δ down (zestaw B) | 0,596 [0,581; 0,611] | 0,596 ± 0,001 | 0,374 | 0,536 |
| `abs_pre` | odczyt bezwzględny A3, pre_s0..s2 | 0,598 [0,581; 0,614] | 0,595 ± 0,003 | 0,371 | 0,544 |
| `abs_rand` | odczyt bezwzględny A3, rand_s0..s2 | 0,574 [0,557; 0,591] | 0,569 ± 0,004 | 0,348 | 0,526 |
| `abs_tri_pre` | trinuc + A3, pre_s0..s2 | 0,622 [0,607; 0,637] | 0,621 ± 0,001 | 0,400 | 0,556 |

Macierz pomyłek metody głównej (wiersze: prawda B, P; kolumny: decyzja B, P): [[2 741, 2 412], [1 023, 1 127]].

## 5. Analizy opisowe i analizy wrażliwości (bez reguły decyzyjnej)

### 5.1 Porównania opisowe

| Porównanie | ΔAUC [CI 95%] | Etykieta efektu |
|---|---|---|
| `main` − `rand_same` | +0,007 [−0,008; +0,023] | nierozstrzygnięte |
| `main` − `trinuc` | −0,049 [−0,072; −0,023] | praktycznie istotne (ujemne) |
| `main` − `kmer` | −0,020 [−0,045; +0,007] | nierozstrzygnięte |
| `main` − `llr` | +0,020 [−0,010; +0,052] | nierozstrzygnięte |
| `main` − `rand_own` | +0,002 [−0,014; +0,019] | ≈ |
| `abs_tri_pre` − `trinuc` | +0,028 [+0,014; +0,043] | praktycznie istotne |

### 5.2 AUC wewnątrz grup

| Metoda | wewnątrz genów | wewnątrz klas trinukleotydu |
|---|---|---|
| `main` | 0,536 | 0,554 |
| `rand_same` | 0,522 | 0,541 |
| `rand_own` | 0,510 | 0,536 |
| `trinuc` | 0,608 | 0,500 |
| `kmer` | 0,553 | 0,555 |
| `llr` | 0,515 | 0,449 |
| `comb_pre` | 0,610 | 0,557 |
| `comb_rand` | 0,600 | 0,535 |
| `abs_pre` | 0,590 | 0,577 |
| `abs_rand` | 0,569 | 0,558 |
| `abs_tri_pre` | 0,621 | 0,582 |

Geny z obiema klasami: 303; klasy trinukleotydu z obiema klasami: 187.

### 5.3 Analizy wrażliwości

| Analiza | AUC [CI 95%] |
|---|---|
| gwiazdki ≥ 2 (1 931 wariantów): `main` | 0,549 [0,513; 0,584] |
| gwiazdki ≥ 2 (1 931 wariantów): `trinuc` | 0,602 [0,576; 0,630] |
| gwiazdki ≥ 2 (1 931 wariantów): `abs_pre` | 0,606 [0,578; 0,637] |
| gwiazdki ≥ 2 (1 931 wariantów): `abs_tri_pre` | 0,632 [0,608; 0,658] |
| pooling `site`: `sens_site_pre` | 0,553 [0,533; 0,577] |
| pooling `site`: `sens_site_rand` | 0,534 [0,512; 0,557] |
| podział wariantowy: `sens_varsplit_main` | 0,569 [0,550; 0,589] |
| podział wariantowy: `sens_varsplit_rand_same` | 0,555 [0,533; 0,578] |
| podział wariantowy: `sens_varsplit_trinuc` | 0,629 [0,612; 0,645] |
| podział wariantowy: `sens_varsplit_kmer` | 0,632 [0,613; 0,654] |

## 6. Mutageneza in silico (opisowo)

| Wielkość | model po pretrainingu | model losowy |
|---|---|---|
| SD wyników sondy na T | 0,0761 | 0,0473 |
| średnia |Δ wyniku| | 0,0066 | 0,0011 |
| największa |Δ| | 0,0873 | 0,0047 |
| średnia z największej |Δ| na wariant | 0,0475 | 0,0030 |
| to samo w jednostkach SD | 0,62 | 0,06 |
| blisko wariantu (≤ 5 nt) | 0,0261 | 0,0018 |
| daleko (> 25 nt) | 0,0058 | 0,0015 |
| lewa strona | 0,0100 | 0,0015 |
| prawa strona | 0,0103 | 0,0018 |

20 wariantów T wybranych regułą zapisaną przed losowaniem; zamiany w zakresie ±50 pozycji. analiza opisowa — bez reguły decyzyjnej, bez testów (design M5).

## 7. Kolejność zdarzeń (tagi Git)

| Tag | Co zamraża |
|---|---|
| `data-v1` | zbiory S_main i T, okna; etykiety T pod plombą |
| `prereg` | plan oceny na T: metoda główna, komparatory, hipotezy |
| `prereg-a1` | aneks: parametry analiz wrażliwości, kontrole; bez hipotez |
| `predictions-sealed` | predykcje dla T, przed odsłonięciem etykiet |

Kod ewaluacji został wypchnięty między `prereg-a1` a `predictions-sealed`; etykiety T otwarto raz, po ostatnim z tych tagów.
