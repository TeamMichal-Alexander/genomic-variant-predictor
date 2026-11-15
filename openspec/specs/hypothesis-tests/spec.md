# hypothesis-tests Specification

## Purpose
Testy hipotez na `S_main` wg planu analizy D1–D6 (TECHNICAL §14.3–14.4, `analysis.py`, `scripts/07b_layers_s.py`): wspólna macierz AUC z bootstrapu po genach, H1 (pre vs rand, krzywa po warstwach z jednoczesnym CI, kontrola L0, podsumowania (i)/(ii)), H2 z korektą Holma, zero-shot LLR, reguła wyboru warstwy do prereg i etykiety efektu wg progów D5.

## Requirements

### Requirement: Wspólne próby dla wszystkich porównań

Wszystkie porównania H1, H2 i LLR MUST być liczone na tych samych powtórzeniach bootstrapu po genach
(to samo ziarno `stats.boot_seed`, ta sama liczba `stats.n_boot`), tak aby każda Δ w raporcie była
różnicą AUC z tych samych prób.

#### Scenario: Spójność Δ

- **WHEN** raport zawiera AUC metod A i B oraz Δ(A − B)
- **THEN** Δ w każdym powtórzeniu = AUC_A − AUC_B z tego samego powtórzenia

### Requirement: H1 — agregacja seedów

Dla danej warstwy i poolingu system MUST zwracać Δ = średnia po k [AUC(pre_k) − AUC(rand_k)] z CI 95%
i p (§14.3), a obok: Δ_k każdej pary z CI, średnią ± SD (ddof = 1) z Δ_k, informację, czy wszystkie
Δ_k > 0, SE bootstrapu i SD seedów. Gdy SD seedów > SE bootstrapu, system MUST oznaczyć to flagą i
podać CI rozszerzony o wariancję seedów.

#### Scenario: Identyczne modele

- **WHEN** wyniki `pre_k` i `rand_k` są identyczne dla każdego k
- **THEN** Δ = 0, CI = [0, 0], p = 1

#### Scenario: Rozrzut seedów

- **WHEN** Δ_k mają SD większe niż SE bootstrapu
- **THEN** wynik ma flagę i CI rozszerzony szerszy niż zwykły

### Requirement: H1 — krzywa po warstwach z jednoczesnym CI

System MUST zwracać Δ_l (agregacja seedów) dla warstw 1–6 poolingu `down` z jednoczesnym CI 95%
(statystyka maksimum po warstwach) i skorygowanymi p, oraz osobno Δ_0 jako kontrolę ujemną z flagą,
gdy |Δ_0| ≥ 0,01. MUST też zwracać podsumowanie (i): Δ na warstwie wybranej regułą prereg, oraz (ii):
max_l średniego AUC `pre` − max_l średniego AUC `rand`, z maksimum liczonym w każdym powtórzeniu.

#### Scenario: Jednoczesny CI szerszy niż pojedynczy

- **WHEN** policzono CI dla 6 warstw
- **THEN** jednoczesny CI każdej warstwy zawiera jej pojedynczy CI percentylowy (z dokładnością do
  przybliżenia normalnego) i jest od niego nie węższy

#### Scenario: Ta sama najwyższa wartość na różnych warstwach

- **WHEN** `pre` i `rand` mają równe maksimum AUC na różnych warstwach (dane syntetyczne)
- **THEN** podsumowanie (ii) ma CI zawierające 0

### Requirement: Reguła wyboru warstwy

System MUST wybierać warstwę jako najwcześniejszą warstwę, której średnie AUC 3 seedów jest nie
mniejsze niż maksimum minus 0,005, oraz C jako modę C z foldów i seedów tej warstwy (remis → mniejsze).
Ta sama reguła MUST być stosowana do `pre` (kandydat do prereg) i `rand` (komparator).

#### Scenario: Prawie remis

- **WHEN** średnie AUC warstw = [0,55; 0,60; 0,603; 0,601; …]
- **THEN** wybrana warstwa = 1

### Requirement: H2

Dla każdego seeda `pre` system MUST porównać wybraną warstwę z warstwą 0 (sparowany bootstrap) i
zwrócić, czy CI > 0 dla wszystkich trzech; wtórnie MUST porównać średnie AUC `pre` na wybranej
warstwie z baseline'em trinukleotydowym. Oba p MUST mieć korektę Holma. System MUST zgłosić flagę,
gdy |średnie AUC pre na L0 − średnie AUC rand na L0| ≥ 0,01.

#### Scenario: Korekta Holma

- **WHEN** p główne = 0,01, p wtórne = 0,03
- **THEN** skorygowane p = 0,02 i 0,03

### Requirement: Zero-shot LLR

System MUST zwracać AUC z CI dla wyniku −LLR_site i −LLR_seq każdego z 6 modeli oraz średnią ± SD po
seedach dla `pre` i `rand`.

#### Scenario: Znak

- **WHEN** LLR jest niższe dla P niż dla B (syntetycznie)
- **THEN** AUC wyniku −LLR > 0,5

### Requirement: Klasyfikacja wyników wg progów planu

Każdy test H1/H2 MUST mieć etykietę wg planu (D5): „praktycznie istotne” (Δ ≥ 0,02 i dolna granica
CI > 0), „istotne, ale małe” (CI > 0, Δ < 0,02), „≈” (CI w całości w (−0,02; 0,02)),
„nierozstrzygnięte” (pozostałe przypadki albo seedy niezgodne co do znaku). Kierunek ujemny
(CI < 0) MUST być opisany symetrycznie: „praktycznie istotne (ujemne)”, „istotne, ale małe (ujemne)”
(doprecyzowanie przy implementacji 2026-11-15 — plan D5 opisywał tylko kierunek dodatni).

#### Scenario: Etykiety

- **WHEN** (Δ, CI) = (0,03; [0,01; 0,05]), (0,01; [0,002; 0,018]), (0,001; [−0,01; 0,012]),
  (0,0; [−0,03; 0,03])
- **THEN** etykiety: „praktycznie istotne”, „istotne, ale małe”, „≈”, „nierozstrzygnięte”
