# lm-data-sampling Specification

## Purpose
Losowanie okien genomu do pretrainingu (TECHNICAL §9.1, `data_lm.py`): okno 513 liter z przesunięciem celu, odrzucanie N, augmentacja odwrotnym komplementem przed podziałem, rozkład chromosomów ∝ długość, powtarzalność i stan generatora do wznawiania oraz stały zbiór walidacyjny wspólny dla wszystkich seedów.

## Requirements
### Requirement: Okno 513 liter z przesunięciem celu

`LMSampler.batch(n)` MUST zwracać parę tensorów `(x, y)` typu `int64` o kształcie `(n, window)`
na CPU, gdzie dla każdego okna `w` długości `window + 1` zachodzi `x = w[:-1]` i `y = w[1:]`.

#### Scenario: Kształt i typ

- **WHEN** wywołano `batch(8)` dla `window = 512`
- **THEN** `x.shape == y.shape == (8, 512)`, `dtype == torch.int64`, urządzenie CPU

#### Scenario: Cel przesunięty o jeden

- **WHEN** wywołano `batch(n)`
- **THEN** `y[:, :-1] == x[:, 1:]` dla każdego okna, także dla okien poddanych augmentacji

### Requirement: Okna pochodzą z genomu

Każde okno MUST być dokładnym wycinkiem `genome[chrom][start : start + window + 1]` dla pewnego
chromosomu z przekazanego genomu, albo odwrotnym komplementem takiego wycinka.

#### Scenario: Zgodność z genomem

- **WHEN** pobrano partię razem z metadanymi `(chrom, start, rc)`
- **THEN** sklejone `x[i] + y[i, -1]` równa się wycinkowi genomu (dla `rc = False`) albo jego
  `reverse_complement` (dla `rc = True`)

### Requirement: Brak liter N

Sampler MUST odrzucać każde okno zawierające N i losować od nowa zarówno chromosom, jak i start.
Po przekroczeniu limitu kolejnych odrzuceń MUST zgłosić `RuntimeError`, a nie zawiesić się.

#### Scenario: Genom z blokami N

- **WHEN** genom zawiera bloki N, a pobrano wiele partii
- **THEN** żadna wartość w `x` ani `y` nie równa się 4

#### Scenario: Genom z samych N

- **WHEN** każdy chromosom składa się wyłącznie z N
- **THEN** `batch(1)` zgłasza `RuntimeError` z czytelnym komunikatem

### Requirement: Rozkład chromosomów proporcjonalny do długości

Chromosom MUST być losowany z prawdopodobieństwem proporcjonalnym do długości jego tablicy,
a start jednostajnie z `[0, L − window − 1]`, tak by okno zawsze mieściło się w chromosomie.

#### Scenario: Chromosomy różnej długości

- **WHEN** genom bez N ma chromosomy o długościach w proporcji 1 : 2 : 4, a pobrano ≥ 10 000 okien
- **THEN** udział okien z każdego chromosomu mieści się w tolerancji testu wokół 1/7, 2/7, 4/7

#### Scenario: Okno przy końcu chromosomu

- **WHEN** chromosom ma długość dokładnie `window + 1`
- **THEN** każde okno z niego ma `start == 0` i nie wychodzi poza tablicę

### Requirement: Augmentacja odwrotnym komplementem przed podziałem

Z prawdopodobieństwem `rc_prob` sampler MUST zastąpić całe okno `window + 1` jego odwrotnym
komplementem **przed** podziałem na `x` i `y`. Wartości `rc_prob` 0 i 1 MUST dawać odpowiednio
zero i wyłącznie okna odwrócone.

#### Scenario: Odsetek okien odwróconych

- **WHEN** `rc_prob = 0.5` i pobrano ≥ 10 000 okien
- **THEN** odsetek okien z `rc = True` mieści się w tolerancji testu wokół 0,5

#### Scenario: Wartości skrajne

- **WHEN** `rc_prob = 0.0` (odpowiednio `1.0`)
- **THEN** żadne okno nie jest odwrócone (odpowiednio: każde jest)

### Requirement: Powtarzalność i stan generatora

Wszystkie losowania samplera MUST pochodzić z jednego `np.random.Generator` utworzonego z `seed`.
Ten sam seed MUST dawać identyczne partie, a `load_state_dict(state_dict())` MUST odtwarzać
dalszy ciąg sekwencji dokładnie.

#### Scenario: Ten sam seed

- **WHEN** dwa samplery z tym samym seedem pobierają kolejno te same rozmiary partii
- **THEN** wszystkie partie są identyczne (`torch.equal`)

#### Scenario: Różne seedy

- **WHEN** samplery mają seedy 0 i 1
- **THEN** ich pierwsze partie się różnią

#### Scenario: Wznowienie ze stanu

- **WHEN** sampler A pobiera partie p1, p2, p3, a sampler B (inny seed) po `load_state_dict`
  stanu A zapisanego po p1 pobiera dwie partie
- **THEN** partie B są identyczne z p2 i p3

### Requirement: Stały zbiór walidacyjny

`make_val_set(genome, n, seed)` MUST zwracać `n` okien `(x, y)` wylosowanych tym samym
mechanizmem, ale **bez augmentacji** i z generatora niezależnego od ziarna treningu.
`val_set_from_config` MUST brać `n = train.val_windows` i `seed = train.val_seed`.

#### Scenario: Niezależność od ziarna treningu

- **WHEN** zbiór walidacyjny zbudowano dwa razy dla tego samego genomu i configu (np. przed
  przebiegami `pre_s0` i `pre_s1`)
- **THEN** oba zbiory są identyczne

#### Scenario: Bez odwrotnego komplementu

- **WHEN** zbudowano zbiór walidacyjny z metadanymi
- **THEN** żadne okno nie ma `rc = True`, a każde jest dosłownym wycinkiem genomu

### Requirement: Parametry wyłącznie z configu

`LMSampler.from_config(cfg, genome, seed)` MUST brać `window` z `data.window`, `rc_prob`
z `train.rc_prob` i ograniczać genom do chromosomów z `data.chroms`.

#### Scenario: Chromosom spoza listy

- **WHEN** przekazany genom zawiera dodatkowo chromosom `Y`, nieobecny w `data.chroms`
- **THEN** żadne okno nie pochodzi z `Y`

### Requirement: Testy w tests/test_data_lm.py

Projekt MUST mieć `tests/test_data_lm.py` pokrywający każdy wymóg tej specyfikacji na sztucznym
genomie z losowych liter ACGT (ustalone ziarno), bez plików z `data/`. Genom testowy MUST NOT
być wzorcem okresowym `ACGT…`, bo ten jest własnym odwrotnym komplementem i nie pozwala
sprawdzić augmentacji.

#### Scenario: Czysty klon

- **WHEN** `pytest -q tests/test_data_lm.py` uruchomiono bez katalogu `data/`
- **THEN** wszystkie testy przechodzą, żaden nie jest pomijany z powodu braku danych
