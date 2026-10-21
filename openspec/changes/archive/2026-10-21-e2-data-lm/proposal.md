## Why

`model.py` jest gotowy, ale nie ma czym go karmić: pretraining (`04_train_lm.py`, §9) potrzebuje
źródła okien genomu losowanych w locie oraz stałego zbioru walidacyjnego. Jesteśmy ok. 5 dni za
planem, K2 minął, a trening to ścieżka krytyczna (≈ 11 h / model). Sampler musi więc powstać
teraz, osobno i z testami. Błąd w nim byłby cichy: złe przesunięcie celu, odwrotny komplement
zrobiony po podziale na wejście i cel albo przeciekające N popsułyby wszystkie trzy modele, a
wyszłoby to dopiero na krzywej uczenia po nocy treningu.

## What Changes

- **Nowy moduł `src/wyrocznia/data_lm.py`** wg TECHNICAL §9.1:
  - losowanie chromosomu z prawdopodobieństwem ∝ długość (lista `data.chroms`: 1–22, X), potem
    jednostajny start; okno **513** liter → wejście `[:512]`, cel `[1:513]`;
  - odrzucanie okien z N (losowanie od nowa: chromosom i start);
  - augmentacja: z p = `train.rc_prob` (0,5) **odwrotny komplement całego okna 513 przed
    podziałem** na wejście i cel;
  - własny `np.random.Generator(seed)`, bez workerów (`num_workers = 0`), zapis i odtwarzanie
    stanu RNG (potrzebne do wznawiania z §9.4);
  - stały zbiór walidacyjny: `train.val_windows` (2000) okien z `train.val_seed` (12345), bez
    augmentacji, niezależny od ziarna treningu.
- **Nowy plik `tests/test_data_lm.py`** na sztucznym genomie (bez `data/`): przesunięcie celu,
  brak N, zgodność z genomem lub jego odwrotnym komplementem, proporcje chromosomów i augmentacji,
  powtarzalność dla ziarna, zbiór walidacyjny, zapis i odtworzenie stanu.
- **Pomiar na prawdziwym genomie** (bez zapisu do repo): czas losowania partii i odsetek odrzuceń
  przez N, wpisane do dziennika. Potrzebne do decyzji 8 000 czy 16 000 kroków.

**Poza zakresem:** `04_train_lm.py`, pętla treningowa, akumulacja gradientu i ewentualny klucz
`micro_batch` (osobna zmiana, wymaga decyzji zespołu). Żadnych zmian hiperparametrów ani
`configs/default.yaml`, bo wszystkie potrzebne klucze (`rc_prob`, `val_windows`, `val_seed`,
`window`, `chroms`) już tam są.

## Capabilities

### New Capabilities

- `lm-data-sampling`: losowanie okien treningowych z genomu (rozkład chromosomów, odrzucanie N,
  augmentacja odwrotnym komplementem, przesunięcie celu), powtarzalność i stan RNG, stały zbiór
  walidacyjny oraz testy tych gwarancji.

### Modified Capabilities

(brak; `dna-gpt-model` już zapisuje, że model nie przesuwa celu, a ta zmiana to tylko spełnia)

## Impact

- **Nowy kod:** `src/wyrocznia/data_lm.py`, `tests/test_data_lm.py`.
- **Używa:** `genome.load_genome` (mmap), `genome.reverse_complement`; config bez zmian.
- **Konsumenci:** `04_train_lm.py` (partie treningowe i walidacyjne, stan RNG w checkpoincie),
  `test_train_resume.py` (§17, przyszły; wymaga odtwarzalnego stanu samplera).
- **Zależności:** brak nowych (numpy, torch).
- **Dane:** tylko odczyt `data/genome/*.npy`; nie dotyka `data/processed`, plomby ani `data-v1`.
