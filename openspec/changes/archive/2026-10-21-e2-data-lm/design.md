## Context

Genom leży w `data/genome/<chrom>.npy` (uint8, A=0 C=1 G=2 T=3 N=4, 23 chromosomy,
3 031 042 417 nt), czytany przez `genome.load_genome` jako mmap. `genome.reverse_complement`
już istnieje i ma testy. Config zawiera wszystkie potrzebne parametry: `data.window` (512),
`data.chroms`, `train.rc_prob` (0,5), `train.val_windows` (2000), `train.val_seed` (12345).

`DNAGPT.forward` liczy `cross_entropy(logits[t], targets[t])` **bez przesunięcia** (`dna-gpt-model`,
D4 z `e2-model`), więc przesunięcie musi zrobić sampler:

```
 genom ──▶ okno 513 ──(p=0,5)──▶ odwrotny komplement 513 ──▶ x = w[:512]
                                                             y = w[1:513]
```

Kolejność ma znaczenie: odwrotny komplement liczony **po** podziale na x i y dałby cel, który nie
jest następną literą na nici przeciwnej. Model uczyłby się wtedy przewidywać literę *poprzednią*
na połowie partii, a strata by to ukryła (dalej spadałaby, tylko wolniej).

Pomiar z `e2-model`: krok 4 × 16 ≈ 2,5 s na MPS. Sampler musi kosztować niewiele w porównaniu
z tym czasem; 64 wycinki z mmap to rząd milisekund.

## Goals / Non-Goals

**Goals:**

- Partie `(x, y)` dokładnie wg §9.1, gotowe do `model(x, y)`.
- Pełna powtarzalność: ten sam seed daje tę samą kolejność danych (§9.3: „seed ustala
  inicjalizację **i** kolejność danych”), a wznowienie ze stanu daje dalszy ciąg tej samej sekwencji.
- Testy, które łapią błędy ciche: przesunięcie, komplement po podziale, N w danych, zły rozkład
  chromosomów, walidacja zależna od ziarna treningu.

**Non-Goals:**

- Pętla treningowa, akumulacja gradientu, checkpointy (`04_train_lm.py`, osobna zmiana).
- `torch.utils.data.Dataset` / `DataLoader`. Przy `num_workers = 0` niczego nie dają, a utrudniają
  kontrolę stanu RNG.
- Wykluczanie okien walidacyjnych z treningu (§9.1 tego nie wymaga; patrz Ryzyka).
- Maskowanie regionów powtórzonych, ważenie GC itp.: poza specyfikacją.

## Decisions

### D1. Klasa `LMSampler` z metodą `batch(n)`, nie iterator

```python
class LMSampler:
    def __init__(self, genome: dict[str, np.ndarray], seed: int, window: int = 512,
                 rc_prob: float = 0.5) -> None
    @classmethod
    def from_config(cls, cfg, genome, seed) -> "LMSampler"
    def batch(self, n: int) -> tuple[torch.Tensor, torch.Tensor]   # (n, 512) int64 ×2, CPU
    def state_dict(self) -> dict
    def load_state_dict(self, state: dict) -> None

def make_val_set(genome, n, seed, window=512) -> tuple[torch.Tensor, torch.Tensor]
def val_set_from_config(cfg, genome) -> tuple[torch.Tensor, torch.Tensor]
```

`batch(n)` przyjmuje rozmiar partii w wywołaniu, więc ten sam sampler obsłuży partię 64 i
mikropartie 4 × 16 przy akumulacji. Decyzja o akumulacji zostaje w `04_train_lm.py`.
Tensory wychodzą na CPU jako `int64` (wymóg `nn.Embedding`/`cross_entropy`); przeniesienie na
urządzenie robi pętla treningowa.
*Alternatywa:* nieskończony generator `__iter__`. Odrzucona, bo stan generatora Pythona nie da się
zapisać do checkpointu, a stan `np.random.Generator` tak.

### D2. Rozkład chromosomów ∝ pełna długość tablicy, start jednostajny w `[0, L − 513]`

Wagi = `len(chrom)` (razem z N), zgodnie z dosłownym „∝ długość” z §9.1. Okna z N są potem
odrzucane, więc chromosomy z dużymi blokami N (np. akrocentryczne 13–15, 21–22) dostają
w praktyce trochę mniej okien niż wynika z długości. Taki efekt jest zamierzony i jednakowy dla
wszystkich seedów.
*Alternatywa:* wagi = liczba poprawnych startów (bez N). Odrzucona: wymaga wstępnego skanu 3 mld
liter, a §9.1 tego nie mówi.

### D3. Odrzucenie przez N = losowanie od nowa całej pary (chromosom, start)

Losowanie od nowa tylko startu w tym samym chromosomie przesunęłoby rozkład chromosomów w stronę
tych z dużą ilością N. Pełne ponowne losowanie daje rozkład warunkowy „okno bez N” bez tego
zniekształcenia. Bezpiecznik: po `max_tries` (np. 1000) kolejnych odrzuceniach `RuntimeError`,
żeby genom z samych N (np. błędnie zakodowany) nie zawiesił treningu.

### D4. Augmentacja na całym oknie 513, przed podziałem

`w = reverse_complement(w)` z prawdopodobieństwem `rc_prob`, losowane z **tego samego** generatora,
a potem `x, y = w[:-1], w[1:]`. Dzięki temu `y[:-1] == x[1:]` zachodzi zawsze, także dla okien
odwróconych. Test sprawdza to wprost.

### D5. Jeden generator, ustalona kolejność losowań

Dla każdego okna: chromosom → start → (ewentualnie powtórka) → rzut RC. Wszystko z jednego
`np.random.Generator(PCG64(seed))`. `state_dict()` = `rng.bit_generator.state` (zwykły słownik,
mieści się w `torch.save`), `load_state_dict` przywraca go dokładnie. Gwarancja: `batch` po
odtworzeniu stanu == `batch` bez przerwy. Na tym oprze się `test_train_resume.py` (§17).

### D6. Zbiór walidacyjny: osobna funkcja, osobny generator, bez RC

`make_val_set` tworzy własny `LMSampler(genome, seed=val_seed, rc_prob=0.0)` i bierze `n` okien.
Nie zależy od ziarna treningu, więc `pre_s0`, `pre_s1` i `pre_s2` mają **identyczny** zbiór
walidacyjny i krzywe `val_loss` są porównywalne. 2000 × 512 × 2 × int64 ≈ 16 MB, trzymane
w pamięci przez cały trening.

### D7. Testy na własnym losowym sztucznym genomie, nie na `tests/synthetic.py`

Wzorzec `ACGT…` z `synthetic.make_chrom` jest **palindromem odwrotnie komplementarnym**
(RC(`ACGT`) = `ACGT`), więc test augmentacji nie odróżniłby okna odwróconego od zwykłego.
`test_data_lm.py` buduje więc genom z losowych liter ACGT (ustalone ziarno), z chromosomami
**różnej długości** (do testu proporcji) i z wstawionymi blokami N (do testu odrzucania).
Testy rozkładu (chromosomy, odsetek RC) mają jawne tolerancje dobrane do liczby losowań, żeby
nie migotały.

Żeby testy mogły sprawdzić, *skąd* pochodzi okno, `batch` ma prywatny wariant zwracający też
metadane `(chrom, start, rc)`. Publiczny interfejs zostaje bez nich.

## Risks / Trade-offs

- [Okna walidacyjne mogą trafić też do treningu] → Prawdopodobieństwo konkretnego okna jest
  znikome (1 mln okien wobec ~3 mld startów); §9.5 i tak oczekuje train ≈ val. Zapisujemy
  to w sprawozdaniu, nie wykluczamy.
- [Wolne losowanie z mmap przy zimnym cache dysku] → Pomiar na prawdziwym genomie w ramach
  zmiany (czas `batch(64)` i odsetek odrzuceń). Jeśli wyjdzie > 5% czasu kroku, wczytujemy genom
  do RAM (~3 GB). Na 8 GB RAM to dużo, dlatego domyślnie zostaje mmap.
- [Testy statystyczne migoczą] → Ustalone ziarna w testach plus tolerancje liczone z odchylenia
  standardowego (np. ±5σ).
- [Ktoś przekaże genom z chromosomami spoza `data.chroms` (np. Y, MT)] → `from_config` filtruje
  słownik do `data.chroms`, a sampler bierze dokładnie to, co dostanie.

## Migration Plan

Nowy moduł, nic nie zastępuje. Wycofanie = usunięcie dwóch plików.

## Open Questions

- Czy `val_loss` liczyć na całych 2000 oknach jednorazowo, czy w partiach? To kwestia
  `04_train_lm.py` (pamięć MPS); sampler daje cały zbiór, a dzielenie na partie należy do pętli.
- Odsetek odrzuceń przez N na prawdziwym genomie: spodziewane ~5–8% (N ≈ 5% genomu, w dużych
  blokach). Zmierzymy i wpiszemy do dziennika.
