## Context

Motywacja: `proposal.md`. Wymagania merytoryczne: TECHNICAL §14 i §17 (`test_metrics.py`).

Struktura danych, na których moduł będzie pracował (pomiar 2026-11-14 na `S_main`):

```
 S_main: 36 893 warianty · 6 478 genów · B:P = 5,6 : 1
   geny tylko B       4 971   (20 869 wariantów)
   geny tylko P         212   (   643 warianty)
   geny mieszane      1 295   (15 381 wariantów, ≈ 4 958 P = 89 % wszystkich P)
   wariantów na gen: mediana 3, max 194
 T: 7 303 warianty (geny rozłączne z S_main)
```

Skala użycia w E4: 6 modeli × 7 warstw × 2 poolingi = 84 kombinacje, plus baseline'y i porównania
sparowane (H1: 3 pary pre/rand, H2: najlepsza warstwa vs warstwa 0, komparatory na T).

## Goals / Non-Goals

**Goals:**

- Jedno źródło prawdy dla całej statystyki projektu: każda liczba w sprawozdaniu pochodzi z
  tych samych kilku funkcji.
- Pełna powtarzalność: to samo ziarno + te same dane → identyczne CI i p, co do bitu.
- Spójność tabel: CI pojedynczej metody i ΔAUC w porównaniu sparowanym liczone na tych samych
  próbach genów.
- Czas: 1 000 powtórzeń bootstrapu na rozmiarze `S_main` w kilka sekund, żeby 84 kombinacje
  liczyły się w minutach, nie w godzinach.

**Non-Goals:**

- Czytanie plików, wybór modelu, trening sond (to `probe.py`).
- Łączenie predykcji z pięciu foldów (OOF) w jeden wynik: `metrics.py` dostaje gotowe wyniki.
  Decyzja, czy AUC liczyć z połączonych OOF (§12), czy średnio po foldach, należy do `e3-probe`.
- Wykresy, formatowanie tabel Markdown (`utils.df_to_markdown` już jest).
- Bootstrap BCa, korekty na wielokrotne porównania: §14 ich nie przewiduje.

## Decisions

### D1. Czyste funkcje na tablicach NumPy, bez pandas w API

Wejście: `y` (0/1), `score` (float, wyższy = bardziej chorobotwórczy), `genes` (etykiety genów,
dowolny typ dający się porównać). Wyjście: słowniki z liczbami (łatwo zapisać do CSV/JSON).

```python
def classification_metrics(y, score, genes, pred=None) -> dict
def gene_bootstrap(genes, n_boot, seed) -> GeneBootstrap      # przygotowane próby genów
def bootstrap_auc(y, score, genes, n_boot, seed) -> dict      # auc, ci_low, ci_high, n_valid, n_skipped
def paired_bootstrap(y, score_a, score_b, genes, n_boot, seed) -> dict
                                                              # delta, ci_low, ci_high, p, p_floor, n_valid
def permutation_test(y, score, n_perm, seed) -> dict          # auc, p, n_perm
def seed_summary(values) -> dict                              # mean, sd (ddof=1), n
```

`pred` w `classification_metrics` jest opcjonalne: F1, zrównoważona dokładność i macierz pomyłek
wymagają decyzji 0/1 (§12: `predict()`), AUC i PR-AUC tylko wyniku. Bez `pred` te trzy pola
pozostają puste, a nie liczone z arbitralnego progu.

*Alternatywa:* funkcje przyjmujące `DataFrame` z kolumnami `label/score/gene`. Odrzucona: API na
tablicach jest prostsze w testach, a DataFrame i tak łatwo rozpakować w `probe.py`.

### D2. Losowanie genów: indeksy przygotowane raz, próby deterministyczne z ziarna

Geny są kodowane do liczb całkowitych (`np.unique(..., return_inverse=True)`), a warianty
sortowane po genie, żeby każdy gen był ciągłym wycinkiem tablicy indeksów. Powtórzenie `b` to:
losowanie `n_genes` genów ze zwracaniem (`np.random.default_rng(seed)`), sklejenie ich wycinków.
**Kolejność losowań zależy tylko od `seed` i listy genów**, więc:

- `bootstrap_auc(..., seed=0)` dla metody A i dla metody B oraz `paired_bootstrap(A, B, seed=0)`
  używają **tych samych** prób → ΔAUC z porównania sparowanego = różnica AUC z tych samych
  powtórzeń (spójne tabele);
- gen wylosowany dwa razy wnosi swoje warianty dwa razy, zgodnie z §14.2.

*Alternatywa:* `groupby` w pandas w każdym powtórzeniu. Odrzucona: ok. 10× wolniej, a przy 84
kombinacjach to różnica między minutą a kwadransem.

### D3. Powtórzenie z jedną klasą: pomijamy i raportujemy liczbę

Jeśli w próbie są same B albo same P, AUC jest nieokreślone. Takie powtórzenie jest **pomijane**,
a wynik zawiera `n_valid` i `n_skipped`. CI liczymy z ważnych powtórzeń. Jeśli pominięto
więcej niż 5% powtórzeń, funkcja zgłasza ostrzeżenie (`warnings.warn`), bo CI może wtedy być
obciążone.

Na `S_main` i `T` to praktycznie się nie zdarzy (setki genów z P). Ma znaczenie dla małych
podzbiorów (analizy wrażliwości §13.6, np. `stars ≥ 2`) i dla testów.

*Alternatywy:* (a) losować ponownie, aż będą obie klasy: zmienia rozkład próby i psuje sparowanie;
(b) zgłosić błąd: blokuje analizy wrażliwości. Pominięcie z jawnym licznikiem jest najbardziej
przejrzyste. **Do akceptacji zespołu** (dopisać zdanie w TECHNICAL §14.2).

### D4. p-wartość sparowanego bootstrapu i jej rozdzielczość

`p = min(1, 2 × min(mean(Δ ≤ 0), mean(Δ ≥ 0)))` po ważnych powtórzeniach (§14.3). Gdy wszystkie
Δ są po jednej stronie zera, wzór daje 0, a to nieprawda: wiemy tylko, że p < 1/n_valid. Dlatego
wynik zawiera też `p_floor = 1 / n_valid`, a w tekście raportujemy „p < 0,001” (przy 1 000
powtórzeń). Samej wartości p nie zmieniamy, żeby zgadzała się ze wzorem z §14.3.

Powtórzenie jest ważne dla porównania sparowanego, jeśli AUC daje się policzyć dla **obu**
metod (warunek zależy tylko od etykiet, więc w praktyce jest ten sam).

### D5. Test permutacyjny bez grup genowych

Permutujemy etykiety na poziomie wariantów, dokładnie jak w §14.5. Ziarno: `stats.boot_seed`
(osobny generator, inny niż bootstrap). Wynik nigdy nie jest 0: p ≥ 1/(1 + n_perm) z definicji.

Uwaga do sprawozdania (nie do kodu): permutacja na poziomie wariantów ignoruje strukturę genów,
więc jest nieco bardziej liberalna niż bootstrap po genach. §14.5 tak ją definiuje, a H3 i tak
raportuje też CI z bootstrapu.

### D6. AUC: `sklearn.metrics.roc_auc_score`, wektorowo tylko jeśli za wolno

Na początek `roc_auc_score` w pętli (~5–10 ms na 37 tys. wariantów → ~10 s na 1 000 powtórzeń).
Jeśli test czasu (§tasks) pokaże więcej niż 30 s, zastępujemy go własnym AUC z rang
(Mann–Whitney) liczonym na tych samych indeksach. Wynik ma się zgadzać z `roc_auc_score` do
1e-12, sprawdzane testem.

### D7. Agregacja seedów: odchylenie standardowe z próby (`ddof = 1`)

Trzy seedy to próba z możliwych przebiegów, nie cała populacja, więc `ddof = 1`. Wynik zawiera
`n`, żeby w tabeli było jasne, że to średnia z 3.

## Risks / Trade-offs

- [Bootstrap po genach przy wielu genach z jednym wariantem zachowuje się prawie jak zwykły
  bootstrap] → Tak ma być: te geny są niezależne. Duże geny (do 194 wariantów) poszerzają CI,
  i właśnie dlatego losujemy geny.
- [Pomijanie powtórzeń (D3) mogłoby ukryć problem na małym zbiorze] → `n_skipped` zawsze w
  wyniku + ostrzeżenie powyżej 5%.
- [Zawyżenie różnicy przy wyborze najlepszej warstwy (H2)] → Ograniczenie metody, nie kodu;
  opisane w TECHNICAL §14.4, uczciwy wynik to T.
- [Permutacja ignoruje geny (D5)] → Zgodne z §14.5; adnotacja w sprawozdaniu.

## Open Questions

- Czy zespół chce dodatkowej analizy „AUC wewnątrz genów” (1 295 genów mieszanych)? Nie wpływa
  na tę zmianę; jeśli tak, będzie osobna zmiana korzystająca z tych samych funkcji.
