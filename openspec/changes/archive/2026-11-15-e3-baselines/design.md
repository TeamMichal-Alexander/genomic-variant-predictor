## Context

Motywacja: `proposal.md`. Wymagania: TECHNICAL §11.1–11.2, §12 p. 5 (nazwy plików, kolumny
`summary.csv`), §10 (format cech modeli), §16 (T2).

```
 data/processed/windows_S.npy  (36 893 × 512, uint8, A=0 C=1 G=2 T=3, bez N — filtr F9)
 data/processed/alt_S.npy      (36 893,) uint8;  kolejność = wiersze S_main.parquet
 data/processed/windows_T.npy, alt_T.npy, T_ids.parquet (7 303; bez etykiet)
 okno: wariant na indeksie 256 (REF w oknie = REF z VCF, sprawdzone 100%)
```

## Goals / Non-Goals

**Goals:** cechy dokładnie wg §11, szybko (sekundy na cały `S_main`), sprawdzone niezależną,
naiwną implementacją; jeden skrypt uruchamiający sondę dla dowolnego źródła cech.

**Non-Goals:** zero-shot LLR, łączenie nici (kontekst na nici +, jak w VCF; 192 cechy = bez
zwijania komplementarnych), wybór „najlepszego” baseline'u.

## Decisions

### D1. Trinukleotyd: indeks `((przed·4 + po)·4 + REF)·3 + rangaALT`

`rangaALT` = pozycja ALT wśród trzech liter ≠ REF (0–2). 16 kontekstów × 4 REF × 3 ALT = 192;
każdy wiersz ma dokładnie jedną jedynkę. Zapis gęsty `uint8` (37 tys. × 192 ≈ 7 MB).
ALT = REF → `ValueError` (w `S_main` nie występuje, ale cichy błąd dałby fałszywą cechę).

### D2. k-mery wektorowo: kod k-meru w systemie czwórkowym + `bincount`

Kod k-meru na pozycji i = Σ x[i+j]·4^(k−1−j). Liczności w wierszu r: `bincount(r·4^k + kod)`.
Δ lokalne: te same liczności dla odcinka 246–266 okna ALT i REF, różnica. Tylko k-mery
obejmujące pozycję 256 mogą się zmienić (≤ 2k niezerowych wpisów na k), więc wynik to macierz
rzadka CSR. Skład okna: liczności k = 1…4 w całym oknie REF podzielone przez liczbę k-merów
(512 − k + 1), czyli częstości sumujące się do 1 dla każdego k.

Kolejność kolumn: Δ k = 3, 4, 5, 6, potem skład k = 1, 2, 3, 4; w obrębie k leksykograficznie
(A < C < G < T), zgodnie z kodem czwórkowym. Poprawność: test porównuje z naiwną implementacją
(słowniki na napisach) na losowych oknach.

*Alternatywa:* `sklearn.feature_extraction.text.CountVectorizer` na napisach — wolniejsze i trudniej
zagwarantować kolejność kolumn; odrzucona.

### D3. Zapis cech i kontrola kolejności

```
 features/baseline_trinuc/{S_main,T}.npy          gęste uint8
 features/baseline_kmer/{S_main,T}.npz            scipy.sparse CSR float32
 features/<nazwa>/{S_main,T}_ids.npy              variation_id w kolejności wierszy
 features/<nazwa>/meta.json                       config, git commit, liczba i nazwy cech
```

`07_probe.py` przed sondą porównuje `*_ids.npy` z `S_main.parquet`: inna kolejność albo długość →
błąd. To zabezpiecza przed najgroźniejszym cichym błędem: cechy jednego wariantu z etykietą innego.
Dla cech modeli (§10, `S_main_<pool>.npy` o kształcie `(N, 7, 256)`) obowiązuje ta sama kontrola,
jeśli plik `S_main_ids.npy` istnieje; ekstrakcja (E4) ma go zapisywać.

### D4. `07_probe.py`: jedno źródło cech na wywołanie

```
 python scripts/07_probe.py --config configs/default.yaml --features baseline_kmer
 python scripts/07_probe.py --config configs/default.yaml --features pre_s0 --pool down [--layers 0 4 6]
```

Baseline → jedna sonda; model → pętla po warstwach (domyślnie 0…6) dla wybranego poolingu.
Wyniki: `results/probe/oof_<features>.parquet` albo `oof_<features>_<pool>_L<l>.parquet`.
`summary.csv`: jeden wiersz na (features, pool, layer); ponowne uruchomienie zastępuje wiersz,
więc tabela zawsze odpowiada ostatnim wynikom. Kolumny: `features, pool, layer, auc, ci_low,
ci_high, auc_fold_mean, pr_auc, macro_f1, balanced_accuracy, n, n_genes, n_B, n_P, C_per_fold,
n_conv_warnings, n_boot, git_commit, date`. Dla baseline'ów `pool` i `layer` puste.

### D5. Parametry w configu (`baselines`)

`local_flank: 10` (okno 2·10 + 1 = 21 nt, pozycje 246–266), `delta_k: [3, 6]`, `comp_k: [1, 4]`
(zakresy włącznie). Wartości z §11.2 bez zmian; liczba cech (5 780) wynika z nich i jest
sprawdzana testem dla wartości domyślnych.

## Risks / Trade-offs

- [Skład okna (340 cech) koduje właściwości regionu/genu, nie mutacji] → zamierzone: to dokładnie
  ten „sygnał bez modelu”, który DNA-GPT musi przebić; interpretacja w sprawozdaniu.
- [Baseline'y mogą wyjść mocne (np. CpG → różna mutowalność B i P)] → to wynik, nie problem;
  nie zmieniamy definicji pod wynik (CLAUDE.md, zasada 2).
- [Pliki OOF w `results/` rosną w E4 (84 × ≈ 1 MB)] → akceptowalne; decyzja o ewentualnym
  przeniesieniu poza Git należy do zespołu w E4.
