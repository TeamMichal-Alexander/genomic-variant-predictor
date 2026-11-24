# Wyrocznia DNA — dokumentacja techniczna

Wersja 1.0 · 9.10.2026 · specyfikacja dla kodu (dane → model → eksperymenty).
Plan czasowy: `PLAN_REALIZACJI.md`. Instrukcje dla Claude Code: `CLAUDE.md`.

Zasada nadrzędna: **jeśli kod i ten dokument się różnią, zmieniamy jedno albo drugie świadomie i zapisujemy to w `docs/dziennik.md`.**

---

## Spis treści

1. Cel, pytania, hipotezy
2. Środowisko i urządzenia
3. Struktura repozytorium i potok przetwarzania
4. Dane źródłowe
5. Genom: kodowanie
6. ClinVar: parsowanie, filtry, etykiety, zbiory
7. Okna DNA (REF / ALT)
8. Model DNA-GPT
9. Pretraining
10. Ekstrakcja reprezentacji
11. Modele kontrolne i baseline'y
12. Protokół sondowania (probing)
13. Test czasowy i ochrona przed przeciekiem danych
14. Metryki i statystyka
15. Mutageneza in silico
16. Wyniki: tabele i wykresy
17. Testy automatyczne
18. Konfiguracja i powtarzalność
19. Słowniczek

---

## 1. Cel, pytania, hipotezy

**Pytanie główne:** czy sama lokalna sekwencja DNA wokół mutacji missense zawiera informację, dzięki której mały model językowy DNA (Transformer uczony wyłącznie na genomie człowieka) odróżnia warianty łagodne od chorobotwórczych — i czy przewiduje późniejszą reklasyfikację historycznych VUS?

| Hipoteza | Treść | Eksperyment | Test |
|---|---|---|---|
| H1 | model po pretrainingu > ten sam model z losowymi wagami | Eksp. 2a | sparowany bootstrap ΔAUC (§14.3) |
| H2 | informacja nie jest równa we wszystkich warstwach | Eksp. 1 | krzywa AUC vs warstwa + bootstrap (§14.4) |
| H3 | na historycznych VUS AUC > 0,5 | Eksp. 3 | test permutacyjny (§14.5) |

Główna metryka wszędzie: **ROC-AUC**. Dodatkowe: macro-F1, PR-AUC, zrównoważona dokładność.

---

## 2. Środowisko i urządzenia

- Python **3.11**, menedżer: `venv` lub `conda`.
- `requirements.txt`:

```
torch>=2.3
numpy>=1.26
pandas>=2.1
pyarrow>=14
scikit-learn>=1.3
matplotlib>=3.8
pyyaml>=6
tqdm>=4.66
pytest>=8
```

Bez bibliotek wymagających kompilacji (pysam, cyvcf2) — parser VCF piszemy sami (§6.1), żeby projekt działał identycznie na macOS, Windows i Colab.

**Wybór urządzenia** (`src/wyrocznia/utils.py`):

```python
import os, random, numpy as np, torch

def get_device() -> str:
    if torch.cuda.is_available():
        return "cuda"
    if torch.backends.mps.is_available():
        return "mps"            # MacBook (Apple Silicon)
    return "cpu"

def set_seed(seed: int) -> None:
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed)
    if torch.cuda.is_available(): torch.cuda.manual_seed_all(seed)
    if torch.backends.mps.is_available(): torch.mps.manual_seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
```

Uwagi:
- Na **MPS** trenujemy w `float32` (bez autocast). Na **CUDA** można włączyć `torch.autocast(dtype=torch.bfloat16)`.
- MPS nie gwarantuje bitowej powtarzalności — różnice w 4.–5. miejscu po przecinku są normalne; dlatego mamy 3 ziarna (§9.3).
- Kod nigdy nie zakłada konkretnego urządzenia (zawsze `.to(device)`).

---

## 3. Struktura repozytorium i potok przetwarzania

```
wyrocznia-dna/
├── CLAUDE.md                 instrukcje dla Claude Code
├── TECHNICAL.md              ten dokument
├── README.md                 jak uruchomić od zera
├── requirements.txt
├── configs/default.yaml      wszystkie hiperparametry (§18)
├── data/                     (w .gitignore)
│   ├── raw/                  pobrane pliki, nietknięte
│   ├── genome/               genom zakodowany *.npy
│   ├── processed/            tabele wariantów, okna
│   ├── sealed/               etykiety 2026 testu czasowego — NIE OTWIERAĆ (§13)
│   └── MANIFEST.json         (commitowany) źródła, daty, SHA-256
├── checkpoints/              (w .gitignore) modele + README.md (commitowany)
├── features/                 (w .gitignore) reprezentacje z warstw
├── results/                  (commitowany) tabele, wykresy, metryki, prereg.json
├── docs/dziennik.md          dziennik projektu
├── src/wyrocznia/
│   ├── utils.py  genome.py  clinvar.py  windows.py
│   ├── model.py  data_lm.py  extract.py
│   ├── baselines.py  probe.py  metrics.py  plots.py
├── scripts/
│   ├── 00_download.sh
│   ├── 01_prepare_genome.py
│   ├── 02_build_variants.py
│   ├── 03_build_windows.py
│   ├── 04_train_lm.py
│   ├── 05_extract.py
│   ├── 06_baselines.py
│   ├── 07_probe.py
│   ├── 08_predict_timetest.py
│   ├── 09_evaluate_timetest.py     JEDYNY skrypt z dostępem do data/sealed/
│   ├── 10_mutagenesis.py
│   └── run_all.sh
└── tests/
```

**Potok:**

```
00 pobranie ─► 01 genom .npy ─► 02 warianty + zbiory S/T ─► 03 okna 512 nt
                    │                                            │
                    └──► 04 pretraining (3 seedy) ──► 05 ekstrakcja ◄┘
                                                         │
                         06 baseline'y ──► 07 probing (Eksp. 1–2) ──► prereg.json
                                                         │
                               08 predykcje T (plomba) ──► 09 ewaluacja T (Eksp. 3)
                                                         │
                                               10 mutageneza in silico
```

---

## 4. Dane źródłowe

| Plik | Źródło | Rozmiar (ok.) |
|---|---|---|
| Genom GRCh38, zestaw podstawowy | Ensembl: `https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz` | ~0,9 GB (gz), ~3,1 GB po rozpakowaniu |
| ClinVar aktualny (2026) | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz` (+ `.md5`) | ~100–200 MB |
| ClinVar archiwalny (styczeń 2023) | katalog `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2023/` | ~80–150 MB |

- Genom bierzemy z **Ensembl**, bo nazywa chromosomy tak samo jak ClinVar VCF (`1`, `2`, …, `X`, bez `chr`).
- Archiwum ClinVar: otworzyć katalog w przeglądarce i pobrać **pierwsze wydanie ze stycznia 2023** (nazwy w formacie `clinvar_2023MMDD.vcf.gz`). Dokładną nazwę wpisać do manifestu i dziennika.
- Plik aktualny zmienia się co tydzień — datę wydania odczytujemy z nagłówka `##fileDate=` i zapisujemy kopię jako `data/raw/clinvar_<YYYYMMDD>.vcf.gz`. **Nie pobieramy go ponownie po `data-v1`.**

`data/MANIFEST.json` (commitowany):

```json
{
  "genome": {"file": "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz",
             "url": "...", "downloaded": "2026-10-10", "sha256": "..."},
  "clinvar_old": {"file": "clinvar_2023MMDD.vcf.gz", "fileDate": "2023-MM-DD", "sha256": "..."},
  "clinvar_new": {"file": "clinvar_2026MMDD.vcf.gz", "fileDate": "2026-MM-DD", "sha256": "..."},
  "sealed_labels_sha256": "uzupełnia 02_build_variants.py"
}
```

---

## 5. Genom: kodowanie

Słownik (stały w całym projekcie):

| Litera | A | C | G | T | N (i każdy inny znak) |
|---|---|---|---|---|---|
| Kod | 0 | 1 | 2 | 3 | 4 |

- Małe litery traktujemy jak wielkie.
- Zachowujemy chromosomy **1–22 i X** (Y, MT i sekwencje nieumieszczone pomijamy).
- Wynik: `data/genome/<chrom>.npy`, `dtype=uint8`, indeks 0 = pozycja 1 w VCF. Odczyt przez `np.load(..., mmap_mode="r")`.

```python
LUT = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i; LUT[b + 32] = i          # 'a'..'t' małe litery

def encode(seq_bytes: bytes) -> np.ndarray:
    return LUT[np.frombuffer(seq_bytes, dtype=np.uint8)]
```

Parsowanie FASTA: strumieniowo (gzip), nazwa chromosomu = pierwsze słowo nagłówka bez `>`.
Kontrola (test): długość chr1 = 248 956 422; udział N w chr1 < 10%.

---

## 6. ClinVar: parsowanie, filtry, etykiety, zbiory

### 6.1 Parsowanie

Czytamy `gzip` linia po linii; pomijamy `##`; kolumny `CHROM POS ID REF ALT QUAL FILTER INFO`. Z INFO potrzebne są tylko klucze: `CLNSIG`, `CLNREVSTAT`, `CLNVC`, `MC`, `ORIGIN`, `GENEINFO`.

```python
KEYS = {"CLNSIG", "CLNREVSTAT", "CLNVC", "MC", "ORIGIN", "GENEINFO"}

def parse_info(s: str) -> dict:
    out = {}
    for kv in s.split(";"):
        k, _, v = kv.partition("=")
        if k in KEYS:
            out[k] = v
    return out
```

Wynik: `DataFrame` z kolumnami `variation_id` (kolumna ID w VCF = ClinVar VariationID, stabilny między wydaniami), `chrom, pos, ref, alt` + surowe pola INFO.

### 6.2 Filtry (kolejno; po każdym zapisujemy liczbę rekordów → „lejek” do tabeli T1)

| # | Filtr | Reguła |
|---|---|---|
| F1 | chromosom | `chrom ∈ {1..22, X}` |
| F2 | SNV | `CLNVC == "single_nucleotide_variant"`, `len(ref)==len(alt)==1`, oba ∈ ACGT |
| F3 | germline | pole `ORIGIN` obecne i `int(ORIGIN) & 1 == 1` (bit 1 = germline); brak pola → odrzuć i policz osobno |
| F4 | missense | `MC` zawiera `missense_variant` **i nie** zawiera `splice` (warianty na granicy splicingu mogą szkodzić innym mechanizmem) |
| F5 | jeden gen | `GENEINFO` niepuste i bez `|` (jeden gen); `gene = GENEINFO.split(":")[0]` |
| F6 | klasyfikacja | `CLNSIG` po normalizacji (§6.3) ∈ {B, P, VUS}; konflikty i inne → odrzuć |
| F7 | gwiazdki | `stars ≥ 1` (§6.3) |
| F8 | zgodność z genomem | `genome[chrom][pos-1] == code(ref)`; niezgodne → odrzuć i policz |
| F9 | okno | całe okno 512 nt mieści się w chromosomie i nie zawiera N |
| F10 | duplikaty | ten sam `(chrom,pos,ref,alt)` z różnymi ID: zgodne etykiety → zostaw pierwszy; sprzeczne → odrzuć wszystkie |

### 6.3 Etykiety i gwiazdki

Normalizacja `CLNSIG`: weź część przed pierwszym `|`, potem:

| Wartości CLNSIG | Klasa |
|---|---|
| `Pathogenic`, `Likely_pathogenic`, `Pathogenic/Likely_pathogenic` | **P** → `label = 1` |
| `Benign`, `Likely_benign`, `Benign/Likely_benign` | **B** → `label = 0` |
| `Uncertain_significance` | **VUS** |
| wszystko inne (np. `Conflicting_*`, `risk_factor`, `drug_response`, `*low_penetrance*`) | odrzuć |

Gwiazdki z `CLNREVSTAT`:

| CLNREVSTAT | Gwiazdki |
|---|---|
| `practice_guideline` | 4 |
| `reviewed_by_expert_panel` | 3 |
| `criteria_provided,_multiple_submitters,_no_conflicts` | 2 |
| `criteria_provided,_single_submitter` | 1 |
| `criteria_provided,_conflicting_*` | 1 (i tak odpada w F6) |
| `no_assertion_*`, `no_classification_*`, `no_interpretation_*` | 0 |
| nieznana wartość | 0 + ostrzeżenie w logu |

### 6.4 Zbiory

Oba wydania przechodzą F1–F10 osobno. Następnie (`02_build_variants.py`):

1. **`S_all`** = warianty z wydania **2023** z klasą B lub P (etykiety z 2023 — tyle wtedy wiedziano).
2. **`T`** = warianty, które w 2023 były **VUS** (po F1–F10), a w 2026 mają ten sam `variation_id` **i** te same `chrom,pos,ref,alt` oraz klasę B lub P z `stars ≥ 1`.
   - `data/processed/T_ids.parquet`: `variation_id, chrom, pos, ref, alt, gene` — **bez etykiet**.
   - `data/sealed/T_labels_SEALED.parquet`: `variation_id, label_2026, stars_2026`. Skrypt liczy SHA-256 tego pliku i wpisuje do `MANIFEST.json`.
   - Skrypt wypisuje na ekran **tylko** łączną liczność T (bez podziału na klasy).
3. **`S_main`** = `S_all` bez wariantów z genów obecnych w T (wymóg wniosku: żaden historyczny VUS ani jego gen nie trafia do treningu).
   - Zapisz też, ile wariantów i genów odpadło. Jeśli `S_main` < 30% `S_all` → wpis w dzienniku; wariant „bez wykluczenia genów” liczymy jako analizę wrażliwości (§13.6).
4. **Foldy** w `S_main`: `StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0)`, grupy = `gene`. Kolumna `fold ∈ {0..4}`.

Pliki: `data/processed/S_main.parquet` (kolumny: `variation_id, chrom, pos, ref, alt, gene, label, stars, fold`), `S_all.parquet`, `T_ids.parquet`, `funnel_2023.csv`, `funnel_2026.csv`.

Liczności po filtrach są nieznane z góry — wpisujemy je do dziennika w dniu `data-v1`. Spodziewamy się dziesiątek tysięcy wariantów w S i niezrównoważonych klas — dlatego AUC i ważenie klas.

---

## 7. Okna DNA (REF / ALT)

- Długość okna `L = 512`, pozycja wariantu w oknie `v = 256` (indeksowanie od 0): 256 liter przed, wariant, 255 po.
- `start = (pos - 1) - 256`, `end = start + 512`, sekwencja z nici **plus** (tak jak w genomie referencyjnym).
- `ref_window = genome[chrom][start:end]`; asercja `ref_window[256] == code(ref)`.
- `alt_window = ref_window.copy(); alt_window[256] = code(alt)` — tworzone w locie, nie zapisujemy.
- Pliki: `windows_S.npy` (N×512 uint8, kolejność = wiersze `S_main.parquet`), `windows_T.npy`, `alt_S.npy`, `alt_T.npy` (N, uint8).

**Dlaczego wariant w środku, skoro model jest przyczynowy?** W modelu GPT pozycja *t* widzi tylko pozycje ≤ *t*. Zatem zmiana na pozycji 256 wpływa wyłącznie na stany ukryte pozycji 256…511, a stany 0…255 są identyczne dla REF i ALT. 256 liter przed wariantem daje kontekst, 255 po — miejsce, w którym „widać reakcję” modelu na mutację. To uzasadnia pooling z §10.

---

## 8. Model DNA-GPT

| Parametr | Wartość |
|---|---|
| typ | Transformer decoder-only (GPT), pre-LayerNorm |
| słownik | 5 (A, C, G, T, N) |
| kontekst | 512 |
| warstwy (bloki) | 6 |
| wymiar `d_model` | 256 |
| głowy uwagi | 8 (po 32 wymiary) |
| MLP | 1024, GELU |
| pozycje | wyuczone osadzenia pozycyjne |
| dropout | 0,0 (danych jest bardzo dużo) |
| wiązanie wag | embedding ↔ warstwa wyjściowa |
| liczba parametrów | ok. 4,9 mln (test: 4,5–5,5 mln) |

`src/wyrocznia/model.py` (wzorzec — można dopracować, ale interfejs `forward` musi zostać):

```python
import math, torch, torch.nn as nn, torch.nn.functional as F
from dataclasses import dataclass

@dataclass
class GPTConfig:
    vocab_size: int = 5
    ctx_len: int = 512
    n_layer: int = 6
    n_head: int = 8
    d_model: int = 256
    d_ff: int = 1024
    dropout: float = 0.0

class Block(nn.Module):
    def __init__(self, c: GPTConfig):
        super().__init__()
        self.n_head, self.p = c.n_head, c.dropout
        self.ln1, self.ln2 = nn.LayerNorm(c.d_model), nn.LayerNorm(c.d_model)
        self.qkv = nn.Linear(c.d_model, 3 * c.d_model)
        self.proj = nn.Linear(c.d_model, c.d_model)
        self.mlp = nn.Sequential(nn.Linear(c.d_model, c.d_ff), nn.GELU(),
                                 nn.Linear(c.d_ff, c.d_model))

    def forward(self, x):
        B, T, C = x.shape
        q, k, v = self.qkv(self.ln1(x)).split(C, dim=2)
        q, k, v = (t.view(B, T, self.n_head, C // self.n_head).transpose(1, 2) for t in (q, k, v))
        y = F.scaled_dot_product_attention(q, k, v, is_causal=True,
                                           dropout_p=self.p if self.training else 0.0)
        x = x + self.proj(y.transpose(1, 2).reshape(B, T, C))
        return x + self.mlp(self.ln2(x))

class DNAGPT(nn.Module):
    def __init__(self, c: GPTConfig):
        super().__init__()
        self.c = c
        self.tok = nn.Embedding(c.vocab_size, c.d_model)
        self.pos = nn.Embedding(c.ctx_len, c.d_model)
        self.blocks = nn.ModuleList(Block(c) for _ in range(c.n_layer))
        self.ln_f = nn.LayerNorm(c.d_model)
        self.head = nn.Linear(c.d_model, c.vocab_size, bias=False)
        self.head.weight = self.tok.weight                     # wiązanie wag
        self.apply(self._init)
        for n, p in self.named_parameters():                   # skalowanie gałęzi rezydualnych
            if n.endswith("proj.weight") or n.endswith("mlp.2.weight"):
                nn.init.normal_(p, 0.0, 0.02 / math.sqrt(2 * c.n_layer))

    @staticmethod
    def _init(m):
        if isinstance(m, (nn.Linear, nn.Embedding)):
            nn.init.normal_(m.weight, 0.0, 0.02)
        if isinstance(m, nn.Linear) and m.bias is not None:
            nn.init.zeros_(m.bias)

    def forward(self, idx, targets=None, return_hidden=False):
        B, T = idx.shape
        x = self.tok(idx) + self.pos(torch.arange(T, device=idx.device))
        hidden = [x] if return_hidden else None                # warstwa 0 = osadzenie
        for blk in self.blocks:
            x = blk(x)
            if return_hidden:
                hidden.append(x)                               # warstwy 1..6 = wyjścia bloków
        logits = self.head(self.ln_f(x))
        loss = None if targets is None else F.cross_entropy(
            logits.reshape(-1, logits.size(-1)), targets.reshape(-1))
        return logits, loss, hidden
```

**Definicja warstw do sondowania:** `h_0` = osadzenie (litera + pozycja), `h_1…h_6` = strumień rezydualny po kolejnych blokach (przed końcowym `ln_f`). Razem **7 warstw**.

Warstwa 0 to w praktyce tylko informacja „jaka litera i na jakiej pozycji” — jej wynik w probingu to naturalny „poziom zero” dla H2.

---

## 9. Pretraining

### 9.1 Dane treningowe (losowanie w locie, `data_lm.py`)

- Losuj chromosom z prawdopodobieństwem ∝ długość (1–22, X), potem losowy start; pobierz **513** liter (wejście = pierwsze 512, cel = przesunięte o 1).
- Odrzuć okno, jeśli zawiera N (losuj ponownie).
- Augmentacja: z p = 0,5 zastąp okno jego **odwrotnym komplementem** (A↔T, C↔G, odwrócona kolejność) — DNA jest dwuniciowe, model ma znać obie nici.
- Generator z własnym `np.random.Generator(seed)`; `num_workers = 0` (losowanie z memmap jest szybkie).
- Walidacja: stały zbiór 2 000 okien wylosowany z `seed = 12345` (bez augmentacji), liczony co `eval_every` kroków.

Uwaga metodologiczna: pretraining widzi genom referencyjny, w tym okolice wariantów S i T, ale **nie widzi żadnych etykiet ani liter ALT** — to uczenie samonadzorowane, standardowe dla modeli genomowych; nie jest przeciekiem etykiet. Opisujemy to w sprawozdaniu.

### 9.2 Hiperparametry (domyślne, `configs/default.yaml`)

| Parametr | Wartość |
|---|---|
| batch | 64 okna × 512 = 32 768 liter / krok; liczone w mikropartiach `micro_batch` = 16 z akumulacją gradientu (4 × 16 ≡ 64 — ta sama partia; powód: 8 GB RAM, dziennik 2026-10-21) |
| kroki (pełny trening) | 16 000 (≈ 1 mln okien ≈ 0,5 mld liter) |
| kroki (trening próbny) | 800 (≈ 50 tys. okien) |
| optymalizator | AdamW, β = (0,9; 0,95), weight decay 0,1 (bez decay dla LayerNorm, biasów i osadzeń) |
| lr | maks. 6e-4, rozgrzewka liniowa 500 kroków, potem cosinus do 6e-5 |
| przycinanie gradientu | 1,0 |
| ewaluacja / checkpoint | co 500 / co 1 000 kroków + ostatni |

### 9.3 Przebiegi

| Tag | Opis |
|---|---|
| `pre_s0`, `pre_s1`, `pre_s2` | pełny pretraining, seed 0/1/2 (seed ustala inicjalizację **i** kolejność danych) |
| `rand_s0`, `rand_s1`, `rand_s2` | ta sama architektura po inicjalizacji z tym seedem, **0 kroków** treningu |

### 9.4 Checkpoint i log

`checkpoints/<tag>/step_<n>.pt` zawiera: `model`, `optimizer`, `scheduler`, `step`, `config`, stany RNG (python, numpy, torch), `git_commit`. Wznawianie: `--resume checkpoints/<tag>/step_<n>.pt`.

Log `checkpoints/<tag>/log.csv`: `step, train_loss, val_loss, lr, tokens_seen, sec_per_step`.

### 9.5 Kontrole poprawności (sanity checks)

| Kontrola | Oczekiwanie |
|---|---|
| strata na starcie | ≈ ln 5 ≈ 1,61 (losowe zgadywanie z 5 tokenów) |
| po kilkuset krokach | ≈ ln 4 ≈ 1,39 (model nauczył się, że N nie występuje) |
| dalej | wyraźnie **poniżej 1,39** — model wykorzystuje kontekst (np. powtórzenia, CpG). Brak spadku poniżej ~1,38 = błąd (najczęściej przesunięcie celu lub maska uwagi) |
| przeuczenie 1 partii | strata → bliska 0 w ~200 krokach |
| train vs val | podobne (ogrom danych, brak przeuczenia) |

Czas pełnego treningu mierzymy w treningu próbnym (`sec_per_step × 16 000`). Szacunkowo: kilka godzin na MacBooku z M-serii lub na GPU w Colab — uruchamiamy na noc. Jeśli > 12 h: zmniejszyć liczbę kroków do 8 000 i zapisać decyzję w dzienniku.

---

## 10. Ekstrakcja reprezentacji (`05_extract.py`)

Dla każdego modelu (`pre_s*`, `rand_s*`) i zbioru (`S_main`, `T`):

1. `model.eval()`, `torch.no_grad()`, partie po `extract.batch_pairs` par (32; pierwotnie 64 — na M1 8 GB 64 pary zajmują 3,3 GB pamięci MPS, 32 pary 1,1 GB; wynik nie zależy od partii, test `test_extract`; zmiana 2026-11-15, `e4-extract`). REF i ALT w jednym przebiegu modelu, dzięki czemu Δ przed wariantem wychodzi dokładnie 0.
2. Dla REF i ALT: `_, _, H = model(x, return_hidden=True)` → 7 tensorów `(B, 512, 256)`.
3. `Δ_l = H_l(ALT) − H_l(REF)` dla l = 0…6.
4. Pooling (oba liczymy zawsze):
   - **`down`** (główny, ustalony z góry): średnia `Δ_l[:, 256:512, :]` — reakcja modelu na mutację na wszystkich pozycjach, które ją „widzą”;
   - **`site`**: `Δ_l[:, 256, :]` — reakcja tylko w miejscu mutacji.
5. Zapis `features/<model_tag>/<set>_<pool>.npy`, kształt `(N, 7, 256)`, `float16`, kolejność = wiersze parquet; plus `meta.json` (checkpoint, git commit, data).

Kontrola: dla każdej warstwy `Δ_l[:, :256, :]` musi być = 0 (z dokładnością numeryczną) — test przyczynowości na prawdziwych danych. Próg 1e-4; przekroczenie przerywa ekstrakcję, a maksimum zapisujemy w `meta.json`. W tym samym przebiegu liczymy zero-shot LLR (§11.3) → `<zbiór>_llr.npy` `(N, 2)`: [LLR_site, LLR_seq], surowe (wynik do AUC = −LLR). Kolejność wierszy potwierdza `<zbiór>_ids.npy`.

Szacunek miejsca: 100 tys. wariantów × 7 × 256 × 2 B ≈ 360 MB na (model, zbiór, pooling).

---

## 11. Modele kontrolne i baseline'y (`baselines.py`)

### 11.1 Baseline 0 — kontekst trinukleotydowy
Cechy: one-hot (litera przed, REF, ALT, litera po) = 16 kontekstów × 4 REF × 3 ALT = **192** cechy. Mówi: „ile da się przewidzieć z samego typu zamiany i najbliższych sąsiadów”. Klasyfikator i protokół jak w §12.

### 11.2 Baseline 1 — k-mery
Cechy (konkatenacja):
- **Δ k-merów lokalnie:** dla okna 21 nt wokół wariantu (pozycje 246–266) liczba k-merów w ALT minus w REF, k = 3…6 → 64 + 256 + 1 024 + 4 096 = 5 440 cech (rzadkie);
- **skład okna:** częstości k-merów k = 1…4 w całym oknie REF (512 nt) → 340 cech.

Regresja logistyczna jak w §12 (z `StandardScaler(with_mean=False)` dla macierzy rzadkiej).

### 11.3 Zero-shot LLR (bez trenowania sondy)
Ze wstępnie wytrenowanego modelu, bez żadnych etykiet:
- `LLR_site = log p(ALT | x_<256) − log p(REF | x_<256)` — z logitów pozycji **255** (przewiduje literę 256);
- `LLR_seq = Σ_t log p(x_t^ALT | …) − Σ_t log p(x_t^REF | …)` po całym oknie.

Wynik = `−LLR` (mutacja „mniej prawdopodobna” dla modelu → bardziej podejrzana). AUC liczymy bezpośrednio. To pokazuje, ile „wie” sam model językowy, zanim dotkniemy etykiet.

### 11.4 Model losowy (Eksp. 2a)
`rand_s*` z §9.3, ta sama ekstrakcja i probing. Różnica `pre` − `rand` = wkład pretrainingu (H1).

---

## 12. Protokół sondowania — probing (`probe.py`)

Dla każdej kombinacji (model, warstwa l, pooling) oraz każdego baseline'u:

1. `X = features[:, l, :]` (float32), `y = label`, foldy = kolumna `fold` z `S_main`.
2. Dla k = 0…4: trening na foldach ≠ k, predykcja foldu k → **predykcje out-of-fold (OOF)** dla wszystkich wariantów.
3. Model: `Pipeline([StandardScaler(), LogisticRegression(C=C, class_weight="balanced", max_iter=2000)])`.
4. Dobór `C ∈ {1e-6, 1e-5, 1e-4, 0.001, 0.01, 0.1, 1}` (do 2026-11-15: `{0.001, 0.01, 0.1, 1}`; rozszerzenie = decyzja zespołu, plan analizy S_main D1 w dzienniku — optimum k-merów leżało poniżej starej krawędzi; liczba foldów z C na krawędzi siatki jest raportowana w `summary.csv`): wewnętrzna walidacja `GroupKFold(3)` po genach **tylko na foldach treningowych**, kryterium ROC-AUC. Jeśli za wolno: dobrać C dla `pre_s0`, potem użyć tych samych C (per warstwa) dla pozostałych modeli — zapisać w dzienniku.
5. Zapis: `results/probe/oof_<model>_<pool>_L<l>.parquet` (`variation_id, gene, label, fold, score`), `results/probe/summary.csv` (model, warstwa, pooling, AUC ± CI, macro-F1, PR-AUC, wybrane C).

Próg do F1 i macierzy pomyłek: `predict()` (0,5 przy zrównoważonych wagach klas).

**Dlaczego regresja logistyczna?** Celowo prosta: jeśli liniowa sonda potrafi odczytać klasę z reprezentacji, informacja *jest w modelu*. Silny klasyfikator mógłby sam „wymyślić” rozwiązanie i zafałszować wniosek.

---

## 13. Test czasowy i ochrona przed przeciekiem danych

### 13.1 Zasada
Etykiety 2026 dla zbioru T są **zaplombowane** od dnia budowy zbiorów do momentu, gdy predykcje są zapisane i zacommitowane.

### 13.2 Zabezpieczenia techniczne
- Etykiety leżą tylko w `data/sealed/`. SHA-256 pliku jest w `MANIFEST.json` (dowód, że plik się nie zmienił).
- Test `tests/test_sealed_access.py`: w całym `src/` i `scripts/` ścieżka `sealed` może wystąpić **tylko** w `02_build_variants.py` (zapis) i `09_evaluate_timetest.py` (odczyt).
- `CLAUDE.md` zabrania asystentowi AI otwierania tego katalogu.

### 13.3 Prerejestracja (`results/prereg.json`, dzień 14)
Decyzje podjęte **wyłącznie** na podstawie walidacji krzyżowej na `S_main`:

```json
{
  "primary_model": "pre_s0..s2 (średnia wyników 3 sond)",
  "layer": 4,
  "pooling": "down",
  "C": 0.01,
  "threshold": "predict() przy class_weight=balanced",
  "primary_metric": "ROC-AUC na T",
  "secondary": ["macro-F1", "PR-AUC"],
  "comparators": ["rand_s0..s2 (ta sama warstwa)", "baseline_trinuc", "baseline_kmer", "zero_shot_llr_seq"],
  "split": "gene-disjoint (S_main)",
  "git_commit": "...",
  "date": "2026-10-23"
}
```
(wartości `layer`, `C` powyżej to tylko przykład formatu.) Commit + tag `prereg`.

**Uzupełnienie 2026-11-24** (OpenSpec `e4-prereg`; plik: `results/prereg.json`, wersja czytelna `results/prereg.md`):
- Wartości z reguły D3 na `S_main`: warstwa **2**, pooling `down`, **C = 1**. C każdej metody = moda z foldów i seedów, remis → mniejsze.
- Komparator `rand` w hipotezie H1-T: ta sama warstwa (2); dodatkowo raportowany `rand` na własnej najlepszej warstwie (1).
- Hipotezy potwierdzające na T: **H3** (AUC > 0,5) i **H1-T** (główna > `rand`). Hipotezy **wtórne** z korektą Holma po 4: **W1** odczyt bezwzględny A3(`pre`) > trinuc, **W2** A3(`pre`) > A3(`rand`), **W3** trinuc + `pre` > trinuc + `rand`, **W4** AUC wyniku −LLR `seq` < 0,5 (znak z §11.3 bez zmian).
- Metoda główna z §10 (Δ, pooling `down`) pozostaje bez zmian; odczyt bezwzględny jest wyłącznie hipotezą wtórną.

### 13.4 Predykcje (`08_predict_timetest.py`)
1. Asercje przecieku (§17): brak wspólnych `variation_id` i genów między `S_main` a T.
2. Sondy wg `prereg.json` trenowane na **całym** `S_main`; predykcje dla T dla modelu głównego i wszystkich komparatorów.
3. Zapis `results/timetest/predictions.parquet` (`variation_id, score_<metoda>…`) → **commit + tag `predictions-sealed`**.

**Uzupełnienie 2026-11-24** (OpenSpec `e8-predict-t`; aneks: `results/prereg_addendum.json`, wersja czytelna `results/prereg_addendum.md`, tag `prereg-a1`). Aneks nie dodaje ani nie zmienia hipotez i nie zmienia `results/prereg.json`.
- C sond końcowych jest stałe — z `prereg.json`, bez ponownego wyboru; standaryzacja dopasowana tylko na zbiorze uczącym.
- Plik predykcji zawiera wyniki średnie i dla każdego seeda, predykcje binarne oraz kolumny analiz wrażliwości — ewaluacja (§13.5) niczego nie uczy i nie czyta cech.
- Przed predykcjami: próba generalna na `S_main` (ten sam kod przewiduje każdy fold ze stałym C; próg zgodności z walidacją krzyżową 0,010) i kontrole bez etykiet T z listą błędów zatrzymujących pracę.
- Błąd wykryty po odsłonięciu etykiet: wynik z otagowanych predykcji publikowany zawsze; poprawione predykcje — pod nowym tagiem, w sprawozdaniu oba wyniki.

### 13.5 Ewaluacja (`09_evaluate_timetest.py`)
Uruchamiany dopiero po tagu `predictions-sealed` (skrypt to sprawdza przez `git tag`). Liczy: AUC + CI (bootstrap po genach), test permutacyjny, ΔAUC główny vs każdy komparator (sparowany bootstrap), liczności VUS→B i VUS→P, macierz pomyłek. Zapis `results/timetest/metrics.json`, wykres F3.

### 13.6 Analizy wrażliwości (oznaczone jako dodatkowe)
- podział wariantowy zamiast genowego (geny T dozwolone w treningu, warianty T nie);
- pooling `site` zamiast `down`;
- tylko warianty z `stars ≥ 2`.

Nie zastępują wyniku głównego — raportujemy je obok.

**Uzupełnienie 2026-11-24** (`results/prereg.json`): analizy opisowe na T bez reguły decyzyjnej — trinuc + A3 vs trinuc; AUC wewnątrz genów i wewnątrz klas trinukleotydu (z liczbą grup mających obie klasy); wyniki pojedynczych seedów. Wszystko poza listą z prerejestracji ma w sprawozdaniu etykietę „eksploracyjne”.

**Uzupełnienie 2026-11-24, aneks nr 1** (`results/prereg_addendum.json`) — parametry trzech analiz powyżej: pooling `site` na warstwie 2 z C z reguły prerejestracji (`pre` 0,001, `rand` 0,1); „`stars ≥ 2`” = podzbiór T przy ewaluacji (gwiazdki 2026), bez dodatkowych predykcji; podział wariantowy = sondy uczone na całym `S_all` (81 579) z C z prerejestracji, dla metody głównej, `rand` na tej samej warstwie, trinuc i k-merów.

---

## 14. Metryki i statystyka (`metrics.py`)

### 14.1 Metryki
`roc_auc_score`, `average_precision_score` (PR-AUC), `f1_score(average="macro")`, `balanced_accuracy_score`, `confusion_matrix` — wszystko ze `sklearn.metrics`.

### 14.2 Przedziały ufności — bootstrap po genach
Losujemy **geny** ze zwracaniem (1 000 powtórzeń), bierzemy wszystkie warianty wylosowanych genów, liczymy AUC; CI 95% = percentyle 2,5 i 97,5. Po genach, bo warianty z jednego genu nie są niezależne. Powtórzenie, w którym wylosowano tylko jedną klasę (AUC nieokreślone), pomijamy; liczbę pominiętych raportujemy zawsze, a powyżej 5% kod ostrzega, że CI może być obciążony (decyzja zespołu 2026-11-14, `e3-metrics` D3).

### 14.3 Porównanie dwóch metod (H1 i komparatory)
Szczegóły dla H1 (agregacja 3 seedów wspólnym bootstrapem, krzywa po warstwach z jednoczesnym CI, L0 jako kontrola ujemna, podsumowania (i)/(ii), progi D5) — **plan analizy S_main** w `docs/dziennik.md` (2026-11-15, commit `4339faf`), implementacja `analysis.py`, `scripts/07b_layers_s.py`.
Sparowany bootstrap: w każdym powtórzeniu te same wylosowane geny dla obu metod → `ΔAUC`. Raport: średnia ΔAUC, CI 95%, p = 2 × min(udział ΔAUC ≤ 0, udział ΔAUC ≥ 0).

### 14.4 H2 (warstwy)
Wg planu analizy (D4): warstwa wybrana regułą D3 spośród 1–6 vs L0 osobno dla każdego seeda `pre`; wtórnie vs trinuc; korekta Holma. L0 = s(ALT) − s(REF) (12 wektorów, rząd 3).
Krzywa AUC vs warstwa (średnia z 3 seedów, pasmo CI). Formalnie: sparowany bootstrap warstwa najlepsza vs warstwa 0. Uwaga: wybór „najlepszej” warstwy na tych samych danych lekko zawyża różnicę — piszemy o tym w sprawozdaniu; uczciwą wartością jest wynik na T (warstwa wybrana przed odpieczętowaniem).

### 14.5 H3 — test permutacyjny
10 000 permutacji etykiet T; `p = (1 + #{AUC_perm ≥ AUC_obs}) / (1 + 10 000)`.

### 14.6 Raportowanie
Zawsze: wartość, CI 95%, liczność (warianty, geny, B/P). Liczby z 3 seedów: średnia ± odchylenie standardowe.

---

## 15. Mutageneza in silico (`10_mutagenesis.py`)

- Wybór 20 wariantów **po** ewaluacji T: 5 TP, 5 TN, 5 FP, 5 FN (z T; jeśli za mało — z OOF `S_main`). Lista w `results/mutagenesis/selected.csv`.
- Dla pozycji `j ∈ [206, 306]` (±50 wokół wariantu, bez 256) i każdej z 3 pozostałych liter `b`: wprowadź zmianę `j→b` **jednocześnie** w REF i ALT, policz cechy (§10) i wynik sondy głównej → `Δscore(j, b) = score' − score`.
- Mapa ciepła 3 × 100 na wariant (F6); dodatkowo krzywa `max_b |Δscore|` vs odległość od wariantu.
- Pamiętać o przyczynowości: zmiany za wariantem (`j > 256`) wpływają tylko na pozycje ≥ j — interpretujemy to ostrożnie.

---

## 16. Wyniki: tabele i wykresy

T2 i F1 generuje `scripts/07b_layers_s.py` (pełne liczby: `results/probe/h1_h2.json`).

| ID | Zawartość | Plik |
|---|---|---|
| T1 | lejek filtrów 2023/2026, liczności S_all, S_main, T, liczba genów | `results/tables/T1_data.csv` |
| T2 | probing na S_main: model × warstwa × pooling, AUC ± CI, F1, PR-AUC | `results/tables/T2_probe.csv` |
| T3 | test czasowy: wszystkie metody, AUC ± CI, p, ΔAUC | `results/tables/T3_timetest.csv` |
| F1 | **AUC vs warstwa** (pre: 3 seedy ± CI; rand; baseline'y jako linie poziome) — główny wykres projektu | `results/figures/F1_layers.png` |
| F2 | krzywe ROC na S_main: najlepsza warstwa vs baseline'y | `F2_roc_S.png` |
| F3 | test czasowy: ROC na T + histogram AUC z permutacji z zaznaczonym AUC obserwowanym | `F3_timetest.png` |
| F4 | macierze pomyłek (S_main, T) | `F4_confusion.png` |
| F5 | krzywe uczenia (train/val loss, 3 seedy) | `F5_learning_curve.png` |
| F6 | mapy wrażliwości mutagenezy | `F6_mutagenesis_<id>.png` |

Wykresy: `matplotlib`, PNG 300 dpi + PDF, opisy osi po polsku, liczność w tytule lub podpisie.

**Uzupełnienie 2026-11-24** (OpenSpec `e9-evaluate-t`, `e10-mutagenesis-figures`): tabela testu czasowego ma nazwę **T7** (`results/tables/T7_timetest.csv`), bo T3–T6 zajęły eksperymenty eksploracyjne E4–E7 (`T3_combined`, `T4_finetune`, `T5_stage0`, `T6_abs_readout`). Komplet wykresów F1–F6 jest w `results/figures/`; F6 obejmuje także wykres zbiorczy `F6_mutagenesis_summary` z kontrolą na modelu losowym.

---

## 17. Testy automatyczne (`tests/`)

| Plik | Co sprawdza |
|---|---|
| `test_genome.py` | kodowanie ACGTN, małe litery, długość chr1, odczyt pozycji z VCF (1-based) |
| `test_clinvar.py` | parser na ręcznym VCF (10 wierszy): każdy filtr F1–F10, normalizacja CLNSIG, gwiazdki |
| `test_windows.py` | `ref_window[256] == ref`, ALT różni się tylko na 256, brak N, obsługa końca chromosomu |
| `test_model.py` | kształty, liczba parametrów 4,5–5,5 mln, **przyczynowość** (zmiana pozycji 300 nie zmienia logitów/stanów < 300), przeuczenie 1 partii |
| `test_train_resume.py` | 20 kroków ciągiem == 10 + wznowienie + 10 (na CPU, mały model) |
| `test_extract.py` | `Δ[:, :, :256] ≈ 0`, kształt `(N, 7, 256)` |
| `test_metrics.py` | bootstrap na danych syntetycznych (AUC=1 → CI=[1,1]; losowe → CI zawiera 0,5), permutacje |
| `test_leakage.py` | brak wspólnych ID i genów S_main ∩ T; foldy rozłączne genowo |
| `test_sealed_access.py` | ścieżka `sealed` tylko w dozwolonych skryptach (§13.2) |

`pytest` musi przechodzić przed każdym commitem na gałąź `main`.

---

## 18. Konfiguracja i powtarzalność

`configs/default.yaml`:

```yaml
data:
  chroms: ["1","2","3","4","5","6","7","8","9","10","11","12","13","14","15","16","17","18","19","20","21","22","X"]
  window: 512
  var_index: 256
  min_stars: 1
  n_folds: 5
  fold_seed: 0
model:
  vocab_size: 5
  ctx_len: 512
  n_layer: 6
  n_head: 8
  d_model: 256
  d_ff: 1024
  dropout: 0.0
train:
  batch_size: 64
  micro_batch: 16      # akumulacja gradientu: 4 × 16 = 64
  steps: 16000
  smoke_steps: 800
  lr: 6.0e-4
  min_lr: 6.0e-5
  warmup: 500
  weight_decay: 0.1
  betas: [0.9, 0.95]
  grad_clip: 1.0
  eval_every: 500
  ckpt_every: 1000
  val_windows: 2000
  val_seed: 12345
  rc_prob: 0.5
  seeds: [0, 1, 2]
baselines:             # §11.2 (dodane 2026-11-15, e3-baselines; wartości bez zmian)
  local_flank: 10      # okno 21 nt (pozycje 246–266)
  delta_k: [3, 6]
  comp_k: [1, 4]
extract:
  batch_pairs: 32      # §10 (dodane 2026-11-15, e4-extract)
probe:
  C_grid: [1.0e-6, 1.0e-5, 1.0e-4, 0.001, 0.01, 0.1, 1.0]   # plan analizy D1 (2026-11-15)
  inner_folds: 3
  max_iter: 2000
stats:
  n_boot: 1000
  n_perm: 10000
  boot_seed: 0
```

Zasady:
- każdy skrypt przyjmuje `--config` i zapisuje obok wyników `meta.json` (config, `git rev-parse HEAD`, data, urządzenie, wersje bibliotek);
- żadnych „magicznych liczb” w kodzie — wszystko z configu;
- tagi Git: `data-v1`, `prereg`, `predictions-sealed`, `v1.0`;
- `scripts/run_all.sh` odtwarza cały potok od `data/raw/` (wymóg regulaminu: kod źródłowy + procedura uruchomienia).
  **Uzupełnienie 2026-11-24** (decyzja zespołu, OpenSpec `e11-docs-release`): `run_all.sh` nie powstał. Pełny potok trwa ok. 32 h, a pliki prerejestracji i predykcji są celowo chronione przed nadpisaniem, więc procedurą uruchomienia jest tabela kroków w `README.md` (sekcja 3).

---

## 19. Słowniczek

| Termin | Znaczenie |
|---|---|
| SNV | wariant pojedynczego nukleotydu — zamiana jednej litery DNA |
| missense | zamiana litery w części kodującej genu, która zmienia jeden aminokwas w białku |
| germline | wariant dziedziczny (obecny we wszystkich komórkach), w odróżnieniu od somatycznego (np. w guzie) |
| VUS | wariant o niepewnym znaczeniu klinicznym |
| B / P | benign (łagodny) / pathogenic (chorobotwórczy); tu łącznie z „likely” |
| review status / gwiazdki | poziom wiarygodności klasyfikacji w ClinVar (0–4) |
| VariationID | stały identyfikator wariantu w ClinVar — łączy wydania 2023 i 2026 |
| REF / ALT | litera w genomie wzorcowym / litera po mutacji |
| GRCh38 | aktualny genom referencyjny (wzorcowy zapis DNA człowieka) |
| Transformer / GPT | sieć neuronowa ucząca się zależności w sekwencji; GPT przewiduje kolejny element |
| przyczynowość (causal) | pozycja *t* widzi tylko pozycje wcześniejsze |
| pretraining | wstępna nauka na samym DNA (przewidywanie kolejnej litery), bez etykiet |
| reprezentacja / stan ukryty | wektor liczb, którym model opisuje daną pozycję na danej warstwie |
| strumień rezydualny | „główny tor” danych w Transformerze, do którego każdy blok dodaje swoją poprawkę |
| probing (sondowanie) | sprawdzanie prostym klasyfikatorem, jaka informacja jest w reprezentacji danej warstwy |
| regresja logistyczna | najprostszy model liniowy rozdzielający dwie grupy |
| k-mer | fragment DNA długości k (np. 3-mer „ACG”) |
| odwrotny komplement | sekwencja drugiej nici DNA (A↔T, C↔G, w odwrotnej kolejności) |
| LLR | log-iloraz prawdopodobieństw: o ile model „bardziej oczekuje” litery REF niż ALT |
| OOF | predykcje out-of-fold — każdy wariant oceniony przez sondę, która go nie widziała |
| ROC-AUC | prawdopodobieństwo, że losowy wariant P dostanie wyższy wynik niż losowy B (0,5 = losowo, 1 = idealnie) |
| PR-AUC | pole pod krzywą precyzja–czułość, ważne przy niezrównoważonych klasach |
| macro-F1 | średnia F1 obu klas — nie faworyzuje klasy liczniejszej |
| bootstrap | wielokrotne losowanie ze zwracaniem, by oszacować niepewność wyniku |
| test permutacyjny | porównanie wyniku z wynikami przy losowo przemieszanych etykietach |
| przeciek danych (data leakage) | sytuacja, w której informacja z danych testowych trafia do treningu i sztucznie zawyża wynik |
| prerejestracja | zapisanie decyzji analitycznych przed zobaczeniem wyników testu |
| checkpoint | zapisany stan modelu w trakcie treningu |
| MPS | akcelerator GPU w komputerach Apple, obsługiwany przez PyTorch |
