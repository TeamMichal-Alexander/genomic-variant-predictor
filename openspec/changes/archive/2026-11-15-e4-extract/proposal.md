## Why

E2 (sześć modeli) i E3 (metryki, sonda, baseline'y, `07_probe.py`) są gotowe. Żeby odpowiedzieć na
H1 (czy pretraining pomaga) i H2 (która warstwa), trzeba z każdego modelu wyciągnąć reakcję na
mutację: różnicę stanów ukrytych ALT − REF w każdej warstwie (TECHNICAL §10). W tym samym przebiegu
modelu liczą się logity, więc od razu dostajemy zero-shot LLR (§11.3) — ile „wie” sam model
językowy, bez żadnej sondy i etykiet. Bez ekstrakcji `07_probe.py` nie ma czego sondować dla modeli.

## What Changes

- **Nowy moduł `src/wyrocznia/extract.py`:**
  - wczytanie modelu z checkpointu (config z checkpointu, kontrola zgodności z `configs/default.yaml`,
    kontrola, że trening `pre_*` jest kompletny);
  - dla partii par (REF, ALT): jeden przebieg modelu na REF i ALT razem, `Δ_l = H_l(ALT) − H_l(REF)`
    dla l = 0…6, pooling **`down`** (średnia Δ z pozycji 256–511) i **`site`** (Δ na pozycji 256);
  - **kontrola przyczynowości na prawdziwych danych:** max |Δ| na pozycjach 0–255 (musi być ≈ 0);
  - **zero-shot LLR:** `LLR_site` (logity pozycji 255) i `LLR_seq` (suma log p po całym oknie),
    zgodnie z §11.3.
- **Nowy skrypt `scripts/05_extract.py`:** dla wybranych modeli (domyślnie `pre_s0…s2`,
  `rand_s0…s2`) i zbiorów (`S_main`, `T`) zapis `features/<model>/<zbiór>_{down,site}.npy`
  (`(N, 7, 256)` float16), `<zbiór>_llr.npy` (`(N, 2)`: site, seq), `<zbiór>_ids.npy`, `meta.json`
  (checkpoint, SHA-256 checkpointu, krok, git commit, max |Δ| przed wariantem, czas).
- **Config:** nowa sekcja `extract.batch_pairs: 32`. §10 mówi „partie po 64 pary”; pomiar na M1 8 GB:
  64 pary = 3,3 GB pamięci MPS, 32 pary = 1,1 GB i szybciej na parę. Wynik nie zależy od wielkości
  partii (test) — to decyzja wykonawcza jak `micro_batch`, zapisana w dzienniku i §10.
- **Uruchomienie** ekstrakcji dla 6 modeli × 2 zbiory (≈ 20 min na MPS).

**Poza zakresem:** sondowanie warstw i wykres F1 (następna zmiana E4: `e4-probe-layers`, H1/H2),
ewaluacja AUC zero-shot LLR (tamże), mutageneza (§15), predykcje dla T (§13.4).

## Capabilities

### New Capabilities

- `representation-extraction`: ekstrakcja reakcji modelu na mutację (Δ ALT − REF z warstw 0–6,
  pooling `down`/`site`), kontrola przyczynowości, zero-shot LLR i ich zapis dla `S_main` i `T`.

### Modified Capabilities

(brak; `probe-runs` już obsługuje format `(N, 7, 256)` i plik `<zbiór>_ids.npy`)

## Impact

- **Nowy kod:** `src/wyrocznia/extract.py`, `scripts/05_extract.py`, `tests/test_extract.py`
  (z §17: `Δ[:, :, :256] ≈ 0`, kształt `(N, 7, 256)`).
- **Config:** `+ extract.batch_pairs`; `TECHNICAL.md` §10 (zdanie o partii) i §18.
- **Dysk:** `features/` (gitignore): na model ≈ 2 × (36 893 + 7 303) × 7 × 256 × 2 B ≈ 317 MB,
  razem ≈ 1,9 GB.
- **Zależności:** brak nowych.
- **Dane:** czyta `checkpoints/`, `data/processed/{S_main,T_ids}.parquet`, `windows_*.npy`,
  `alt_*.npy`; nigdy `data/sealed/`.
