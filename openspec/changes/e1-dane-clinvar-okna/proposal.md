## Why

Etap E0 dał nam zakodowany genom GRCh38 (23 chromosomy, 3 031 042 417 nt) i dwa zweryfikowane
wydania ClinVar: archiwalne `clinvar_20230107.vcf.gz` (1 577 987 rekordów) i bieżące
`clinvar_20261004.vcf.gz` (4 588 517 rekordów). Z tych surowych plików nie da się jeszcze nic
policzyć — brakuje warstwy, która wyciągnie z nich warianty missense, odsieje śmieci według
jawnych reguł i zbuduje zbiory do uczenia sond oraz do testu czasowego.

Etap E1 jest wąskim gardłem całego projektu: na jego wyniku (`S_main`, `T`, okna DNA) opierają się
wszystkie trzy hipotezy, a punkt kontrolny **K1** (15.10) wymaga ≥ ~95% wariantów zgodnych
z genomem i znanych liczności klas. Dodatkowo tu i tylko tu powstaje **plomba** na etykietach 2026 —
raz źle zrobiona, unieważnia Eksperyment 3, bo nie da się już udowodnić, że nikt nie zaglądnął
w przyszłość.

## What Changes

- **Parser ClinVar w czystym Pythonie** (`clinvar.py`): strumieniowe czytanie `gzip`, wyciąganie
  sześciu pól INFO (`CLNSIG`, `CLNREVSTAT`, `CLNVC`, `MC`, `ORIGIN`, `GENEINFO`), normalizacja
  klasyfikacji do B/P/VUS i przeliczenie `CLNREVSTAT` na gwiazdki 0–4. Bez pysam/cyvcf2.
- **Dziesięć filtrów F1–F10** z licznikiem odrzuceń na każdym kroku („lejek”) — w tym kontrola
  zgodności litery REF z genomem i wymóg, by całe okno 512 nt mieściło się w chromosomie i nie
  zawierało N.
- **Dwie drogi wykonania o identycznym wyniku**: czytelna, pracująca na `DataFrame`
  (`parse_clinvar_vcf` + `apply_filters`, używana w testach i do eksploracji) oraz strumieniowa
  (`parse_and_filter`, jedyna wykonalna dla 4,6 mln rekordów). Równoważność obu jest testowana.
- **Zbiory wariantów** (`02_build_variants.py`): `S_all` (B/P z 2023), `T` (historyczne VUS
  przeklasyfikowane do 2026), `S_main` (`S_all` bez genów obecnych w `T`) i foldy
  `StratifiedGroupKFold` po genach.
- **Plomba na etykietach 2026**: `data/sealed/T_labels_SEALED.parquet` + jego SHA-256
  w `MANIFEST.json`. `T_ids.parquet` jest celowo bez etykiet, a skrypt wypisuje **wyłącznie**
  łączną liczność `T`, nigdy podziału na klasy.
- **Okna DNA** (`windows.py`, `03_build_windows.py`): `windows_S.npy`, `windows_T.npy` (N×512,
  uint8) i `alt_S.npy`, `alt_T.npy` (N, uint8); okno ALT powstaje w locie, nie jest zapisywane.
- **Raport jakości** `results/qc/data_report.md` (lejek, liczności klas, liczba genów, top 20 genów,
  rozkład po chromosomach, % niezgodności REF) oraz `results/qc/manual_check_100.csv` — próbka
  100 wariantów z linkami do ClinVar do kontroli ręcznej przez zespół.
- **Bardzo dużo testów**: `test_clinvar.py` (każdy filtr osobno, normalizacja, gwiazdki,
  równoważność obu dróg), `test_windows.py` (pozycja wariantu, krawędzie chromosomu, N),
  `test_leakage.py` (brak wspólnych ID i genów `S_main` ∩ `T`, foldy rozłączne genowo).

## Capabilities

### New Capabilities

- `clinvar-parsing`: parsowanie ClinVar VCF bez bibliotek kompilowanych, normalizacja `CLNSIG`
  do klas B/P/VUS, przeliczanie `CLNREVSTAT` na gwiazdki, filtry F1–F10 wraz z lejkiem odrzuceń.
- `variant-datasets`: budowa `S_all`, `T`, `S_main`, podział na foldy rozłączne genowo
  oraz zaplombowanie etykiet 2026 wraz z zapisem ich SHA-256 do manifestu.
- `dna-windows`: wycinanie okien 512 nt z wariantem na indeksie 256, para REF/ALT, obsługa
  krawędzi chromosomu i okien z N.
- `data-quality-report`: raport jakości danych (lejek, liczności, rozkłady) i losowa próbka
  100 wariantów z linkami do ClinVar do kontroli ręcznej.

### Modified Capabilities

Brak — `openspec/specs/` jest pusty, E1 nie zmienia żadnych istniejących wymagań.

## Impact

**Nowy kod:** `src/wyrocznia/clinvar.py`, `src/wyrocznia/windows.py`,
`scripts/02_build_variants.py`, `scripts/03_build_windows.py`,
`tests/test_clinvar.py`, `tests/test_windows.py`, `tests/test_leakage.py`.

**Zmiany w istniejącym kodzie:** `configs/default.yaml` (parametry E1, jeśli zabraknie),
`data/MANIFEST.json` (pole `sealed_labels_sha256` wypełnia `02_build_variants.py`),
`CLAUDE.md` + `docs/dziennik.md` (migawka stanu i wpis).

**Nowe artefakty danych** (poza repo): `data/processed/{S_all,S_main,T_ids}.parquet`,
`funnel_2023.csv`, `funnel_2026.csv`, `windows_{S,T}.npy`, `alt_{S,T}.npy`,
`data/sealed/T_labels_SEALED.parquet`.

**Zależności:** żadnych nowych — `pandas`, `pyarrow`, `numpy`, `scikit-learn` są
w `requirements.txt`. `StratifiedGroupKFold` wymaga scikit-learn ≥ 1.0 (mamy ≥ 1.3).

**Ryzyka:** (1) zbiór `T` może wyjść za mały (< ~300) — plan przewiduje wtedy wcześniejsze
wydanie archiwalne, co po E0 jest zmianą jednej linii w configu (`data.clinvar_archive_year`);
(2) `S_main` < 30% `S_all` po wykluczeniu genów `T` — wymaga wpisu w dzienniku i policzenia
wariantu bez wykluczenia jako analizy wrażliwości (§13.6); (3) naruszenie plomby — pilnuje
tego `tests/test_sealed_access.py`, który dopuszcza słowo `sealed` wyłącznie w
`02_build_variants.py` i `09_evaluate_timetest.py`.
