# Dziennik projektu — Wyrocznia DNA

Zasada: **data · co zrobiono · decyzje i ich powód**. Wpisy dopisujemy na końcu,
starych nie przepisujemy. Każde użycie narzędzi AI odnotowujemy (napiszemy o tym
otwarcie w sprawozdaniu). Jeśli kod rozjedzie się z `TECHNICAL.md`, decyzja i jej
powód lądują tutaj (TECHNICAL, zasada nadrzędna).

---

## 2026-10-10 · dzień 1 — E0 Start

**Zrobione**
- Repozytorium GitHub (prywatne): `TeamMichal-Alexander/genomic-variant-predictor`.
- Struktura katalogów wg TECHNICAL §3, `.gitignore` (`data/`, `checkpoints/`, `features/`).
- `requirements.txt` wg §2, środowisko Python 3.11 (`.venv`).
- `configs/default.yaml` — wszystkie parametry z §18.
- `src/wyrocznia/utils.py`: `get_device()` (cuda → mps → cpu), `set_seed()`, `load_config()`,
  `write_meta()`, `sha256_file()`, `record_download()`.
- `src/wyrocznia/genome.py`: kodowanie A=0, C=1, G=2, T=3, N=4, strumieniowy parser FASTA,
  zapis `data/genome/<chrom>.npy`.
- `scripts/00_download.sh` (pobranie + manifest) i `scripts/01_prepare_genome.py`.
- Testy: `tests/test_genome.py`, `tests/test_utils.py`, `tests/test_sealed_access.py`.
- `data/MANIFEST.json` — szkielet ze źródłami; sumy SHA-256 uzupełnia `00_download.sh`.

**Decyzje**
- *Config dostał sekcję `paths`* (ponad §18). Powód: skrypty nie mogą mieć ścieżek
  wpisanych na sztywno, a §18 wymaga, by wszystko szło z configu.
- *Nazwy chromosomów normalizujemy, ucinając przedrostek `chr`.* Powód: genom bierzemy
  z Ensembl (nazwy `1`, `2`, …, `X` — zgodne z ClinVar VCF), ale gdyby ktoś podał plik
  z UCSC (`chr1`), kodowanie nie powinno się po cichu wysypać.
- *Kodowanie idzie przez plik tymczasowy, nie przez pamięć.* Powód: długości chromosomu
  nie znamy przed końcem rekordu FASTA, a chr1 ma ~249 mln liter — nie chcemy
  trzymać go w RAM dwukrotnie.
- *Zapisywanie wydania ClinVar pod nazwą z nagłówka `##fileDate`* (`clinvar_YYYYMMDD.vcf.gz`).
  Powód: plik na serwerze NCBI nazywa się zawsze `clinvar.vcf.gz` i zmienia się co tydzień —
  z nazwy pliku musi być widać, które wydanie mamy.
- *`tests/test_sealed_access.py` powstał już w dniu 1*, choć plomby jeszcze nie ma.
  Powód: strażnik ma istnieć, zanim pojawi się rzecz do pilnowania.
- *Pobieranie danych robi człowiek, nie asystent AI* — pliki mają kilka GB, a archiwalne
  wydanie ClinVar trzeba wybrać ręcznie z katalogu archiwum.

**Narzędzia AI:** Claude Code (Opus) — szkielet repozytorium, `utils.py`, `genome.py`,
`01_prepare_genome.py`, `00_download.sh`, testy E0. Kod przegląda druga osoba z zespołu.

**Do zrobienia / otwarte**
- [ ] Pobrać genom GRCh38 i oba wydania ClinVar → `data/raw/`, uruchomić `00_download.sh`,
      zacommitować uzupełniony `data/MANIFEST.json`.
- [ ] Wpisać tutaj dokładną nazwę archiwalnego pliku ClinVar ze stycznia 2023
      (np. `clinvar_20230107.vcf.gz`) i jego `##fileDate`.
- [ ] Uruchomić `01_prepare_genome.py` i wpisać długości chromosomów + udział N
      (kontrola: chr1 = 248 956 422 nt, N w chr1 < 10%).
- [ ] Każdy członek zespołu: `pytest -q` na własnym komputerze — zapisać wynik i system.
