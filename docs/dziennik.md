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
- [x] ~~Pobrać dane do `data/raw/`~~ — pierwsza próba, pliki ucięte (patrz wpis niżej).
- [x] Nazwy wydań ClinVar ustalone: archiwalne **`clinvar_20230107.vcf.gz`** (`##fileDate=2023-01-07`
      — pierwsze wydanie ze stycznia 2023, zgodnie z §4), bieżące **`clinvar_20261004.vcf.gz`**
      (`##fileDate=2026-10-04`).
- [ ] Pobrać dane **ponownie i w całości** (patrz wpis z 14:30), uruchomić `00_download.sh`,
      zacommitować uzupełniony `data/MANIFEST.json`.
- [ ] Uruchomić `01_prepare_genome.py` na pełnym genomie i wpisać tu długości chromosomów
      oraz udział N.
- [ ] Każdy członek zespołu: `pytest -q` na własnym komputerze — zapisać wynik i system.

---

## 2026-10-10 (14:30) · dzień 1 — pierwsza próba pobrania danych: pliki ucięte

**Co się stało.** Do `data/raw/` trafiły trzy pliki danych (rozpakowane, bez `.gz`) + dwa `.md5`.
Wszystkie trzy okazały się **niekompletne**:

| Plik | Co w nim jest | Co powinno być |
|---|---|---|
| `Homo_sapiens.GRCh38.dna.primary_assembly.fa` | 253 MB, **tylko chromosom 1** (kompletny) | ~3,1 GB, 1–22, X, Y, MT + scaffoldy |
| `clinvar_20261004.vcf` | 6 kB, **0 wariantów** (sam nagłówek) | ~2 GB, >1 mln wariantów |
| `clinvar_20230107.vcf` | 65 kB, **198 wariantów** (wszystkie z chr1, do pozycji 939 398) | ~1,5 GB, >1 mln wariantów |

Pliki `.md5` z NCBI potwierdzają, że nazwy wydań są wybrane **poprawnie**
(`clinvar_20230107.vcf.gz`, `clinvar_20261004.vcf.gz`) — problem jest tylko z kompletnością pobrania.
Sum md5 nie dało się sprawdzić, bo odnoszą się do archiwów `.gz`, a pliki były już rozpakowane.

**Decyzje**
- *Pliki źródłowe trzymamy w `.gz` i nie rozpakowujemy ich ręcznie.* Powód: archiwum gzip ma
  w sobie sumę kontrolną, więc `gzip -t` natychmiast wykrywa obcięcie. Po rozpakowaniu tracimy
  i tę kontrolę, i możliwość sprawdzenia md5 z NCBI. Ucięty plik jest groźniejszy niż brak pliku:
  nic się nie wysypie, a wyniki byłyby policzone na ułamku danych.
- *`00_download.sh` dostał trzystopniową kontrolę kompletności* i **nie dopisuje do manifestu
  pliku, który jej nie przeszedł**: (1) `gzip -t` + md5 z NCBI, (2) FASTA musi zawierać wszystkie
  chromosomy z configu, (3) VCF musi mieć ≥ 100 000 wierszy danych. Powód: ten błąd ma wyłapywać
  skrypt, a nie człowiek patrzący na rozmiar pliku.
- *Skrypt najpierw szuka plików lokalnie* (również rozpakowanych) i tylko ich brak uruchamia
  pobieranie. Powód: dane pobiera człowiek, często przez przeglądarkę; skrypt ma je sprawdzić,
  a nie ściągać 0,9 GB po raz drugi.
- *`MANIFEST.json` zostaje na razie pusty.* Powód: manifest jest dowodem „na tych bajtach
  policzyliśmy wyniki" — wpisanie do niego pliku, o którym wiemy, że jest ucięty, zepsułoby
  jego jedyną funkcję.
- *Zakodowaliśmy chromosom 1, mimo że reszty brakuje.* Powód: w tym pliku chr1 jest kompletny,
  więc to darmowy test potoku na prawdziwych danych.

**Wynik kontroli z §5 (prawdziwe dane, nie syntetyczne):** chr1 = **248 956 422 nt** — zgadza się
co do nukleotydu z wartością oczekiwaną; udział N = **7,42%** (próg: < 10%). Kodowanie 6 sekund.
Dzięki temu `test_real_chr1_length_and_n_fraction` przestał być pomijany: `pytest -q` → **31 passed**.

**Narzędzia AI:** Claude Code (Opus) — diagnoza ucięcia plików, kontrole w `00_download.sh`,
przeniesienie danych do `data/raw/`.

## 2026-10-10 · dzień 2 — E0 zakończony: kompletne dane

**Co zrobiono.** Usunięto ucięte kopie i pobrano ponownie archiwa źródłowe bez rozpakowywania:
`Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz`, `clinvar_20230107.vcf.gz` oraz
`clinvar_20261004.vcf.gz`. Skrypt `00_download.sh` potwierdził `gzip -t`, md5, obecność
chromosomów 1–22 i X oraz odpowiednio `1 577 987` i `4 588 517` wierszy VCF. Manifest został
uzupełniony poprawnymi SHA-256 i datami wydań.

Uruchomiono `01_prepare_genome.py`: zakodowano 23 chromosomy, razem `3 031 042 417 nt`,
udział N `3,95%`. `pytest -q` → **31 passed**.

**Decyzja.** W `00_download.sh` ograniczono wykrywanie bieżącego ClinVaru do nazw `clinvar_2026*`,
żeby archiwum 2023 nie mogło zostać omyłkowo wpisane jako wydanie bieżące. Pierwsze uruchomienie
zatrzymało się na macOS z `python: command not found`; kolejne wykonano w projektowym `.venv`.

**Narzędzia AI:** GitHub Copilot — walidacja, poprawka selektora wydania, uruchomienie potoku,
testy i aktualizacja dokumentacji. Dane pobrano przez `curl` w terminalu.

**Kontrola niezależna (Claude Code).** Przeliczone SHA-256 wszystkich trzech archiwów zgadzają się
z manifestem (3/3). Suma długości 23 chromosomów = **3 031 042 417 nt**, czyli dokładnie znana
wartość GRCh38 dla chr1–22 + X; chr1 = 248 956 422 nt, chrX = 156 040 895 nt. Najwyższy udział N
ma **chr22 (22,9%)** — to spodziewane (krótkie ramię akrocentryczne nie jest zsekwencjonowane);
filtr F9 (okno bez N) i tak odrzuci warianty z tych okolic.

**Dwie poprawki w `00_download.sh` po przeglądzie:**
- *Rok wydania archiwalnego przeniesiony do configu* (`data.clinvar_archive_year: 2023`), a wybór
  pliku do przetestowanej funkcji `find_clinvar_files()` w `utils.py`. Powód: `clinvar_2026*`
  naprawiało realny błąd (mój wzorzec `clinvar_20[2-9][0-9]*` łapał też archiwum z 2023), ale
  zostawiało rok wpisany w kodzie — skrypt przestałby działać w 2027. Teraz w skrypcie nie ma
  żadnego roku: archiwalne wydanie rozstrzygamy pierwsze, a bieżącym jest każdy inny plik
  ClinVar. Dodatkowo §4 przewiduje awaryjne przejście na wydanie ze stycznia 2022 — po tej
  zmianie to jedna linia w configu plus wpis w dzienniku, a nie zmiana kodu.
- *Wybór interpretera*: skrypt bierze `\.venv/bin/python`, a w razie braku `python3`, potem
  `python`. Powód: pierwsze uruchomienie padło na `python: command not found` — na macOS samo
  `python` zwykle nie istnieje, a skrypt nie powinien wymagać wcześniejszego `activate`.
  Sprawdzone przez uruchomienie w `env -i` z minimalnym `PATH`.

`pytest -q` → **36 passed** (5 nowych testów `find_clinvar_files`, m.in. przełączenie roku na 2022,
pomijanie plików `.md5` i pierwszeństwo `.gz` nad wersją rozpakowaną).

**Decyzja porządkowa:** katalogi `.claude/` (komendy i skille OpenSpec) oraz `openspec/config.yaml`
commitujemy. Powód: to konfiguracja narzędzi, nie dane prywatne ani maszynowo-specyficzne
(nie ma `settings.local.json`), a regulamin wymaga oddania kodu wraz z procedurą uruchomienia.
