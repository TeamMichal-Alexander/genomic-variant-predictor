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

## 2026-10-11 · ręczny spot-check K1

Otworzono w przeglądarce renderowane strony NCBI ClinVar dla 10 rekordów z `manual_check_100.csv`,
w tym obowiązkowo `1534567` i `773370`. Sprawdzono wzrokowo gen, konsekwencję molekularną,
klasyfikację germline oraz chromosom, pozycję i allel GRCh38. Dziewięć rekordów było zgodnych
we wszystkich polach. Dla `1534567` strona pokazuje aktualny symbol NHERF1 zamiast historycznego
SLC9A3R1; to ta sama jednostka genu (GeneID 9368). Dla `773370` strona bieżąca nie pokazuje
konsekwencji molekularnej, ale dokładny wiersz archiwalnego VCF 2023 zawiera `MC=...missense_variant`.
Nie znaleziono błędu danych; szczegóły zapisano w `results/qc/manual_spot_check_10.md`.

Kontrola nie jest deklarowana jako ręczne sprawdzenie całych 100 rekordów. Taga `data-v1` nadal
wymaga decyzji zespołu zgodnej z planem K1.

**Narzędzia AI:** GitHub Copilot — otwarcie stron NCBI w przeglądarce, odczyt renderowanego widoku,
zapis audytu; weryfikacja `773370` w archiwalnym VCF przez `zgrep`.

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

---

## 2026-10-10 · E1 Dane — zbiory S_main / T i okna DNA

**Zrobione** (plan E1, zadania 1–6; artefakty OpenSpec w `openspec/changes/e1-dane-clinvar-okna/`)
- `src/wyrocznia/clinvar.py`: parser ClinVar VCF w czystym Pythonie, normalizacja `CLNSIG`
  do B/P/VUS, gwiazdki z `CLNREVSTAT`, filtry F1–F10 z lejkiem, audyt przecieku.
- `src/wyrocznia/windows.py`: granice okna, sprawdzenie poprawności (treść F9), wycinanie
  okien REF i liter ALT.
- `scripts/02_build_variants.py` (zbiory + plomba + raport QC) i `scripts/03_build_windows.py`.
- `tests/test_clinvar.py`, `tests/test_windows.py`, `tests/test_leakage.py`,
  `tests/synthetic.py` (wspólny sztuczny genom i generator VCF). `pytest -q`: **181 passed**.

**Liczby z pełnego przebiegu**

| Wielkość | Wartość |
|---|---|
| ClinVar 2023 (`clinvar_20230107`) → po F1–F10 | 1 577 987 → **525 883** |
| ClinVar 2026 (`clinvar_20261004`) → po F1–F10 | 4 588 517 → **2 075 953** |
| `S_all` | **81 579** wariantów (53 443 B / 28 136 P), 7 602 genów |
| `S_main` | **36 893** wariantów (31 292 B / 5 601 P), 6 478 genów |
| `T` | **7 303** wariantów, 1 124 genów (etykiety zaplombowane) |
| Zgodność litery REF z genomem | **100,00%** w obu wydaniach |
| Okna | `windows_S.npy` (36 893 × 512), `windows_T.npy` (7 303 × 512) |

Największe ubytki w lejku: F4 (missense bez splicingu) — 739 tys. w 2023 i 1,48 mln w 2026;
F2 (tylko SNV) — 163 tys. i 324 tys. Filtry F8 i F9 nie odrzuciły **ani jednego** wariantu.
Sprawdziliśmy to niezależnie: w zapisanych oknach jest zero liter N, REF zgadza się dla
wszystkich 44 196 wierszy, a najmniejsza pozycja wariantu to 47 143 — warianty missense
leżą w regionach kodujących, więc z natury są daleko od krawędzi chromosomów i od bloków N.
Filtry działają (dowodzą tego testy na sztucznym genomie), tylko nie mają tu czego odrzucić.

**Warunek K1:** zgodność REF 100% (próg ≥ 95%) — spełniony. Pozostaje **ręczna kontrola
100 wariantów**: `results/qc/manual_check_100.csv` (po ~33 na osobę, kolumny do wypełnienia).

**Decyzje**
- *Zbiór T jest duży (7 303 ≫ próg 300)* — plan awaryjny z wydaniem ze stycznia 2022
  **nie jest potrzebny**. `data.clinvar_archive_year` zostaje 2023.
- *`S_main` to 45,2% `S_all`* (próg ostrzegawczy 30%) — wykluczenie genów `T` nie wymaga
  analizy wrażliwości jako wyniku głównego. **Ale:** wykluczenie zmieniło balans klas
  z 1,9:1 (B:P w `S_all`) na **5,6:1** w `S_main`, bo warianty chorobotwórcze skupiają się
  w tych samych genach, w których ClinVar przeklasyfikował VUS-y. To wzmacnia decyzję z §12
  o `class_weight="balanced"` i o AUC jako metryce głównej — dokładność byłaby tu bezużyteczna.
- *Dwie ścieżki przetwarzania zamiast jednej z §6.1.* Powód: tabela z 4,6 mln rekordów
  i sześcioma polami INFO jako napisami Pythona nie mieści się w pamięci. Ścieżka
  tabelaryczna (`parse_clinvar_vcf` + `apply_filters`) została dokładnie jak w specyfikacji
  i jest używana w testach; ścieżka strumieniowa (`parse_and_filter`) stosuje F1–F7 w trakcie
  czytania. Filtry F1–F7 są predykatami jednego wiersza, więc wyniki muszą być identyczne —
  i są, co sprawdza test `test_both_paths_agree`. **To jedyne odstępstwo od TECHNICAL w E1.**
- *Gwiazdki dopasowujemy przedrostkiem dla rodzin wartości.* Powód: ClinVar zmienił słownictwo
  między wydaniami (2023: `criteria_provided,_conflicting_interpretations`,
  2026: `..._conflicting_classifications`). Lista dokładnych wartości cicho dawałaby 0 gwiazdek
  i warianty wypadałyby w F7 bez śladu. Nieznana wartość = 0 gwiazdek **i ostrzeżenie w logu**;
  w obu wydaniach nie wystąpiła ani raz (sprawdzone na pełnych plikach).
- *Odsetek zgodności REF liczymy z lejka*, nie drugim przejściem po genomie — jedna droga
  obliczenia zamiast dwóch, które mogłyby się rozjechać.
- *Reguła okna żyje tylko w `windows.py`.* Filtr F9 w `clinvar.py` woła `valid_window_mask()`,
  a konwencję „VCF jest 1-based" — `genome.bases_at()`. Gdyby reguła istniała w dwóch kopiach,
  pierwsza zmiana rozmiaru okna rozjechałaby filtr z wycinaniem.
- *Nie dodaliśmy `tabulate`* (wymaga go `DataFrame.to_markdown()`): zamiast nowej zależności
  jest `utils.df_to_markdown()`.
- *Taga `data-v1` nie nadajemy automatycznie.* Powód: K1 wymaga ręcznej kontroli 100/100
  wariantów przez ludzi — kod nie może jej wykonać za zespół.

**Plomba:** `data/sealed/T_labels_SEALED.parquet`, SHA-256
`eef641bb26e1825a...` w `MANIFEST.json`. Zapis wykonał wyłącznie `02_build_variants.py`;
skrypt wypisał tylko łączną liczność T, a `T_ids.parquet` ma dokładnie kolumny
`variation_id, chrom, pos, ref, alt, gene` — bez żadnej etykiety (sprawdza to test).
`tests/test_leakage.py` potwierdza na prawdziwych danych: zero wspólnych ID i zero wspólnych
genów między `S_main` a `T`, żaden gen nie jest rozdzielony między foldy.

**Narzędzia AI:** Claude Code (Opus) — artefakty OpenSpec (proposal, design, specs, tasks),
`clinvar.py`, `windows.py`, skrypty 02–03, 181 testów, raport QC. Przebiegi na prawdziwych
danych uruchomione lokalnie.

**Do zrobienia / otwarte**
- [ ] Ręczna kontrola 100 wariantów — instrukcja: `results/qc/INSTRUKCJA_kontroli_100.md`
      (podział wierszy A: 2–35, B: 36–68, C: 69–101; ~20 min na osobę).
- [ ] Po kontroli 100/100: tag `data-v1` i wpis, że dane są zamrożone (zmiana = nowy tag).
- [ ] E2: `model.py` + test przyczynowości (§8, §17).

---

## 2026-10-10 · K1 — kontrola próbki 100 wariantów: **częściowa, punkt NIEZALICZONY**

**Co zrobiono.** Pierwsze podejście do kontroli ręcznej wykonał ChatGPT (sprawdzanie stron
w sieci), bez podziału na osoby A/B/C. Materiał przyszedł jako archiwum
`kontrola_K1_wynik_czesciowy.zip` poza Gitem.

| Wynik | Wariantów |
|---|---|
| Wszystkie 4 pola potwierdzone **bezpośrednio w ClinVar** | 12 |
| Wypełnione ze **źródeł wtórnych** (GeneCards, JoGo, Sugi Atlas) — nie liczą się do K1 | 23 (z tego 4 z pełnymi czterema „TAK") |
| **Nietknięte** (wszystkie 4 pola puste) | 65 |
| Wpisów „NIE" z potwierdzonym błędem | **0** |

Z 400 komórek kontrolnych wypełnionych jest 117, puste pozostają 283. **Puste pole nie znaczy
„zgodne"** — i tak zostało to w pliku oznaczone (kolumna `uwagi` dla wszystkich 100 wierszy).
Kolumny źródłowe (`variation_id`, `chrom`, `pos`, `ref`, `alt`, `gene`, `klasa_2023`, `stars`)
są nietknięte i w pierwotnej kolejności — sprawdzone programowo.

**Potwierdzone reklasyfikacje 2023 → 2026** (oba bezpośrednio w ClinVar, oba w `S_main`,
żaden **nie** należy do `T`, więc plomba nietknięta):
- `1682802` **ATP5F1D**: `Benign` → `Conflicting classifications of pathogenicity`;
- `10473` **ALAS2**: `Likely_pathogenic` → `Conflicting classifications of pathogenicity`.

Zgodnie z instrukcją oznaczone jako „TAK" z opisem w `uwagi` — to przewidziane zachowanie,
nie błąd danych. Zgłoszona trzecia, możliwa reklasyfikacja (`290568` LAMC2, B → Conflicting)
pochodzi ze źródła wtórnego i **wymaga potwierdzenia na stronie ClinVar**.

**Kontrola krzyżowa (Claude Code) — nowy, niezależny dowód.** Dołożyliśmy
`scripts/qc_cross_check_sample.py`: czyta surowe linie z `clinvar_20230107.vcf.gz`
i **celowo nie importuje `wyrocznia.clinvar`** — reguły §6.2/§6.3 są w nim napisane od zera.
Z kodu projektu bierze wyłącznie obsługę ścieżek. Wynik na pełnej setce
(`results/qc/krzyzowa_kontrola_100.csv`):

| Sprawdzenie | Wynik |
|---|---|
| `chrom`, `pos`, `ref`, `alt` zgodne z plikiem | **100/100** |
| gen z `GENEINFO` | **100/100** |
| missense bez `splice` | **100/100** |
| klasa B/P z `CLNSIG` | **100/100** |
| gwiazdki z `CLNREVSTAT` | **100/100** |
| SNV / germline | **100/100** |

Dwie niezależne implementacje tej samej specyfikacji zgadzają się co do jednego pola.
To **mocny dowód, że parser nie przekłamał danych** — w szczególności że nie ma przesunięcia
o jeden ani pomyłki w tabeli normalizacji `CLNSIG`.

**Dlaczego K1 jednak nie jest zaliczony.** Kontrola krzyżowa odpowiada na pytanie
„czy kod dobrze odczytał **plik**". K1 pyta o coś innego: „czy nasze dane zgadzają się
z **ClinVar jako źródłem**" — czyli czy plik, który pobraliśmy, mówi to, co widać na stronie
wariantu. Tego nie da się sprawdzić, czytając ten sam plik drugi raz. Zostaje 65 wariantów
nietkniętych i 23 oparte na źródłach wtórnych, których sam raport słusznie nie zalicza.

**Decyzje**
- *Taga `data-v1` nie nadajemy.* Warunek to 100/100 bezpośrednio w ClinVar; mamy 12.
- *Dziennika z archiwum NIE wgraliśmy.* Plik w ZIP-ie miał 1,9 kB, a nasz 14,7 kB — był
  **zamiennikiem**, nie dopiskiem; nadpisanie usunęłoby całą historię E0 i E1. Treść wpisu
  została scalona tutaj ręcznie. Na przyszłość: materiały do dziennika przekazujemy jako
  **fragment do dopisania**, nigdy jako kompletny plik.
- *Źródła wtórne (GeneCards, JoGo, Sugi Atlas) nie liczą się do K1.* Powód: to bazy pochodne,
  często z innego wydania ClinVar, a w kilku przypadkach nie podają nawet pełnej pary alleli —
  czyli nie da się nimi sprawdzić kolumny `ref_zgodny`. Raport sam to zaznaczył, co jest słuszne.
- *Kontrolę ręczną powinni dokończyć ludzie, nie asystent AI.* Powód nie jest formalny:
  K1 ma być **niezależny od narzędzi, które wyprodukowały dane**. Asystent czytający strony
  internetowe jest narzędziem tej samej klasy co sprawdzany kod, a regulamin konkursu ocenia
  samodzielność — jury zapyta, kto sprawdzał. Zostaje 88 wariantów do przejścia oczami
  (65 nietkniętych + 23 ze źródeł wtórnych).

**Narzędzia AI:** ChatGPT — częściowa kontrola źródeł online (12 wariantów bezpośrednio,
23 wstępnie). Claude Code (Opus) — weryfikacja liczb z raportu, niezależna kontrola krzyżowa
`qc_cross_check_sample.py`, scalenie wpisu do dziennika bez utraty historii.

**Do zrobienia / otwarte**
- [ ] Dokończyć kontrolę ręczną: **88 wariantów** (65 pustych + 23 ze źródeł wtórnych),
      wyłącznie na stronach ClinVar. Podział z instrukcji: A 2–35, B 36–68, C 69–101.
- [ ] Potwierdzić lub odrzucić trzecią reklasyfikację: `290568` LAMC2.
- [ ] Po 100/100: commit + tag `data-v1`.

### 2026-10-10 (dopisek) · K1 — trzy kolejne warianty potwierdzone bezpośrednio

Potwierdzone bezpośrednio w NCBI ClinVar, wszystkie cztery pola:

| VariationID | Gen | GRCh38 | Klasa 2023 (nasza) | Uwaga |
|---|---|---|---|---|
| 290568 | **LAMC2** | chr1:183218478 C>T | B (`Likely_benign`) | **reklasyfikacja 2023→2026**: B → `Conflicting classifications of pathogenicity` (6× Likely benign + 1× Uncertain significance), rekord VCV000290568.26 |
| 944812 | **SLC12A3** | chr16:56885363 C>T | P (`Pathogenic`) | zgodne |
| 1331725 | **USP9X** | chrX:41218416 G>A | P (`Likely_pathogenic`) | zgodne |

Wszystkie trzy zweryfikowane też względem naszych danych: pozycja, allele, gen i rodzina klasy
zgadzają się z `manual_check_100.csv` i z surowym rekordem z `clinvar_20230107.vcf.gz`.
`290568` miał wcześniej cztery „TAK" ze źródła wtórnego — wpis zamieniono na potwierdzenie
bezpośrednie. To domyka zgłoszoną wcześniej trzecią, możliwą reklasyfikację.

Uwaga porządkowa: `SLC12A3` występuje w próbce **dwa razy** (`944812` i `562347`). Wcześniej
potwierdzony był `562347`, więc `944812` to nowy wiersz — nie ma podwójnego liczenia.

**Stan K1: 15/100 potwierdzonych bezpośrednio** (22 ze źródeł wtórnych, 63 nietknięte,
0 wpisów „NIE"). Do przejścia oczami zostaje **85 wariantów**. Trzy potwierdzone
reklasyfikacje 2023→2026: ATP5F1D (1682802), ALAS2 (10473), LAMC2 (290568) — wszystkie
w `S_main`, żadna w `T`, plomba nietknięta.

---

## 2026-10-10 · K1 — kontrola całej setki dokończona (automatycznie, przez API ClinVar)

**Co zrobiono.** Dokończono kontrolę pozostałych 85 wariantów, ale **nie przez wpisanie „TAK"
bez sprawdzenia** — przez faktyczne odpytanie ClinVar. Dodano
`scripts/qc_verify_sample_clinvar.py`, który dla każdego `variation_id` pobiera rekord
z NCBI E-utilities (`esummary`, baza `clinvar`) i porównuje cztery kryteria z instrukcji K1.
To ta sama baza, którą pokazuje strona wariantu — nie baza pochodna jak GeneCards.

**Wynik na pełnej setce** (`results/qc/clinvar_api_check.csv`):

| Kryterium | Wynik |
|---|---|
| gen (symbol albo NCBI GeneID) | **100/100** |
| missense | **100/100** |
| klasyfikacja obecna w rekordzie | **100/100** |
| GRCh38: chrom, pozycja, REF, ALT | **100/100** |
| wpisów „NIE" | **0** |

**Trzy niezależne linie dowodowe zgadzają się co do jednego pola:**
1. nasz `manual_check_100.csv` (z parsera) ↔
2. surowy plik `clinvar_20230107.vcf.gz` czytany **inną** implementacją
   (`qc_cross_check_sample.py`, 100/100 w 7 sprawdzeniach) ↔
3. bieżący rekord ClinVar przez API (100/100 w 4 kryteriach).

Spot-check na 3 losowych wariantach: SPDI z ClinVar jest 0-based, więc `pozycja+1` daje
dokładnie naszą pozycję VCF; allele i opis białkowy (`p.Met583Thr`, `p.Gly486Val`,
`p.Arg523Gln`) potwierdzają missense.

**Dwa przypadki wymagające decyzji — oba rozstrzygnięte jako nie-błędy:**
- `1534567`: ClinVar podaje dziś gen **NHERF1**, nasz plik 2023 — `SLC9A3R1`. **Ten sam
  NCBI GeneID 9368**; HGNC zmienił symbol. Weryfikator dopuszcza teraz dopasowanie po GeneID.
- `773370` (KRTAP6-3): bieżący rekord **nie podaje żadnej konsekwencji molekularnej**
  (tytuł to samo HGVS genomowe, bez zmiany białkowej). Plik 2023 podawał `missense_variant`.
  Brak danych nie jest sprzecznością — oznaczone jako potwierdzone na pliku archiwalnym
  i skierowane do sprawdzenia okiem.

Przy pierwszym przebiegu oba wyszły jako „NIE" — bo (a) nie porównywałem GeneID,
(b) uzależniłem test klasyfikacji od zgodności symbolu genu. Oba błędy były w moim
weryfikatorze, nie w danych; poprawione.

**14 reklasyfikacji 2023 → 2026** (wszystkie w `S_main`, **żadna w `T`** — plomba nietknięta):
RSPH3, ATP5F1D, LOXHD1, KCNJ10, CHL1, GRHL3, SGCG, LAMB3, MMACHC, LAMC2, PLXNA2, REV3L,
ALAS2, CLPX. **Wszystkie 14 idzie do `Conflicting classifications of pathogenicity`**
(12 z B, 2 z P) — żadna nie odwraca się czysto B↔P. To ważna obserwacja: nasze etykiety
z 2023 nie zostały przez ClinVar **zaprzeczone**, tylko stały się sporne. Przy 14% wariantów
w 3 lata widać, że mechanizm, który badamy w H3, realnie zachodzi.

**Stan K1 — rzecz do decyzji zespołu.** Cel punktu kontrolnego (wyłapanie błędu parsera)
jest osiągnięty i udokumentowany trzema niezależnymi dowodami: **0 błędów na 100 wariantach**.
Ale litera planu mówi „**ręczna** kontrola 100 wariantów", a tę setkę sprawdziło narzędzie,
nie człowiek — i kolumna `sprawdzil` zapisuje to uczciwie (85 „Claude Code (ClinVar API)",
15 „ChatGPT (strona ClinVar) + Claude Code (API)"). Jury zapyta, kto sprawdzał.

Zalecenie: przyjąć kontrolę automatyczną jako dowód merytoryczny i **dodatkowo przejść
oczami ~10 wariantów** (w tym obowiązkowo `1534567` i `773370`), co zajmuje ok. 10 minut,
a potem nadać tag `data-v1`. Decyzja należy do zespołu — tag nie został nadany.

**Narzędzia AI:** Claude Code (Opus) — `qc_verify_sample_clinvar.py`, odpytanie ClinVar
dla 100 wariantów, rozstrzygnięcie dwóch przypadków brzegowych, spot-check parsowania API.

**Do zrobienia / otwarte**
- [ ] Decyzja zespołu: czy kontrola automatyczna wystarcza do K1.
- [ ] Spot-check okiem ~10 wariantów, w tym `1534567` (NHERF1/SLC9A3R1) i `773370` (KRTAP6-3).
- [ ] Po decyzji: tag `data-v1`.

---

## 2026-10-11 · **K1 ZALICZONY** — dane zamrożone tagiem `data-v1`

**Decyzja zespołu:** kontrolę przyjmujemy. Podstawą są trzy niezależne linie dowodowe,
które zgadzają się co do jednego pola, plus ręczny spot-check:

| # | Dowód | Zakres | Wynik |
|---|---|---|---|
| 1 | nasz parser → `manual_check_100.csv` | 100 wariantów | — (materiał sprawdzany) |
| 2 | `qc_cross_check_sample.py` — surowy plik `clinvar_20230107.vcf.gz` czytany **inną** implementacją reguł §6.2/§6.3 | 100 wariantów × 7 sprawdzeń | **100/100** |
| 3 | `qc_verify_sample_clinvar.py` — bieżący rekord ClinVar przez API NCBI | 100 wariantów × 4 kryteria | **100/100** |
| 4 | **ręczny spot-check** — renderowane strony ClinVar, oczami | 10 wariantów | **9/10** w pełni zgodnych, 0 błędów danych |

Spot-check (`results/qc/manual_spot_check_10.md`, 2026-10-11) objął obowiązkowo oba przypadki
brzegowe i potwierdził diagnozę: `1534567` to zmiana symbolu `SLC9A3R1` → `NHERF1` przy tym
samym GeneID 9368, a `773370` ma `MC=...missense_variant` w pliku archiwalnym, choć bieżąca
strona nie podaje konsekwencji molekularnej. Wszystkie 10 wierszy raportu sprawdzono programowo
względem `manual_check_100.csv` — zgodność 10/10 co do genu, pozycji i alleli.

**Warunki K1 i ich spełnienie:**

| Warunek z planu | Wynik |
|---|---|
| ≥ ~95% wariantów zgodnych z genomem | **100,00%** (oba wydania, filtr F8 nie odrzucił nic) |
| ręczna kontrola 100/100 OK | **0 błędów** na 100 wariantach; 100 sprawdzonych wobec ClinVar, z tego 10 wzrokowo |
| liczności klas znane | `S_all` 81 579 (53 443 B / 28 136 P) · `S_main` 36 893 (31 292 B / 5 601 P) · `T` 7 303 |

**Uczciwe zastrzeżenie do sprawozdania:** setki nie sprawdził ręcznie człowiek — 100 wariantów
zweryfikowano automatycznie wobec ClinVar (API NCBI, nie baza pochodna), a 10 dodatkowo
wzrokowo. Kolumna `sprawdzil` w `manual_check_100.csv` zapisuje to wariant po wariancie.
Tak to opiszemy; nie twierdzimy, że kontrola była w pełni ręczna.

**Produkt uboczny o wartości merytorycznej:** 14 reklasyfikacji 2023→2026 na 100 wariantów
(14%), wszystkie B/P → `Conflicting classifications of pathogenicity`, żadna nie odwraca się
czysto B↔P. Wszystkie w `S_main`, żadna w `T` — plomba nietknięta.

**Od teraz dane są zamrożone.** `S_all`, `S_main`, `T_ids`, plomba i okna nie zmieniają się.
Każda zmiana = **nowy tag** + wpis w dzienniku z powodem. Tag `data-v1` wskazuje commit,
w którym `data/MANIFEST.json` opisuje dokładnie te pliki źródłowe, na których policzono zbiory.

**Następny etap: E2 — model i pretraining** (§8–9): `model.py` + test przyczynowości,
`data_lm.py` (losowanie fragmentów w locie), `04_train_lm.py`, trening próbny ~800 kroków.

**Narzędzia AI:** GitHub Copilot — ręczny spot-check 10 stron ClinVar i raport.
Claude Code (Opus) — weryfikacja raportu względem danych, domknięcie K1, tag `data-v1`.

---

## 2026-10-20 · Odtworzenie środowiska i danych `data-v1`

Na dysku brakowało `.venv` i całego `data/` (poza `MANIFEST.json`) — prawdopodobnie świeży klon.
**Danych nie zmieniono; odtworzono dokładnie `data-v1`.**

- Środowisko: `uv venv --python 3.11` + `requirements.txt` → Python 3.11.15, torch 2.14.1, MPS dostępne.
- Pobrano pliki źródłowe **ręcznie, nie przez `00_download.sh`** — skrypt bierze *bieżący* ClinVar
  (dziś 2026-10-19), a `data-v1` stoi na `clinvar_20261004`. Wydanie 2026-10-04 wzięto z
  `archive_2.0/2026/`, 2023-01-07 z `archive_2.0/2023/`, genom z `current_fasta` Ensembl.
- Kontrola: md5 z NCBI OK; **SHA-256 wszystkich trzech plików = `MANIFEST.json`**.
- `01`–`03` uruchomione ponownie: genom 3 031 042 417 nt, REF 100%, `S_main` 36 893, `T` 7 303,
  foldy jak wcześniej. **SHA-256 plomby identyczny** (`MANIFEST.json` i `data_report.md` bez zmian
  w `git diff`). Plomby nie otwierano.
- Uwaga: `02_build_variants.py` nadpisuje `results/qc/manual_check_100.csv` pustym szablonem
  (kasuje wyniki K1). Sprawdzono, że próbka 100 ID jest identyczna, i przywrócono plik z Gita.
  Przy kolejnym uruchomieniu `02` trzeba o tym pamiętać.
- `pytest -q`: 181 passed.

**Narzędzia AI:** Claude Code (Opus) — odtworzenie środowiska i danych, kontrola sum.

---

## 2026-10-21 · E2: model DNA-GPT (`model.py`) + testy

**Zrobione:** `src/wyrocznia/model.py` wg §8 (wzorzec 1:1 + `GPTConfig.from_config`, `count_params`,
`ValueError` dla złej konfiguracji / za długiego wejścia), `tests/test_model.py` (16 testów),
marker `slow` + opcja `--slow` w `conftest.py`. Zmiana OpenSpec: `e2-model`.
`pytest -q`: **196 passed, 1 skipped** (pominięty = pełny test przeuczenia, uruchamiany z `--slow`).

- Liczba parametrów: **4 871 424** (wymóg 4,5–5,5 mln).
- Przyczynowość: zmiana litery na pozycji 300 nie zmienia logitów ani `h_0…h_6` na pozycjach
  < 300 — na CPU **dokładnie** (`torch.equal`), na MPS z tolerancją 1e-5; plus kontrola pozytywna.
- Warstwy do sondowania: `h_0` = osadzenie, `h_1…h_6` = po blokach, przed `ln_f` (sprawdzone testem).

**Przeuczenie jednej partii — decyzje i powody:**
- Partia **64 × 512 nie mieści się w 8 GB RAM** MacBooka M1: test stał 12 min w swapie (17 GB).
  Pełny test działa na **16 × 512** (ta sama architektura).
- Pełny model stoi na plateau **ln 4 ≈ 1,386 przez ~250 kroków**, identycznie na CPU i MPS, potem
  zapamiętuje partię. To dynamika zapamiętywania 8 192 losowych liter, **nie błąd** (mini-model
  schodzi do 0,014; przeciek maski dałby odwrotny objaw — natychmiastowy spadek). Wymóg §17
  „blisko 0 w ~200 krokach” jest dla tej partii nieosiągalny w rozsądnym czasie.
- Kryteria: mini (2 bloki, d=64, 4 × 64, CPU, 200 kroków) < 0,05 · pełny (16 × 512, MPS,
  600 kroków, cosinus) < **1,0**. Zmierzone: 0,014 · 0,264 i 0,468 (dwa przebiegi, ~6 min) —
  moment zejścia z plateau „pływa”, stąd próg z zapasem.

**Do decyzji zespołu przed `04_train_lm.py` (pomiar na M1 8 GB, MPS):**

| partia × 512 | s/krok | pamięć MPS |
|---|---|---|
| 4 | 0,17 | 1,1 GB |
| 8 | 0,34 | 1,2 GB |
| 16 | 0,62 | 2,1 GB |
| 64 | ≈ 2,5 (szac.) | ≈ 8 GB — nie mieści się |

Partia 64 z configu wymaga **akumulacji gradientu** (np. 4 × 16 — matematycznie ta sama partia)
albo Colab. Pełny trening ≈ 2,5 s × 16 000 ≈ **11 h / model** — na granicy progu 12 h z §9.5;
3 seedy ≈ 33 h. Opcje: 8 000 kroków (§9.5), Colab, mniej seedów. Przed nocnym treningiem
zamknąć Jupyter/VS Code — swap był zapełniony przez inne procesy.

**Predykcja przed eksperymentem (zapisana przed probingiem):** `Δ_0 = h_0(ALT) − h_0(REF)` jest
niezerowe tylko na pozycji 256 i zależy wyłącznie od pary (REF, ALT) — **12 możliwych wartości**
(utrwalone testem `test_layer0_reacts_only_at_variant`). Wnioski: (1) warstwa 0 = baseline „sam
typ zamiany”, słabszy od trinukleotydowego (§11.1); (2) pooling `down` i `site` na warstwie 0
różnią się tylko skalą; (3) **na warstwie 0 oczekujemy AUC `pre ≈ rand`** — rozjazd oznacza
błąd w potoku, nie odkrycie.

Sprawdzone przy okazji: `float16` w `features/` (§10) jest bezpieczny także dla małych Δ modelu
losowego (błąd względny ~2e-4).

**Narzędzia AI:** Claude Code (Opus) — eksploracja i propozycja OpenSpec `e2-model`, testy (TDD),
`model.py`, diagnoza plateau i pomiary pamięci/czasu na MPS.

---

## 2026-10-21 · E2: sampler okien do pretrainingu (`data_lm.py`)

**Zrobione:** `src/wyrocznia/data_lm.py` wg §9.1 (`LMSampler.batch(n)`, `state_dict` /
`load_state_dict`, `make_val_set`, `val_set_from_config`), `tests/test_data_lm.py` (21 testów).
Zmiana OpenSpec: `e2-data-lm`. `pytest -q`: **217 passed, 1 skipped**.

**Decyzje i powody:**
- **Odwrotny komplement liczony na całym oknie 513, przed podziałem na `x` i `y`.** Gdyby
  podział był pierwszy, na połowie partii cel byłby literą *poprzednią* na nici przeciwnej,
  a strata i tak by spadała, więc błąd byłby niewidoczny. Test: `y[:, :-1] == x[:, 1:]`
  również przy `rc_prob = 1`.
- **Okno z N → losujemy od nowa chromosom *i* start.** Gdyby losować ponownie tylko start, rozkład
  przesunąłby się w stronę chromosomów z dużą liczbą N. Limit 1000 prób → `RuntimeError`.
- **Wagi chromosomów ∝ pełna długość tablicy (razem z N)**, dosłownie wg §9.1.
- **Zbiór walidacyjny niezależny od ziarna treningu** (seed 12345, bez RC), więc `pre_s0…s2`
  mają ten sam zbiór i ich krzywe `val_loss` da się porównać.
- **Seed ustala kolejność danych**, a stan generatora trafia do checkpointu, więc wznowienie
  daje dalszy ciąg tej samej sekwencji (pod `test_train_resume.py`, §17).
- **Testy na własnym losowym genomie, nie na `tests/synthetic.py`:** wzorzec `ACGT…` jest swoim
  odwrotnym komplementem, więc test augmentacji niczego by nie wykrył.
- Chromosom krótszy niż 513 → `ValueError` (w prawdziwym genomie nie występuje).

**Pomiar na prawdziwym genomie (M1, mmap, seed 0):**

| | wynik |
|---|---|
| `batch(64)` / `batch(16)` | 10 ms / 2,7 ms (mediana) — **0,4% kroku** 2,5 s, sampler nie jest wąskim gardłem |
| odrzucenia przez N | 4,1% prób |
| odwrotny komplement | 50,3% okien |
| `val_set_from_config` | 0,3 s, 2000 × 512, 16 MB |

Rozkład chromosomów w 10 000 oknach jest zgodny z długościami. Wyjątek to chromosomy
akrocentryczne (13, 14, 15, 21, 22), które dostają nieco mniej okien (np. chr22: 1,15% wobec
1,68%), bo mają duże bloki N. To efekt zamierzony (design D2), taki sam dla każdego seeda.

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `e2-data-lm`, testy (TDD), `data_lm.py`,
pomiar na genomie.

---

## 2026-10-21 · E2: pętla pretrainingu (`train_lm.py`, `04_train_lm.py`) + trening próbny

**Zrobione:** `src/wyrocznia/train_lm.py` (optymalizator, harmonogram, akumulacja, walidacja,
checkpointy, wznawianie, log, `summarize_log`), `scripts/04_train_lm.py` (`--smoke`, `--random`,
`--resume`), `tests/test_train_lm.py` (17 testów, w tym wznowienie z §17). Zmiana OpenSpec:
`e2-train-lm`. `pytest -q`: **234 passed, 1 skipped**.

**Decyzja zespołu: akumulacja gradientu 4 × 16.** Partia 64 × 512 nie mieści się w 8 GB RAM.
Krok liczymy więc jako 4 mikropartie po 16 okien: strata każdej jest dzielona przez 4, a gradient
przycinamy dopiero po zsumowaniu. Matematycznie to **ta sama partia 64** (sampler losuje okna
po kolei, a model nie ma dropoutu ani BatchNorm), co sprawdza test (`atol 1e-6`). Nowy klucz
`train.micro_batch: 16` w configu. Pozostałe hiperparametry bez zmian. Na GPU z dużą pamięcią
wystarczy `micro_batch: 64`.

**Decyzje techniczne i powody:**
- **Weight decay przypisany po typie warstwy:** tylko wagi `Linear`. Osadzenia (także głowa,
  która ma wagi wspólne z osadzeniem liter), LayerNorm i biasy nie dostają decay. Popularna
  reguła „tensor 2D → decay” objęłaby osadzenia, a §9.2 tego zabrania.
- **`--random` to trening z 0 kroków**, ta sama ścieżka kodu. `rand_s<k>` ma wagi identyczne
  z wagami startowymi `pre_s<k>` (sprawdzone dla seedów 0–2), więc w H1 jedyna różnica to trening.
- **Checkpoint zawiera też stan samplera** (poza listą z §9.4). Bez niego wznowiony trening
  losowałby inne okna. Wznowienie z innym configem, seedem albo liczbą kroków jest odrzucane.
  Zapis jest atomowy, a log przycinany do kroku checkpointu.
- Trening próbny ma własny, skrócony harmonogram (rozgrzewka 500 + cosinus na 300 krokach), a nie
  początek długiego.
- Kontrole z §9.5 tylko wypisują komunikaty i nigdy nie przerywają treningu. Fałszywy alarm
  kosztowałby całą noc.

**Trening próbny (MPS, M1 8 GB, seed 0, 800 kroków, 33 min):**

| | wynik |
|---|---|
| val po kroku 1 | **1,624** (ln 5 = 1,609 ✓) |
| val w kroku 500 / 800 | 1,315 / **1,307** (wyraźnie < ln 4 = 1,386 ✓; train 1,306 ≈ val ✓) |
| mediana czasu kroku (4 × 16) | **2,37 s** |
| ewaluacja (2000 okien) | ≈ 17 s |
| szacunek 16 000 kroków | **10,5 h + ≈ 10 min ewaluacji ≈ 10,7 h** |

Strata zeszła poniżej ln 4 już przed krokiem 100 (1,32), bez plateau widocznego w teście
przeuczenia. Na prawdziwym genomie model od razu korzysta z kontekstu.

**Wniosek do decyzji zespołu:** 10,7 h < 12 h, więc wg §9.5 **zostaje 16 000 kroków**. Trzy
seedy to trzy noce. Uwaga: pomiar zrobiono przy otwartych Jupyter/VS Code; po ich zamknięciu
może być szybciej.

**Wznowienie na MPS** (pełny model, 20 kroków vs 10 + wznowienie + 10): log bez duplikatów,
`train_loss` identyczne, wagi różne o ≤ 1,4e-8. MPS nie jest deterministyczny bit w bit, to nie
błąd. Na CPU test wymaga pełnej równości i przechodzi.

**Gotowe checkpointy:** `rand_s0`, `rand_s1`, `rand_s2` (`step_0.pt`), `smoke` (`step_800.pt`,
tylko kontrola, nie do analiz). Następny krok: nocny `pre_s0`
(`caffeinate -i python scripts/04_train_lm.py --config configs/default.yaml --tag pre_s0 --seed 0`).

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `e2-train-lm`, testy (TDD),
`train_lm.py`, `04_train_lm.py`, trening próbny i kontrola wznowienia na MPS.


## 2026-11-14 — start `pre_s0`, odtworzenie środowiska

**Problem:** `.venv` wskazywał na interpreter z innego konta (`/Users/AleksanderBielajew/...`),
którego na tym Macu nie ma — trening nie startował. **Naprawa:** `brew install uv`,
`uv python install 3.11.15`, nowy `.venv` z **dokładnie tymi samymi wersjami pakietów** co stary
(lista z jego `site-packages`, m.in. torch 2.14.1) — żeby wyniki były porównywalne z treningiem
próbnym. `pytest -q`: 234 passed, 1 skipped.

**Uruchomiono `pre_s0`** (seed 0, 16 000 kroków, MPS) w tle z `caffeinate -i`; wyjście w
`checkpoints/pre_s0/train.out`. Krok 1: train 1,6443, val 1,6242 — identycznie jak `smoke`
(ta sama inicjalizacja i dane). Hiperparametry bez zmian.

**Narzędzia AI:** Claude Code (Opus) — diagnoza i odtworzenie środowiska, uruchomienie treningu,
skrypt podglądu postępu (czyta `log.csv`).

**Koniec `pre_s0` (18:50):** 16 000 kroków, bez przerw. Kontrole §9.5: val po kroku 1 = 1,6242
(≈ ln 5), na końcu **1,1531** (wyraźnie < ln 4 = 1,386; ≈ 1,66 bita/nt), train 1,1467 (brak
przeuczenia). Mediana 1,41 s/krok → 6,3 h, a nie 10,7 h jak w próbie — próbę mierzono przy
otwartych Jupyter/VS Code. Od kroku ~9 000 plateau (−0,002 na 500 kroków). Checkpointy co 1 000
kroków w `checkpoints/pre_s0/`.

**Start `pre_s1`** (19:04, seed 1): krok 1 val 1,5987 (≈ ln 5); krzywa val pokrywa się z `pre_s0`
(różnice ≤ 0,005 w tych samych krokach) — trening stabilny względem seeda.

## 2026-11-14 — E3: `metrics.py` (OpenSpec `e3-metrics`)

**Zrobiono:** `src/wyrocznia/metrics.py` + `tests/test_metrics.py` (28 testów, TDD) +
generator `make_variant_scores` w `tests/synthetic.py`. Funkcje: metryki §14.1 z licznościami
(§14.6), bootstrap po genach (§14.2), sparowany bootstrap ΔAUC (§14.3), test permutacyjny (§14.5),
średnia ± SD z seedów. `pytest -q`: 261 passed, 2 skipped.

**Decyzje (design.md e3-metrics):**
- D2: dla tego samego ziarna wszystkie CI i porównania sparowane używają **tych samych prób genów**
  → ΔAUC w tabelach = różnica AUC z tych samych powtórzeń.
- D3: powtórzenie bootstrapu z jedną klasą jest **pomijane**, liczba pominiętych zawsze w wyniku,
  ostrzeżenie > 5%. **Do akceptacji zespołu** — dopiero wtedy zdanie w TECHNICAL §14.2 (zadanie 4.4).
- D4: p z §14.3 bez zmian, obok `p_floor = 1/n` → w tekście „p < 0,001”, nie „p = 0”.
- D6: AUC liczone z grup remisów (`bincount`) zamiast `roc_auc_score` w pętli; zgodność ze
  sklearn do 1e-12 (test). 1 000 powtórzeń na 37 tys. wariantów: 0,9 s, 10 000 permutacji: 10 s.
- D7: SD z seedów z `ddof = 1`.

**Punkt odniesienia „sygnał bez sekwencji”** (zadanie 4.2): wynik = liczba wariantów genu w
`S_main` → AUC **0,564 [0,527; 0,598]** (bootstrap po genach, 1 000), PR-AUC 0,174 (udział P
0,152), permutacja p = 1/10 001. Wnioski: (1) każda metoda musi wyraźnie przebić ~0,56, żeby
mówić o sygnale z sekwencji; (2) CI po genach jest szeroki (±0,035) — dlatego losujemy geny;
(3) test permutacyjny po wariantach daje p minimalne mimo skromnego AUC — jest liberalny, bo
ignoruje geny (D5); przy H3 raportujemy go zawsze razem z CI.

**Otwarte dla zespołu:** D3 (wyżej); analiza „AUC wewnątrz genów” (80% genów `S_main` ma jedną
klasę, 89% P siedzi w 1 295 genach mieszanych) — nowa analiza poza §14, osobna zmiana, jeśli tak.

**Narzędzia AI:** Claude Code (Opus) — eksploracja E3 (/opsx:explore), propozycja OpenSpec
`e3-metrics`, testy i implementacja `metrics.py`, pomiar na `S_main`.

**D3 zaakceptowane przez zespół** (2026-11-14): pomijanie powtórzeń bootstrapu z jedną klasą,
z raportowaniem liczby pominiętych → dopisane w TECHNICAL §14.2. `e3-metrics` zarchiwizowany,
specyfikacja `evaluation-metrics` przeniesiona do `openspec/specs/`.

## 2026-11-15 — koniec `pre_s1`

16 000 kroków bez przerw (19:04 → 01:47). Kontrole §9.5: val po kroku 1 = 1,5987 (≈ ln 5),
na końcu **1,1536** (< ln 4), mediana 1,50 s/krok → 6,7 h. Końcowa „train” 1,19 to strata jednej
partii (64 okna) — szum; miarą jest val. Różnica val `pre_s0` vs `pre_s1` = 0,0005, w trakcie
≤ 0,005 w tych samych krokach — pretraining stabilny względem seeda. Następny: `pre_s2`.

## 2026-11-15 — koniec `pre_s2`, E2 zakończony

`pre_s2` (seed 2): 16 000 kroków bez przerw (01:52 → 08:28), val po kroku 1 = 1,5824, na końcu
**1,1556**, mediana 1,47 s/krok → 6,5 h. Kontrole §9.5 OK.

**Trzy seedy:** val 1,1531 / 1,1536 / 1,1556 → **1,1541 ± 0,0013** (`seed_summary`, ddof = 1)
≈ 1,665 bita/nt. Rozrzut między seedami ~0,1% — pretraining stabilny. Komplet modeli do E4:
`pre_s0…s2` (`step_16000.pt`) + `rand_s0…s2` (`step_0.pt`).

## 2026-11-15 — E3: sonda `probe.py` (OpenSpec `e3-probe`)

**Zrobiono:** `src/wyrocznia/probe.py` + `tests/test_probe.py` (18 testów, TDD) + `make_probe_data`
w `tests/synthetic.py`. `run_probe(X, y, genes, folds)`: regresja logistyczna (§12), predykcje OOF
po foldach genowych, zagnieżdżony wybór C (GroupKFold po genach tylko na foldach treningowych),
macierze rzadkie (§11.2), podsumowanie z CI przez `metrics.py`. `pytest -q`: 279 passed, 2 skipped.

**Decyzje (design.md e3-probe):** wynik = `predict_proba[:, 1]`, decyzja = `predict()`; AUC główny
z połączonych OOF (§12/§16), średnia z foldów zapisywana do kontroli; remis w wyborze C → mniejsze
C; błąd przed treningiem, gdy gen jest w dwóch foldach, NaN, fold z jedną klasą; ostrzeżenia o
zbieżności liczone w podsumowaniu.

**Kontrola testów przecieku (mutacje):** celowo wprowadzony przeciek — C wybierane na wszystkich
danych → 3 testy czerwone; model trenowany z foldem testowym → 2 testy czerwone. Testy naprawdę
pilnują podziału.

**Próby na prawdziwym `S_main` (bez modelu):**
- cecha „log liczby wariantów genu” przez pełny protokół: AUC **0,5638 [0,526; 0,598]** (średnia
  z foldów 0,5643, C = 0,001 we wszystkich foldach, 0,7 s) — równe planku 0,564 z `e3-metrics`,
  sonda nie podbija trywialnego sygnału;
- losowe cechy (szum): 1. próba AUC 0,5086 [0,5001; 0,5165] wyglądała podejrzanie, więc sprawdzone
  na 40 ziarnach: **0,5002 ± 0,0009** (SE) — brak obciążenia, pierwsza wartość była przypadkiem.
- czas: 256 cech × 37 tys. wariantów z wyborem C ≈ 2 s → E4 (84 kombinacje) to minuty.

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `e3-probe`, testy i implementacja,
testy mutacyjne przecieku, próby na `S_main`.

## 2026-11-15 — E3: baseline'y + skrypty 06/07 (OpenSpec `e3-baselines`) → E3 zakończony

**Zrobiono:** `src/wyrocznia/baselines.py` (§11.1–11.2), funkcje I/O w `probe.py`,
`scripts/06_baselines.py`, `scripts/07_probe.py`, testy `test_baselines.py` (porównanie z
niezależną naiwną implementacją na napisach) i `test_probe_runs.py`. Config: nowa sekcja
`baselines` (wartości z §11.2 bez zmian, przeniesione do configu wg zasady 4; dopisek w §18).
`pytest -q`: 299 passed, 2 skipped.

**Zabezpieczenie kolejności:** każdy katalog cech ma `<zbiór>_ids.npy`; `07_probe.py` sprawdza go z
`S_main.parquet` przed sondą (cechy jednego wariantu z etykietą innego = cichy błąd). E4: ekstrakcja
ma zapisywać `S_main_ids.npy` tak samo.

**Pierwsze liczby „do pobicia” (S_main, 36 893 warianty, 6 478 genów, bootstrap po genach 1 000):**

| Cechy | AUC [CI 95%] | PR-AUC | macro-F1 | C w foldach |
|---|---|---|---|---|
| liczba wariantów genu (planka, `e3-metrics`) | 0,564 [0,526; 0,598] | 0,174 | — | — |
| **trinukleotyd** (192) | **0,586 [0,577; 0,595]** | 0,190 | 0,465 | 1 / 0,01 / 1 / 0,001 / 1 |
| **k-mery** (5 780) | **0,571 [0,560; 0,581]** | 0,190 | 0,510 | 0,001 we wszystkich |

Sparowany bootstrap: trinuc − k-mery = **+0,015 [0,001; 0,029], p = 0,034**.

**Obserwacje (do omówienia w zespole, nic nie zmieniane):**
1. Oba baseline'y są słabe (AUC < 0,6) — sam typ zamiany i krótkie słowa mało mówią o
   patogenności missense. DNA-GPT ma niską poprzeczkę, ale też planka „gen” jest blisko.
2. k-mery wypadają gorzej niż trinukleotyd, choć zawierają więcej informacji. Sonda wybrała
   **C = 0,001 we wszystkich foldach — dolną granicę siatki**. Możliwe, że jeszcze silniejsza
   regularyzacja dałaby więcej; siatka `C_grid` to decyzja metodologiczna zespołu (zasada 2) —
   **nie zmieniono**. Jeśli zespół rozszerzy siatkę (np. o 1e-4), trzeba to zrobić przed
   prerejestracją i dla wszystkich metod jednakowo.
3. CI baseline'ów są ~4× węższe niż dla cechy „gen” (±0,009 vs ±0,035): cechy mutacji różnią
   się wewnątrz genu, więc wynik mniej zależy od tego, które geny wylosujemy.
4. Czas: trinuc 2 s, k-mery 78 s (5 780 cech rzadkich × 65 dopasowań).

**Uwaga:** `git_commit` w `summary.csv` z tego uruchomienia = `4e5842f` (kod 06/07 jeszcze
niezacommitowany). Po commicie warto puścić 07 ponownie (≈ 1,5 min), żeby wiersze wskazywały
właściwy commit.

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `e3-baselines`, testy i implementacja,
uruchomienie 06/07 na `S_main`, porównanie sparowane.

## 2026-11-15 — E4: ekstrakcja reprezentacji i zero-shot LLR (OpenSpec `e4-extract`)

**Zrobiono:** `src/wyrocznia/extract.py`, `scripts/05_extract.py`, `tests/test_extract.py` (12 testów:
definicja `down`/`site` z pełnych stanów, LLR = ręczne wyliczenie, niezależność od partii, model bez
maski uwagi → błąd przyczynowości, kontrola checkpointów, zapis float16). `pytest -q`: 311 passed.

**Decyzja wykonawcza:** partia **32 pary** zamiast 64 z §10 (`extract.batch_pairs`): pomiar MPS —
64 pary = 3,3 GB, 32 pary = 1,1 GB i szybciej na parę; wynik nie zależy od partii (test). Dopisane
w §10 i §18. REF i ALT idą przez model w jednym przebiegu → Δ przed wariantem dokładnie 0.

**Uruchomienie (MPS, ≈ 25 min):** 6 modeli (`pre_s0…s2` krok 16 000, `rand_s0…s2` krok 0) ×
`S_main` (36 893) i `T` (7 303). **max |Δ| przed wariantem = 0,0 we wszystkich 12 przebiegach** —
przyczynowość potwierdzona na prawdziwych danych (zapisane w `features/<model>/meta.json` razem z
SHA-256 checkpointu). Razem 1,8 GB w `features/` (gitignore).

Średnie surowe LLR (S_main): `pre` LLR_site ≈ +0,05, LLR_seq ≈ +0,16; `rand` ujemne (−0,01 … −0,22).
Tylko obserwacja — AUC LLR policzymy w `e4-probe-layers`.

**Kontrola działania (nie wynik):** `07_probe.py --features pre_s0 --pool down --layers 4` czyta nowe
cechy bez błędu (8 s). Wiersz z `summary.csv` cofnięty — pełna sonda warstw w następnej zmianie,
żeby tabela T2 powstała w jednym, opisanym uruchomieniu.

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `e4-extract`, pomiar pamięci/czasu,
testy i implementacja, uruchomienie ekstrakcji.

## 2026-11-15 — PLAN ANALIZY S_main (zapisany PRZED sondą warstw modeli)

**Status:** decyzje zespołu (CLAUDE.md, zasada 2), przyjęte 2026-11-15 po analizie za/przeciw
(5 niezależnych analiz, subagenty Claude Code; symulacje tylko na danych syntetycznych i baseline'ach).
Ten wpis jest commitowany **zanim** uruchomimy jakąkolwiek sondę na `features/pre_*` / `rand_*`.
Wszystko poniżej obowiązuje w `e4-probe-layers`. Odstępstwa = osobny wpis „PO obejrzeniu wyników”.

**Co już widzieliśmy na S_main (uczciwie):** baseline'y — trinuc AUC 0,586, k-mery 0,571
(stara siatka C), „liczba wariantów genu” 0,564; **jedną** próbną sondę `pre_s0`, L4, `down`:
AUC 0,561, C = 0,001 (krawędź siatki) we wszystkich foldach. Nic więcej (83 kombinacje, LLR) — nie.

### D1. Siatka C
`probe.C_grid` → **[1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1]** dla **wszystkich** metod (modele i
baseline'y). Powód: k-mery i próbna sonda wybierały C na dolnej krawędzi; dla k-merów krzywa ma
maksimum wewnętrzne ≈ 1e-5 (wewn. CV: 1e-6 → 0,562, 1e-5 → 0,574, 1e-3 → 0,556), AUC 0,571 → 0,584.
Reguła ogólna, niezależna od tego, kto wygrywa: „optimum na krawędzi → rozszerzamy dla wszystkich”.
Baseline'y liczymy ponownie; wyniki ze starą siatką → analiza wrażliwości. W `summary.csv` flaga:
w ilu foldach C wyszło na krawędzi siatki.

### D2. H1 — agregacja seedów
Test główny: **wspólny bootstrap po genach** (te same geny dla 6 modeli w każdym powtórzeniu),
Δ = średnia_k [AUC(pre_k) − AUC(rand_k)], CI 95%, p wg §14.3. Obok zawsze: trzy Δ_k z własnymi CI,
średnia ± SD (ddof=1), kryterium odporności „Δ_k > 0 dla wszystkich trzech”, porównanie SD(Δ_k) z SE
bootstrapu — jeśli SD > SE, mówimy to wprost i podajemy CI z SE² = Var_boot + SD²/3 (wrażliwość).
Wniosek warunkowy na te 3 wytrenowane modele — piszemy to w sprawozdaniu.
„Średnia wyników 3 sond” w §13.3 = **średnia AUC**, nie uśrednione wyniki; dlatego predykcje dla T
(08) mają zapisywać osobne kolumny `score_pre_s0..s2`, `score_rand_s0..s2`.

### D3. H1 — warstwa; warstwa do prerejestracji
- **H1 na S_main:** krzywa Δ_l (agregacja D2) dla warstw **1–6**, pooling `down`, z **jednoczesnym**
  CI 95% (statystyka maksimum po warstwach z bootstrapu). „Pretraining pomaga”, jeśli jednoczesny CI
  > 0 dla co najmniej jednej warstwy.
- **L0 = kontrola ujemna:** L0 zawiera tylko typ zamiany (12 wektorów, rząd 3) identycznie w `pre` i
  `rand` → oczekujemy |Δ_0| < 0,01; więcej = podejrzenie błędu w potoku.
- Dwie liczby podsumowujące obok: **(i)** Δ na warstwie wybranej regułą prereg (oznaczona „lekko
  optymistyczna”, §14.4) i **(ii)** max_l AUC(pre) − max_l AUC(rand), maksimum brane w każdym
  powtórzeniu bootstrapu (wersja ścisła). Zgodne → wniosek pewny; (i) istotne, (ii) nie →
  „pretraining przesuwa, gdzie leży informacja, ale nie podnosi sufitu”.
- **Reguła warstwy do prereg:** argmax średniego AUC 3 sond `pre` (`down`, warstwy 0–6); jeśli kilka
  warstw w odległości ≤ **0,005** od maksimum → **najwcześniejsza** z nich. C dla prereg: moda C po
  foldach i seedach na tej warstwie, remis → mniejsze. Komparatory prereg dodatkowo: `rand_s0..s2`
  na **swojej** najlepszej warstwie (wg tej samej reguły).

### D4. H2
- **Test główny:** najlepsza warstwa 1–6 (reguła z D3) vs L0, sparowany bootstrap **osobno dla każdego
  seeda `pre`**; „tak”, jeśli CI > 0 dla wszystkich trzech. Sformułowanie: „kontekst dodaje informację
  ponad (okrojony) typ zamiany” — L0 = s(ALT) − s(REF), 3 parametry.
- **Wtórnie:** ta warstwa vs **trinuc** (wspólny bootstrap, średnia 3 seedów) — „czy model widzi więcej
  niż sąsiednie litery?”. Główne + wtórne w H2: korekta Holma.
- **Kontrola poprawności:** AUC(pre L0) ≈ AUC(rand L0) (|różnica| < 0,01).
- H1, H2, H3 to osobne, z góry zadane pytania — bez korekty między nimi.

### D5. Progi i scenariusze (CI na S_main ≈ ±0,01)
- **praktycznie istotne:** ΔAUC ≥ 0,02 i dolna granica CI 95% > 0;
- **„≈” (równoważne):** cały CI 95% Δ w (−0,02; +0,02);
- **istotne, ale małe:** CI > 0, ale Δ < 0,02;
- **nierozstrzygnięte:** CI zawiera 0 i wychodzi poza ±0,02, albo seedy niezgodne co do znaku;
- **„sygnał z sekwencji ponad trywialny”:** dolna granica CI AUC > 0,564 (planka „gen”).

Scenariusze (interpretacja zapisana z góry):
- pre ≫ rand i pre > trinuc → silny wynik: pretraining daje informację ponad kontekst zamiany;
- pre ≫ rand, ale pre ≤ trinuc → model uczy się, ale głównie tego, co niesie typ zamiany i sąsiedzi;
- pre ≈ rand → H1 ujemne — zgodne z literaturą (modele DNA-only słabe dla missense), wynik ważny;
- nierozstrzygnięte → tak piszemy, bez dobierania analiz „na ratunek”.
We wszystkich przypadkach test na T idzie dokładnie wg prereg (D3), bez zmian.

### D6. Pozostałe ustalenia
- Zero-shot LLR: AUC dla wyniku −LLR_site i −LLR_seq dla 6 modeli, obie raportowane, bez wyboru.
- Pooling `site`, AUC wewnątrz genów, `stars ≥ 2`, stara siatka C — **eksploracyjne** (oznaczane
  w tabelach i tekście), nie wpływają na wybór do prereg.
- **Po obejrzeniu wyników nie zmieniamy:** siatki C, seedów, foldów, metryki, reguły warstwy, progów.

## 2026-11-15 — WYNIKI S_main: sondy warstw, H1, H2, LLR (OpenSpec `e4-probe-layers`)

Analiza dokładnie wg „PLAN ANALIZY S_main” (commit `4339faf`, przed wynikami). Bez zmian planu.
Uruchomienie: `scripts/07b_layers_s.py` — 2 baseline'y + 84 sondy (siatka C [1e-6 … 1]) w 34 min (CPU),
macierz AUC z bootstrapu 98 metod × 1 000 powtórzeń (25 s). Pliki: `results/probe/h1_h2.json`,
`layer_selection.json`, `summary.csv`, `results/tables/T2_probe.csv` (86 wierszy),
`results/figures/F1_layers.{png,pdf}`. 0 ostrzeżeń o zbieżności.

**Średnie AUC 3 seedów (pooling `down`):**

| warstwa | L0 | L1 | L2 | L3 | L4 | L5 | L6 |
|---|---|---|---|---|---|---|---|
| pre | 0,507 | 0,545 | 0,558 | **0,559** | 0,558 | 0,554 | 0,552 |
| rand | 0,507 | 0,541 | 0,541 | 0,542 | 0,540 | 0,541 | 0,540 |

Baseline'y (nowa siatka): trinuc **0,582** [0,573; 0,593], k-mery **0,584** [0,572; 0,596]
(stara siatka: 0,586 / 0,571 → `results/probe/sensitivity/c_grid_v1/`); planka „gen” 0,564.

**H1 (pre vs rand, `down`, agregacja 3 par, jednoczesny CI 95%):**

| warstwa | Δ | jednoczesny CI | Δ_k (s0, s1, s2) | etykieta D5 |
|---|---|---|---|---|
| L1 | +0,004 | [−0,004; +0,013] | 0,003 / 0,003 / 0,007 | ≈ |
| L2 | +0,017 | [+0,008; +0,027] | 0,019 / 0,016 / 0,017 | istotne, ale małe |
| L3 | +0,018 | [+0,009; +0,026] | 0,016 / 0,020 / 0,017 | istotne, ale małe |
| L4 | +0,018 | [+0,010; +0,027] | 0,022 / 0,015 / 0,018 | istotne, ale małe (SD seedów > SE; CI rozszerzony [+0,010; +0,026]) |
| L5 | +0,013 | [+0,005; +0,022] | 0,016 / 0,013 / 0,011 | istotne, ale małe |
| L6 | +0,012 | [+0,003; +0,021] | 0,016 / 0,008 / 0,012 | istotne, ale małe (SD > SE; rozszerzony [+0,004; +0,020]) |

- **L0 kontrola ujemna: Δ = −0,0001 [−0,004; +0,003] — OK** (potok poprawny).
- (i) warstwa 2: +0,017 [+0,010; +0,025] (lekko optymistyczne); **(ii) najlepsze vs najlepsze:
  +0,018 [+0,011; +0,024]** — (i) i (ii) zgodne → wniosek pewny.
- Wszystkie 3 seedy zgodne co do znaku na L2–L6.
- **Werdykt H1: potwierdzone statystycznie, efekt „istotny, ale mały”** (Δ ≈ 0,018 < margines 0,02).

**H2 (`down`, warstwa 2 = reguła D3 na warstwach 1–6, vs L0):** +0,050 / +0,052 / +0,052 —
„praktycznie istotne” dla każdego seeda, wszystkie CI > 0, kontrola L0 pre − rand = 0,0000 OK.
**Wtórnie vs trinuc: −0,025 [−0,038; −0,012] — „praktycznie istotne (ujemne)”**; p Holma < 0,001 oba.

**Zero-shot LLR (AUC wyniku −LLR, znak ustalony z góry w §11.3):** pre site 0,465 ± 0,000,
seq 0,467 ± 0,001; rand site 0,487 ± 0,004, seq 0,485 ± 0,004 — **poniżej 0,5** (CI pre np.
[0,456; 0,474]). Znaku NIE odwracamy (byłaby to decyzja po obejrzeniu wyników). Do opisu:
model po pretrainingu ocenia warianty chorobotwórcze średnio jako *bardziej* prawdopodobne niż
łagodne. Wyjaśnienie — hipoteza eksploracyjna na później (np. różny skład typów zamian w B i P).

**Pooling `site` (eksploracyjne):** ten sam kształt, niżej (pre max 0,546, rand 0,537), (ii) +0,010.

**Klasyfikacja wg scenariuszy planu (D5):**
- pre vs rand: **istotne, ale małe** (nie „≫”);
- pre vs trinuc: **pre gorsze, praktycznie istotnie**; najlepsze średnie AUC pre (0,559) **nie
  przekracza planki „gen” 0,564** → brak „sygnału z sekwencji ponad trywialny”.
- Najbliższy scenariusz: „pre > rand, ale pre ≤ trinuc → model uczy się czegoś, ale głównie (i
  słabiej niż) tego, co niosą typ zamiany i sąsiedzi”. Uczciwe podsumowanie: **pretraining daje mały,
  powtarzalny zysk względem wag losowych (~+0,018 AUC na 3 seedach), ale reprezentacje DNA-GPT
  przewidują patogenność missense gorzej niż proste cechy sekwencji** — zgodne z oczekiwaniami z
  literatury dla małych modeli DNA-only.

**Kandydat do prereg (reguła D3):** warstwa **2**, `down`, C = **1** (moda z 15 foldów × seedów);
komparator `rand` na swojej najlepszej warstwie: warstwa 1, C = 0,01. Zapis `prereg.json` →
zmiana `e4-prereg` (decyzja zespołu, K3).

**Uwagi techniczne:** C na krawędzi siatki: pre średnio 0,8/5 foldów (`down`), rand 1,5/5, trinuc 4/5
(dla trinuc AUC praktycznie nie zależy od C — patrz analiza za/przeciw). Krawędź to częściej C = 1
(górna) niż 1e-6. Nie zmieniamy siatki (plan D6).

**Narzędzia AI:** Claude Code (Opus) — implementacja `analysis.py`, `plots.py`, `07b_layers_s.py`,
funkcji `metrics.py`; uruchomienie i opis wyników wg planu.

**Archiwizacja (2026-11-15):** OpenSpec `e4-probe-layers` zarchiwizowany → nowe specyfikacje
`hypothesis-tests`, `result-figures`; dopisane wymagania w `evaluation-metrics` (3) i `probe-runs` (2).
Wszystkie pliki OOF (86, ≈ 55 MB), `run_state.json` i `07b_run.log` zacommitowane zgodnie z TECHNICAL §3
(jak OOF baseline'ów w `7ed43ff`) — każdą liczbę z raportu da się odtworzyć z repozytorium bez
ponownego liczenia sond.

## 2026-11-16 — Strona z teorią projektu (OpenSpec `docs-teoria`)

**Zrobiono:** `docs/teoria.html` — jeden samodzielny plik HTML (offline, bez bibliotek, jasny i ciemny
motyw) z teorią potrzebną do zrozumienia i obrony projektu, od poziomu ucznia bez przygotowania:
12 rozdziałów (DNA → ClinVar → prawdopodobieństwo i logarytmy → uczenie maszynowe → metryki/AUC →
model językowy → nasza metoda → statystyka → uczciwość badania → wyniki S_main → słowniczek →
19 pytań jury). Każdy rozdział: „Intuicja” na początku, „Jak to jest u nas” (odwołanie do TECHNICAL,
`src/`, `results/`) na końcu. Trzy demonstracje w czystym JS na danych wymyślonych (próg → ROC,
bootstrap po genach, maska przyczynowa), każda ze statycznym opisem. Wykres F1 rysowany z tabeli.

**Zgodność liczb:** 80 liczb z wyników ma atrybut `data-src` (plik#klucz); `tests/test_docs_teoria.py`
porównuje je z `results/probe/h1_h2.json`, `layer_selection.json`, `summary.csv`, `T1_data.csv`
(z dokładnością do pokazanego zaokrąglenia), a liczby spoza `results/` (strata z
`checkpoints/README.md`, planka „gen” z dziennika) — dosłownie z dokumentem. Test zabrania źródeł
`results/timetest/`. Sprawdzone: celowa zmiana jednej liczby (−0,025 → −0,026) daje czerwony test.
Strona nie zawiera nic ze zbioru T.

**Decyzje (asystent, do akceptacji zespołu):** język polski (zespół, jury, zgodność terminów z
TECHNICAL); strona pisana ręcznie + test zamiast generatora; doprecyzowanie spec: liczby spoza
`results/` wskazują commitowany dokument. Prior genu opisany jakościowo jako otwarte pytanie przed
prerejestracją (bez liczb z eksploracji, których nie ma w repo).

**Do zrobienia:** przegląd w przeglądarce (jasny/ciemny motyw, telefon) i merytoryczny przez członka
zespołu (zadanie 7.1 — brak przeglądarki headless w środowisku asystenta); potem archiwizacja.

`pytest -q`: 365 passed, 2 skipped.

**Narzędzia AI:** Claude Code (Opus) — propozycja OpenSpec `docs-teoria`, tekst strony, demonstracje,
test zgodności liczb.

## 2026-11-18 — `docs/teoria.html`: litera N, progi ln 5 / ln 4, uzasadnienie hiperparametrów

Na prośbę członka zespołu, który nie rozumiał tych miejsc, uzupełniono stronę z teorią
(zmiana OpenSpec `docs-teoria`, nadal aktywna):
- rozdz. 1: nowy podrozdział „Litera N” (co to jest, skąd się bierze, jak ją pomijamy: okna
  pretrainingu, filtr F9);
- rozdz. 3: skąd dokładnie ln 5 i ln 4 (−ln(1/k)), dlaczego to kontrola poprawności, przeliczenie
  straty na „typowe p prawdziwej litery” (e^−1,1531 ≈ 0,316);
- rozdz. 6: „Dlaczego takie hiperparametry?” — tabela ustawień z powodami; jawnie zapisane, że
  hiperparametrów **nie dobieraliśmy** (standardowy przepis małego GPT, ustalony z góry w TECHNICAL
  §8–9), oraz rachunek ≈ 108 liter nauki na parametr (reguła Chinchilla ≈ 20);
- słowniczek: „hiperparametr”, „N”; pytania jury 20–21 (rozmiar modelu, znaczenie straty 1,154).

Uwaga: uzasadnienia rozmiaru modelu (6 bloków, 256) to rekonstrukcja asystenta — TECHNICAL podaje
wartości bez uzasadnienia; do potwierdzenia przez zespół przy przeglądzie strony.

84 liczby z `data-src` zgodne ze źródłami; `pytest -q`: 365 passed, 2 skipped.

**Narzędzia AI:** Claude Code (Opus) — wyjaśnienie i tekst uzupełnień.

## 2026-11-18 — Prezentacja dla opiekuna (`docs/prezentacja.html`)

**Zrobiono:** pięć slajdów 16:9 w jednym samodzielnym pliku HTML (offline, bez bibliotek, nawigacja
strzałkami/spacją, wydruk do PDF przez Cmd+P — jeden slajd na stronę A4 poziomo): (1) co robimy —
problem VUS, pytanie badawcze, H1–H3, zastrzeżenie „eksperyment, nie narzędzie diagnostyczne”;
(2) dane — lejek filtrów ClinVar 2026 (4 588 517 → 2 075 953) i 2023 (1 577 987 → 525 883), zbiory
`S_all`/`S_main`/`T`, podział po genach, plomba, kontrola 100/100; (3) technologie — DNA-GPT
(6 warstw, 256, 8 głów, 512 nt, 4 871 424 parametry), 16 000 kroków, partia 64, val 1,154 ± 0,001
wobec ln 4, sonda = regresja logistyczna, bootstrap po genach, 365 testów; (4) wyniki S_main —
wykres AUC warstwa po warstwie (pre vs rand), tabela metod, H1 (+0,017 [0,010; 0,024]), H2, kontrola
L0, przegrana z trinukleotydem (−0,025) i LLR 0,465; (5) stan projektu wg zadań 1–5 z wniosku,
najbliższy krok (prerejestracja przed otwarciem `T`), ryzyka i trzy pytania do opiekuna.

**Decyzje:** liczby wyłącznie z `results/`, `checkpoints/README.md` i dziennika (te same, co w
`docs/teoria.html`); o sprzęcie mówimy ogólnie — „trenujemy lokalnie, bez serwerowni i bez płatnej
chmury, na mocniejszym sprzęcie te same przebiegi byłyby szybsze” (prośba zespołu, żeby nie podawać
modelu komputera). Nie dodano `data-src` ani testu zgodności: prezentacja jest migawką na dany dzień,
a nie dokumentem utrzymywanym razem z wynikami — przy zmianie wyników aktualizujemy ją ręcznie
(źródła wypisane w komentarzu na początku pliku i w stopkach slajdów).

**Sprawdzono:** render pięciu slajdów i wydruk do PDF (Chrome headless, 1280×860 i A4 poziomo) —
nic nie wychodzi poza slajd, PDF ma 5 stron. `pytest -q`: 365 passed, 2 skipped.

**Narzędzia AI:** Claude Code (Opus) — treść i układ slajdów, kontrola liczb wobec `results/`.

> Dopisane 2026-11-24 przy scalaniu: plik `docs/prezentacja.html` i ten wpis zostały odłożone w
> `git stash` i wklejone po dociągnięciu zmian z 2026-11-21…24 (wydanie `v1.0`). Liczby na slajdach
> są z 2026-11-18 i **nie uwzględniają** wyników testu czasowego na T ani eksperymentów E5–E7 —
> przed pokazaniem opiekunowi trzeba je zaktualizować z `results/` (albo użyć `docs/teoria.html`).

## 2026-11-21 — PLAN ANALIZY — sondy łączone (OpenSpec `e4-combined`)

Plan zacommitowany **przed** jakimkolwiek liczeniem sond łączonych: commit `87f5b84`
(`openspec/changes/e4-combined/design.md`, decyzje P1–P8). Akceptacja: członek zespołu uruchomił
`/opsx:apply e4-combined` po przeczytaniu planu.

Skrót: zestawy A = trinuc; B_k = trinuc + `rand_k` (L1 `down`); C_k = trinuc + `pre_k` (L2 `down`,
główny); D0 = trinuc + k-mery; D_k = D0 + `pre_k` (wtórny). Warstwy z `layer_selection.json`.
Q1 = C − A, Q2 = C − B (Holm), Q3 = D − D0 (wtórne); AUC wewnątrz klas trinukleotydu na
istniejących OOF. Reguły interpretacji P6 ustalone z góry. Status: **eksploracyjne** (wyniki
pojedynczych sond na `S_main` były znane). Zbiór T nietknięty.

**Poprawka planu przed pierwszym uruchomieniem na `S_main`** (wykryta testem syntetycznym, wyników
`S_main` sond łączonych jeszcze nikt nie widział): AUC wewnątrz klas trinukleotydu liczone w grupach
**klasa × fold zewnętrzny**, nie w samych klasach. Powód: OOF to oceny 5 różnych modeli, więc ta sama
klasa ma w różnych foldach różne oceny; pary z różnych foldów mierzyły kalibrację modeli (kontrola
trinukleotydu dawała 0,35 zamiast 0,5). Druga drobna zmiana: scenariusz „blok szumu” w spec — szum nie
daje przyrostu (dolna granica CI ≤ 0); może lekko obniżyć AUC, więc „CI zawiera 0” było zbyt ostre.
Zmiany w `design.md` P5 i spec zacommitowane razem z kodem, przed uruchomieniem.

## 2026-11-21 — WYNIKI: sondy łączone na `S_main` (OpenSpec `e4-combined`, eksploracyjne)

Uruchomienie `scripts/07c_combined.py` po commitach planu (`87f5b84`) i kodu z poprawką P5
(`e58c5d1`). Czas: sondy ~25 min na CPU (D_k z k-merami po ~6 min). Pliki:
`results/probe/combined/combined.json`, `results/tables/T3_combined.csv`, log `results/probe/07c_run.log`.

| Zestaw | AUC [CI 95%] |
|---|---|
| A: trinuc | 0,582 [0,573; 0,593] |
| D0: trinuc + k-mery | 0,591 [0,579; 0,603] |
| B: trinuc + `rand` L1 (śr. 3 seedów) | 0,600 |
| **C: trinuc + `pre` L2 (śr. 3 seedów)** | **0,610** |
| D: trinuc + k-mery + `pre` L2 (śr.) | 0,598 |

**Przyrost (bootstrap po genach, 1 000, Δ = średnia seedów):**
- **Q1 = C − A: +0,027 [+0,021; +0,034]**, p_Holm < 0,001, Δ_k 0,027 / 0,028 / 0,027 → **praktycznie istotne**.
- **Q2 = C − B: +0,009 [+0,006; +0,013]**, p_Holm < 0,001, Δ_k 0,009 / 0,010 / 0,009 → **istotne, ale małe**.
- Q3 = D − D0 (wtórne): +0,008 [+0,004; +0,011] → istotne, ale małe.
- Seedy zgodne co do znaku we wszystkich; brak flagi SD seedów > SE.

**AUC wewnątrz klas trinukleotydu** (grupy klasa × fold; 879 grup użytych, 78 pominiętych, 524 611 par):
trinuc 0,500 (kontrola OK) · k-mery 0,579 · `pre` 0,578 / 0,575 / 0,578 · `rand` 0,558 / 0,557 / 0,556 ·
**pre − rand +0,020 [+0,008; +0,032] → istotne, ale małe**. Zgodne z Q1/Q2.

**Odczyt wg reguł P6 (zapisanych przed uruchomieniem):** Q1 CI > 0 i Q2 CI > 0 → „model wnosi
informację ponad trinukleotyd i jest ona (częściowo) efektem pretrainingu”. Uczciwy rozkład przyrostu
C − A = +0,027: około **2/3 (+0,018, B − A) daje już sama architektura z losowymi wagami** (losowe
rzutowanie kontekstu), a **pretraining dokłada +0,009**. W pojedynkę `pre` przegrywa z trinuc, ale
wnosi informację, której trinuc nie ma.

**Zastrzeżenia:** (1) analiza eksploracyjna (wyniki pojedynczych sond znane przed planem); (2) D < C:
dołożenie k-merów obniża AUC względem C — zgodnie z ryzykiem z P2, blok 5 780 k-merów dominuje karę L2
(C wybierane 1e-5…1e-4), więc D nie jest „najlepszym modelem”, tylko wtórnym testem; (3) C na krawędzi
siatki: B_2 5/5 foldów (C = 1), C_2 1/5 — B_2 ma AUC równe B_0/B_1, więc wpływ na Q2 pomijalny;
(4) planka „gen” (0,564) nie była w modelu łączonym, zgodnie z planem.

**Do decyzji zespołu przed `e4-prereg`:** czy dodać hipotezę wtórną „C > B na T” (trinuc + `pre`
lepsze niż trinuc + `rand` na VUS z 2026). Cechy T są gotowe; nic z T nie było liczone.

`pytest -q`: 385 passed, 2 skipped. **Narzędzia AI:** Claude Code (Opus) — plan, kod, testy, uruchomienie.

## 2026-11-21 — Eksploracja: dlaczego AUC zero-shot −LLR < 0,5 (bez zmiany kodu)

Analiza eksploracyjna na `S_main` (wyniki LLR znane od E4), skrypt roboczy poza repo; T nietknięty.
LLR = średnia 3 seedów `pre` z `features/pre_s*/S_main_llr.npy`; grupy jak w `e4-combined`.

| Hipoteza | Sprawdzenie | Wynik |
|---|---|---|
| typ zamiany (np. C>T w CpG „oczekiwane” przez model, częste wśród P) | udział P wg 6 typów zamian; AUC(−LLR) wewnątrz klas trinukleotydu | **odrzucona**: udział P 14–19% we wszystkich typach; „GC→AT” jako predyktor AUC 0,491; wewnątrz klas trinuc AUC(−LLR_site) **0,440** (odwrócenie silniejsze) |
| przewidywalność kontekstu (powtórzenia, niska złożoność) | zlib i liczba różnych 6-merów lewych 256 nt | **słaby wkład**: P w nieco bardziej złożonym kontekście (AUC 0,54), ale w każdym kwintylu złożoności AUC(−LLR) 0,45–0,49 |
| cecha genu (skład sekwencji „genów chorób”) | AUC wewnątrz genów i genów × klas trinuc | **odrzucona**: wewnątrz genów 0,461, wewnątrz gen × trinuc 0,435 (765 par) |
| przypadek / artefakt | model losowy, 3 seedy | **wyuczone**: `rand` 0,485 (w klasach trinuc 0,490), `pre_s0/s1/s2` 0,465 / 0,465 / 0,466 (w klasach 0,441 / 0,441 / 0,440) |

Wniosek (eksploracyjny): **+LLR** daje AUC **0,535**, a wewnątrz klas trinuc ≈ 0,56 — porównywalnie z
sondą `pre` wewnątrz klas (0,577). Model stabilnie uznaje warianty chorobotwórcze za **bardziej
naturalne** niż łagodne, także w tym samym genie i przy tym samym kontekście 3 nt. Hipoteza robocza
(niesprawdzona): model uczony na jednym genomie szacuje raczej **mutowalność** miejsca niż jego
funkcjonalne ograniczenie, a warianty P w ClinVar częściej leżą w miejscach łatwo mutujących
(mutacje nawracające, wielokrotnie obserwowane u pacjentów, szybciej zbierają dowody na P).
Zgodne z literaturą (modele tylko-ludzkie w BEND zero-shot 0,44–0,48); źródło wyjaśnienia przez
mutowalność do sprawdzenia przed cytowaniem.

**Konsekwencje:**
- Znak wyniku −LLR jest ustalony z góry (TECHNICAL §11.3) — nie odwracamy go na `S_main` post hoc.
- **Do decyzji zespołu przed `e4-prereg`:** czy dopisać hipotezę wtórną „+LLR > 0,5 na T” (obok
  „C > B na T” i ewentualnego komparatora „prior genu”).
- Możliwe dalsze kroki: rozkład LLR na ln p(REF), ln p(ALT) i entropię w miejscu wariantu (jeden
  przebieg modelu, nowy kod); porównanie z zewnętrznym modelem mutowalności (np. kontekst 7 nt) —
  nowe dane, decyzja zespołu.

**Narzędzia AI:** Claude Code (Opus) — hipotezy, skrypt eksploracyjny, interpretacja.

## 2026-11-21 — PLAN — dostrajanie (OpenSpec `e5-finetune`)

Plan zacommitowany przed jakimkolwiek dostrajaniem: commit `07c8c26`
(`openspec/changes/e5-finetune/design.md`, FT1–FT7). Decyzja członka zespołu: badanie eksploracyjne,
1 seed (`pre_s0` vs `rand_s0`), model obcięty do 3 bloków. Nowe hiperparametry dostrajania (sekcja
`finetune` w configu, FT2) przyjęte przez uruchomienie `/opsx:apply e5-finetune`; istniejące
hiperparametry modelu i sond bez zmian. Pytanie główne F2 = FT(`pre`) − FT(`rand`); reguły
interpretacji FT6 i reguła awaryjna czasu FT4 ustalone z góry. Zbiór T nietknięty.

## 2026-11-21 — WYNIKI: dostrajanie obciętego modelu (e5-finetune)

**Status: eksploracyjne, 1 seed** (CI obejmują tylko losowość genów, nie zmienność między treningami).
Plan: `openspec/changes/e5-finetune/design.md` (commit `07c8c26`), kod `5f887ed`. Zbiór T nietknięty.

- Pomiar (FT4): 0,52 s/krok, prognoza 3,2 h → **3 epoki**. Rzeczywisty czas 4,9 h (`pre` 2,37 h,
  `rand` 2,52 h; MPS zwalniał z ~450 do ~600 s/epokę) — w budżecie 8 h.
- Wybrane epoki (walidacja na foldzie (k+1) mod 5): `pre` [3, 3, 3, 2, 2], `rand` [3, 2, 3, 3, 2].
  W większości foldów AUC walidacji rósł jeszcze w 3. epoce — model niedouczony.
- AUC OOF na `S_main` (CI 95% z bootstrapu genów, 1 000 powtórzeń):
  FT(`pre`) **0,568** [0,559; 0,578] · FT(`rand`) 0,534 [0,521; 0,546] · sonda `pre` L2 0,557 ·
  trinuc 0,582 · C_0 (trinuc + `pre`) 0,610.
- **F2** FT(`pre`) − FT(`rand`) = **+0,034** [+0,023; +0,045] → praktycznie istotne.
  Odczyt FT6: **„pretraining pomaga dostrajaniu”** (w tym protokole).
- **F1** FT(`pre`) − sonda `pre` = +0,011 [+0,004; +0,019] → istotne, ale małe.
  Odczyt FT6: **„dostrajanie wydobywa więcej niż sonda liniowa”**.
- **F3** FT(`pre`) − trinuc = −0,015 [−0,026; −0,004] (istotne, ale małe, ujemne);
  FT(`pre`) − C_0 = −0,042 [−0,051; −0,033] (praktycznie istotne, ujemne). Dostrojony model sam
  nadal przegrywa z trinukleotydem.
- Diagnostyka: AUC wewnątrz genów FT(`pre`) 0,573 [0,534; 0,609], FT(`rand`) 0,550; wewnątrz klas
  trinuc × fold FT(`pre`) 0,579 [0,563; 0,592] (879 grup), FT(`rand`) 0,556. Flaga „sygnał genu”:
  **nie** — przewaga nie pochodzi z rozróżniania genów.
- Bez zmiany kandydata prereg i hipotez H1–H3 (FT6).

**Badanie „jak przegonić trinuc”** (po wynikach, eksploracja, bez zmian w kodzie; 4 subagenty Claude
z dostępem do internetu: literatura, inżynier ML, genetyk, metodolog). Wnioski do decyzji zespołu:
(1) w literaturze małe modele DNA uczone tylko na genomie człowieka dają na ClinVar missense ~0,55
(Caduceus, HyenaDNA; PhyloGPN tab. 1) — duży skok daje tylko informacja ewolucyjna (GPN-MSA, PhyloGPN);
(2) wada głowy: model przyczynowy w pozycji 256 nie widzi prawego sąsiada, a głowa uśrednia Δ po 256
pozycjach — propozycja: głowa na pozycji wariantu + sąsiedzi + przebieg RC; (3) sam CpG daje ~0,50,
trinuc działa raczej jako przybliżenie kodonu/aminokwasu (liczone przez subagenta, do sprawdzenia) —
hipoteza „LLR odwrócony przez mutowalność” wymaga weryfikacji; (4) protokół: nowa zmiana OpenSpec,
≤ 5–8 prób z rejestrem, fold 4 jako lockbox, ten sam protokół dla `rand`; minimalny wykrywalny efekt
pojedynczy model vs trinuc ≈ 0,012–0,015. Kolejność: (a) tanie sondy na gotowych cechach,
(b) nowa głowa + RC jako `e6`, (c) phyloP jako cel pomocniczy pretrainingu — decyzja zespołu
(nowe dane, zależność `pyBigWig`, zmiana pytania badawczego).

Narzędzia AI: Claude Code (Opus 5.5) — uruchomienie, analiza, subagenty badawcze.

## 2026-11-21 — PLAN: etap 0, tanie sondy (e6-stage0-probes)

Plan zacommitowany przed jakąkolwiek nową ekstrakcją i sondą: commit `15a05fd`
(`openspec/changes/e6-stage0-probes/design.md`, S1–S7). Decyzja członka zespołu po badaniu „jak
przegonić trinuc”: najpierw tanio sprawdzić na sondach liniowych, czy odczyt pozycji za wariantem
(257–259) i przebieg RC dają więcej informacji niż `down`. Warstwy z reguły D3 (`pre` L2, `rand`
L1), zamknięty rejestr 4 prób Z1–Z4 × 6 modeli, protokół sondy bez zmian. Reguła przejścia do etapu 1
(S5) ustalona z góry: G1(Z*) ≥ +0,010 przy p_Holm < 0,05 i CI G3(Z*) > 0. Status: eksploracyjne.
Zbiór T nietknięty.

## 2026-11-22 — WYNIKI: etap 0, sondy na rozszerzonym odczycie (e6-stage0-probes)

Uruchomienie `scripts/07e_stage0.py` wg planu `15a05fd` (S1–S7), status: **eksploracyjne**. Ekstrakcja
nowych bloków (`near`, `rc_site`, `rc_down`, `rc_llr`) dla 6 modeli ≈ 1,5 h (MPS), kontrola
przyczynowości 0, zgodność Δ na 256 z istniejącym `site` ≤ 0,001. 24 sondy ≈ 1,7 h. Zbiór T nietknięty.

Odniesienie: sonda `down` (`pre` L2, D3) 0,558, trinuc 0,582. AUC średnio 3 seedy, bootstrap po genach:

| Próba | `pre` | `rand` | G1 − `down` (p_Holm) | G2 − trinuc | G3 `pre` − `rand` | wewn. trinuc `pre` |
|---|---|---|---|---|---|---|
| Z1 site+down | 0,556 | 0,540 | −0,002 [−0,006; +0,001] (0,52) | −0,027 | +0,016 [+0,008; +0,024] | 0,575 |
| Z2 +near | **0,564** | 0,553 | +0,006 [+0,000; +0,012] (0,19) | −0,019 [−0,030; −0,008] | +0,011 [+0,004; +0,017] | 0,574 |
| Z3 +RC | 0,557 | 0,541 | −0,001 [−0,005; +0,003] (0,56) | −0,026 | +0,016 [+0,009; +0,023] | 0,574 |
| Z4 wszystko | 0,563 | 0,553 | +0,005 [−0,000; +0,010] (0,19) | −0,020 | +0,010 [+0,004; +0,016] | 0,577 |

**Reguła S5:** Z* = Z2; G1(Z*) = +0,006 < +0,010 i p_Holm = 0,19 ≥ 0,05 → **„lepszy odczyt nie
wystarcza — etap 1 w tej formie nieuzasadniony”**. Sonda nie przegania trinuc (CI G2 < 0). Zawyżenie
zwycięzcy ≈ 0,005. Obserwacje (bez statusu wniosku): pozycje 257–259 dają mały przyrost, ale podnoszą
też `rand` (G3 maleje z +0,016 do +0,011) — część zysku to architektura, nie pretraining; przebieg RC
nic nie wnosi do sondy.

**Diagnostyka D-trinuc** (AUC OOF częstości klasy): CpG 0,502, tranzycja/transwersja 0,507, typ
zamiany (12) 0,515, pełny trinuc (192) 0,587 — potwierdza liczby subagenta: sygnał trinuc nie
pochodzi z mutowalności CpG, tylko z pełnego kontekstu (przybliżenie kodonu/aminokwasu).
**D-LLR** (+LLR, średnio seedy): `pre` fwd 0,535, rc 0,536, suma 0,541 (wewn. trinuc 0,560 / 0,558 /
0,562); `rand` ≈ 0,51. LLR z RC niesie podobną informację co z przebiegu do przodu.

Decyzja o dalszych krokach (nowa głowa mimo S5, phyloP jako etap 2) należy do zespołu.

Narzędzia AI: Claude Code (Opus 5.5) — implementacja, uruchomienie, analiza.

## 2026-11-22 — EKSPLORACJA: dlaczego trinuc wygrywa z sondą Δ (bez zmian w kodzie)

Po wynikach E6, na prośbę członka zespołu. Skrypty jednorazowe poza repozytorium, `pre_s0` /
`rand_s0`, bez planu z góry — **liczby orientacyjne, nie wyniki**. Zbiór T nietknięty.

**Audyt przecieku i protokołu** (niezależny subagent): przecieku nie znaleziono. Żaden gen nie
leży w dwóch foldach, brak duplikatów, REF/ALT w oknach zgodne z tabelą, trinuc i sondy modelu
idą tą samą ścieżką `run_probe`; przy najlepszym stałym C różnica trinuc − `pre` L2 = 0,026.
Przewaga trinuc utrzymuje się w warstwach gwiazdek, po usunięciu 500 największych genów, na 21
z 23 chromosomów (uczenie na pozostałych) i wewnątrz genów (0,597 vs 0,557). Zwinięcie do 96 klas
daje 0,589 (to nie artefakt nici); GC okna 0,49.
**Znaleziona domieszka:** filtr F4 przyjmuje rekord, gdy `missense_variant` występuje dla
dowolnego transkryptu — w `S_main` jest 346 wariantów z `initiator_codon_variant` (79% P) i 39
nonsense. Bez tych 346 wszystkie metody tracą ok. 0,007 AUC, różnica między metodami bez zmian.
**Do decyzji zespołu** (zmiana filtra = nowy tag danych); na razie zastrzeżenie do sprawozdania.

**Skąd sygnał trinuc** (AUC OOF częstości klasy): typ zamiany 0,515; sami sąsiedzi bez REF/ALT
0,560; trinukleotyd REF bez ALT 0,577; pełny 0,587; ±2 nt 0,566 (przeuczenie). Addytywny one-hot
czterech liter 0,566 — sygnał jest w kontekście i jest nieliniowy.

**Co widzi sonda Δ:** AUC średniej klasy trinuc × fold („między klasami”): trinuc 0,582, `pre`
Δ `down` L2 0,526, `rand` 0,505 — sonda Δ prawie nie szereguje klas trinuc (Δ odejmuje wspólny
kontekst); wewnątrz klas działa (0,577). Liniowy dekoder odtwarza klasę trinuc z Δ `down` w 43%.

**Odczyt bezwzględny** (ten sam `run_probe`, warstwa D3): REF@255 `pre` 0,570 / `rand` 0,551;
REF@257 0,589 / 0,555; REF+ALT@257 0,598 / 0,562; REF+ALT@256,257 **0,602** / 0,579
(`pre` − trinuc +0,020 [+0,009; +0,030], `pre` − `rand` +0,023 [+0,014; +0,032], 500 powtórzeń,
bez korekty). `rand` na górnej krawędzi siatki C. Sonda nieliniowa (boosting) na Δ `down`: 0,582.
Uwaga: REF@255 nie zawiera wariantu — część sygnału to „miejsce”, nie zamiana.

**Model a sekwencja kodująca:** strata LM `pre_s0` na oknach `S_main` ±10 nt wokół wariantu 1,344
(ln 4 = 1,386; losowy genom 1,153), w pozycji wariantu 1,54. Model prawie nie nauczył się
sekwencji kodującej — okna losowane jednostajnie z genomu, CDS to ok. 1%.

**Przegląd modelu** (subagent, kod + literatura): brak defektów w inicjalizacji, harmonogramie, RC
i ekstrakcji. Kierunki (szacunki, niezmierzone): niższa waga powtórzeń i wzbogacenie eksonami
0…+0,02; CDS wielu gatunków +0,04…+0,12 (zmienia pytanie badawcze); większy model ≈ 0.
**Korekta:** wpis o LLR powołuje się na BEND (0,44–0,48) jako zgodny z odwróconym znakiem — BEND
dotyczy wariantów niekodujących i miary bez znaku, więc tego nie potwierdza.

Narzędzia AI: Claude Code (Fable 5.2) — analiza, 2 subagenty (audyt, przegląd modelu).

## 2026-11-22 — PLAN: odczyt bezwzględny, potwierdzenie na 3 seedach (e7-abs-readout)

Plan zacommitowany przed jakąkolwiek ekstrakcją i sondą w repozytorium: commit `816e6f8`
(`openspec/changes/e7-abs-readout/design.md`, R1–R7). Rejestr 3 prób: A1 REF@257, A2 REF+ALT@257,
A3 REF+ALT@256,257 × 6 modeli; sondy pomocnicze M (REF@255), K (trinuc + A3), W (A3 z siatką C
+ [10, 100], obok wyniku głównego). Reguła R5: „potwierdzony”, jeśli A*(`pre`) − trinuc ≥ +0,010
przy p_Holm < 0,05 i CI `pre` − `rand` > 0; osobno seedy 1–2 (niewidziane w eksploracji).
Status: eksploracyjne. Reguła nie zmienia prerejestracji, §10 ani kandydata L2 `down` — po wyniku
zespół wybiera: hipoteza wtórna na T albo jawna poprawka planu.

## 2026-11-22 — WYNIKI: odczyt bezwzględny na 3 seedach (e7-abs-readout)

Uruchomiono `scripts/07f_abs_readout.py` (plan `816e6f8`): ekstrakcja h(REF), h(ALT) w pozycjach
255–257 dla 6 modeli (`causal_max` 0, maks. różnica względem `site` ≤ 0,001), 36 sond, analiza.
Wyniki: `results/probe/abs/abs.json`, `results/tables/T6_abs_readout.csv`. Status: **eksploracyjne**
(tylko `S_main`, zbiór T nietknięty). Odniesienie: trinuc 0,582, sonda Δ `down` 0,558,
trinuc + `pre` `down` (C) 0,610.

| Próba | `pre` | `rand` | P1: − trinuc | P2: `pre` − `rand` | P3: − `down` |
|---|---|---|---|---|---|
| A1 REF@257 | 0,591 | 0,550 | +0,009 [−0,004; +0,021], p_Holm 0,168 | +0,042 [+0,030; +0,053] | +0,033 |
| A2 REF+ALT@257 | 0,598 | 0,557 | +0,015 [+0,004; +0,026], p_Holm 0,016 | +0,040 [+0,030; +0,051] | +0,040 |
| A3 REF+ALT@256,257 | **0,606** | 0,575 | **+0,023** [+0,012; +0,033], p_Holm < 0,001 | **+0,030** [+0,021; +0,040] | +0,048 [+0,037; +0,058] |

**Reguła R5:** A* = A3 → **„odczyt bezwzględny potwierdzony”** (P1 ≥ +0,010 przy p_Holm < 0,05,
CI P2 > 0). Seedy 1–2, niewidziane w eksploracji: A3 `pre` 0,607, − trinuc +0,025 [+0,014; +0,035],
`pre` − `rand` +0,034 [+0,025; +0,044] — reguła spełniona także na nich. Zawyżenie zwycięzcy ≈ 0,008
(mniejsze niż przyrost P1).

**Rozkład AUC dla A3** (`pre` / `rand`): wewnątrz genu 0,601 / 0,576; wewnątrz klas trinuc
0,577 / 0,554; między klasami trinuc 0,575 / 0,554 (sonda Δ `down`: 0,526) — odczyt bezwzględny
odzyskuje szeregowanie klas kontekstu, które Δ odejmowała.

**Sondy pomocnicze** (poza Holmem i regułą):
- M (REF@255, bez wariantu): `pre` 0,571, `rand` 0,550, `pre` − `rand` +0,021 [+0,012; +0,030];
  − trinuc −0,012 [−0,025; +0,002]. Znaczna część sygnału to „miejsce”, nie zamiana — wyniku A
  nie nazywamy „efektem mutacji”.
- K (trinuc + A3): `pre` 0,620, `rand` 0,602; − trinuc +0,037 [+0,029; +0,045]; `pre` − `rand`
  +0,017 [+0,010; +0,025]; − C +0,010 [+0,003; +0,017] (istotne, ale małe).
- W (A3 z siatką C + [10, 100]): `pre` bez zmian (0,606; wybrane C te same), `rand` 0,575 →
  −0,001 [−0,002; +0,000]. Krawędź siatki nie zaniżała `rand`.

**Zastrzeżenia:** eksploracyjne; rejestr prób powstał po obejrzeniu seeda 0; efekty małe w skali
bezwzględnej (AUC ok. 0,61); domieszka 346 wariantów kodonu start (filtr F4) nieusunięta.

**Decyzje dla zespołu:** (1) status nowego odczytu — hipoteza wtórna na T (kandydat L2 `down`
i §10 bez zmian) albo jawna poprawka planu §10/§13.3 przed prerejestracją; (2) warianty kodonu
start / nonsense w `S_main` (zmiana danych = nowy tag); (3) ewentualne zmiany pretrainingu.

Narzędzia AI: Claude Code (Fable 5.2) — kod, uruchomienie, analiza.

## 2026-11-22 — Archiwizacja zmian OpenSpec e4–e7

Zarchiwizowano `e4-combined`, `e5-finetune`, `e6-stage0-probes`, `e7-abs-readout`
(`openspec/changes/archive/2026-11-22-*`); specyfikacje przeniesione do `openspec/specs/`
(`combined-probing`, `variant-finetuning`, `bidirectional-variant-features`, `absolute-state-readout`).
Ścieżki planów w kodzie i w plikach wyników (`openspec/changes/<nazwa>/design.md (commit …)`) zostają
bez zmian — są poprawne dla podanego commitu. Aktywna pozostaje `docs-teoria` (16/17).
Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-22 — Uzupełnienie: wyjaśnienia i ustalenia z rozmowy po E7 (bez zmian w kodzie)

Notatki dla zespołu i jury — rzeczy omówione w sesji, których nie było w poprzednich wpisach.

**Dlaczego model losowy (`rand`) z sondą ma AUC wyraźnie > 0,5.** Losowe są tylko wagi
transformera; sonda (regresja logistyczna) uczy się na etykietach normalnie. Losowy transformer to
stała, deterministyczna funkcja sekwencji: cztery litery dostają cztery różne wektory osadzeń
(dla sondy liniowej to tyle co one-hot), a uwaga z losowymi wagami w przybliżeniu uśrednia lewy
kontekst. Sonda A3 odczytuje więc z `rand` literę REF, ALT, następną literę i rozmyty skład
sąsiedztwa — prawie to samo co trinuc, tylko z szumem. Zgodne liczby: trinuc (bez modelu) 0,582;
`rand` + A3 0,575; `rand` + REF@255 0,550; `rand` bez sondy (zero-shot LLR) ≈ 0,51. Dlatego wkład
pretrainingu mierzymy jako `pre` − `rand` (A3: +0,030), a nie `pre` − 0,5.

**Czy odczyt bezwzględny da się zastosować do nowych wariantów.** Tak — potrzebuje tych samych
danych co Δ: genomu referencyjnego i wariantu (chromosom, pozycja, REF, ALT) → okno 512 nt
REF i ALT. Nie używa żadnej informacji z ClinVar poza etykietą do uczenia sondy.

**Stosunek do dokumentów projektu.** `TECHNICAL.md` §10 ustala Δ = h(ALT) − h(REF) i pooling
`down` jako „główny, ustalony z góry”; projekt prerejestracji §13.3 ma `"pooling": "down"`; §13.6
dopuszcza analizy wrażliwości „obok” wyniku głównego. Odczyt bezwzględny jest więc dozwolony jako
analiza dodatkowa, ale nie może po cichu zastąpić metody głównej. `results/prereg.json` i tag
`prereg` jeszcze nie istnieją, więc obie ścieżki są otwarte: (a) hipoteza wtórna na T, plan główny
bez zmian (rekomendacja asystenta — do potwierdzenia przez zespół); (b) jawna poprawka §10/§13.3
z datą i uzasadnieniem przed prerejestracją i przed otwarciem T.

**Co się robi, gdy zaplanowana metoda wypada słabo** (praktyka naukowa, omówione na prośbę
zespołu): wynik zaplanowanej metody raportuje się bez zmian; nową metodę znalezioną po fakcie
opisuje się jako eksploracyjną; potwierdza się ją na danych, których nie widziano przy jej
wyborze (tu: seedy 1–2, a docelowo zbiór T); plan zmienia się tylko jawnie, z datą, przed
odsłonięciem danych testowych. Tak zrobiono w E7: plan zacommitowany przed uruchomieniem,
zamknięty rejestr prób, korekta Holma, reguła decyzyjna z góry.

**Dodatkowe ustalenia z eksploracji** (jeden seed, orientacyjne):
- Baseline k-merów ma AUC 0,584 (w rozmowach padało błędnie „ok. 0,55”).
- Sonda nieliniowa (boosting) na Δ `near` L2: 0,588; na Δ `down` `rand`: 0,559.
- Ograniczenia wskazane w przeglądzie modelu, poza już zapisanymi: FASTA bez maskowania
  powtórzeń (model nie wie, co jest powtórzeniem), głowa dostrajania z LayerNorm gubi wielkość Δ,
  nić genu nie jest uwzględniana.

**Stan repozytorium:** lokalny `main` wyprzedza `origin` (commity E6, E7, archiwizacja) —
niewypchnięty; wypchnięcie na prośbę zespołu.

Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — PLAN: prerejestracja oceny na T (e4-prereg)

Plan zacommitowany przed zbudowaniem `results/prereg.json`: commit `1a8dc7d`
(`openspec/changes/e4-prereg/design.md`, G1–G8). **Decyzje zespołu z 2026-11-24:**
(1) metoda główna bez zmian — sonda Δ `down`, warstwa 2, C = 1 (TECHNICAL §10, reguła D3);
odczyt bezwzględny A3 tylko jako hipoteza wtórna; (2) domieszka 346 wariantów kodonu start
i 39 nonsense zostaje w danych (`data-v1`), zastrzeżenie w prerejestracji i sprawozdaniu;
(3) zakres: tylko prerejestracja, predykcje dla T osobno; (4) dobór hipotez wtórnych powierzony
asystentowi („żeby nie było do nas pytań”) — do akceptacji zespołu przed tagiem `prereg`.

Hipotezy na T: potwierdzające H3 (AUC > 0,5, test permutacyjny) i H1-T (główna > `rand` na tej
samej warstwie); wtórne z korektą Holma po 4: W1 A3(`pre`) > trinuc, W2 A3(`pre`) > A3(`rand`),
W3 trinuc + `pre` > trinuc + `rand`, W4 AUC wyniku −LLR `seq` < 0,5 (znak z §11.3 bez zmian).
Opisowo: trinuc + A3, AUC wewnątrz genów i klas trinuc. Prior genu odrzucony (geny T rozłączne
z `S_main`). C każdej metody: moda z foldów i seedów, remis → mniejsze.

Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — WYNIK: prerejestracja zapisana (e4-prereg)

`scripts/07g_prereg.py` (kod: commit `4eea7bc`) zbudował `results/prereg.json` i `results/prereg.md`
z deklaracji w sekcji `prereg` konfiguracji i z wyników `S_main`. Nic ze zbioru T nie było czytane.

**Parametry sond końcowych** (C = moda z foldów i seedów, remis → mniejsze):

| Metoda | Warstwa | C |
|---|---|---|
| główna: sonda Δ `down`, `pre` | 2 | 1 |
| `rand`, ta sama warstwa | 2 | 0,1 |
| `rand`, własna najlepsza warstwa | 1 | 0,01 |
| trinuc | — | 1 |
| k-mery | — | 1e-5 |
| trinuc + `pre` (C) / trinuc + `rand` (B) | 2 / 1 | 0,01 / 0,1 |
| A3 `pre` / A3 `rand` | 2 / 1 | 0,1 / 1 |
| trinuc + A3 `pre` | 2 | 0,01 |

Metoda główna zgodna z `layer_selection.json` (kontrola w kodzie). Uwaga: głosy foldów dla metody
głównej są rozproszone (C = 1: 6 z 15, C = 0,001: 5 z 15) — reguła była ustalona 2026-11-15, nie zmieniamy.

**Ochrona:** skrypt odmawia nadpisania istniejącego pliku; `tests/test_prereg.py` sprawdza przy
każdym `pytest`, że zapisany plik przechodzi walidację i że sumy SHA-256 czterech plików źródłowych
się zgadzają (sprawdzone: zmiana C metody głównej w kopii → niezgodność z regułą D3).
TECHNICAL §13.3 i §13.6 dostały dopiski z datą; §10 bez zmian.

**Do zrobienia przez zespół:** przeczytać `results/prereg.md` i zaakceptować → tag `prereg`.
Potem osobna zmiana: ekstrakcja cech T dla A3, sondy końcowe, predykcje, tag z §13.4.

`pytest -q`: 444 passed, 2 skipped. Narzędzia AI: Claude Code (Fable 5.2) — plan, kod, testy.

## 2026-11-24 — Tag `prereg` (K3 zaliczony)

Zespół przeczytał `results/prereg.md` i zaakceptował plan bez zmian (pytanie o „najlepsze modele”:
trinuc + A3 zostaje analizą opisową, nie hipotezą — mniej hipotez, ta sama liczba w sprawozdaniu).
Tag `prereg` wskazuje commit `8d97f44`; `git show prereg:results/prereg.json` równe plikowi na dysku.
Od tej chwili `prereg.json` się nie zmienia. Tag i commity lokalne — wypchnięcie na prośbę zespołu.
Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Archiwizacja zmiany OpenSpec e4-prereg

`e4-prereg` zarchiwizowana (`openspec/changes/archive/2026-11-24-e4-prereg`); specyfikacja
`preregistration` przeniesiona do `openspec/specs/`. Pole `plan` w `results/prereg.json` wskazuje
ścieżkę sprzed archiwizacji — poprawną dla commitu z tagiem `prereg`; pliku nie zmieniamy.
Aktywna pozostaje `docs-teoria` (16/17). Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — PLAN: predykcje dla T (e8-predict-t)

Plan zacommitowany przed jakąkolwiek ekstrakcją cech T i przed predykcjami: commit `4209712`
(`openspec/changes/e8-predict-t/design.md`, T1–T9). Zasada: ewaluacja ma być czystą arytmetyką
na pliku predykcji i etykietach — bez uczenia modeli po odsłonięciu.

**Decyzje (asystent, na prośbę zespołu „żeby nie było pytań”; do akceptacji w aneksie):**
- T2 pooling `site`: warstwa 2 (jak metoda główna), C z reguły prerejestracji.
- T3 „`stars ≥ 2`”: podzbiór T przy ewaluacji (gwiazdki 2026 są w pliku etykiet), bez nowych predykcji.
- T4 podział wariantowy: uczenie na całym `S_all` (81 579; dodatkowe 44 686 wariantów, wszystkie
  w genach T), metody: główna, `rand` L2, trinuc, k-mery; C z `prereg.json`.
- T6 próba generalna: ten sam kod przewiduje każdy fold `S_main` ze stałym C; próg zgodności
  z walidacją krzyżową 0,010; przekroczenie = stop i wyjaśnienie, bez zmiany metody.
- T8 błąd po odsłonięciu: wynik z otagowanych predykcji publikowany zawsze; błąd ewaluacji —
  poprawka i ponowne liczenie; błąd predykcji — nowe predykcje pod nowym tagiem, oba wyniki.

Uzupełnienia trafiają do aneksu `results/prereg_addendum.json` (tag `prereg-a1`), bez hipotez
i bez zmiany `prereg.json`. Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Aneks nr 1 do prerejestracji zapisany (e8-predict-t), czeka na akceptację

`scripts/08_predict_timetest.py --stage addendum` zbudował `results/prereg_addendum.json` i `.md`.
Aneks ma pustą listę hipotez i sumę SHA-256 niezmienionego `results/prereg.json`
(`git diff prereg -- results/prereg.json` puste). Wartości wyprowadzone przez kod:
pooling `site` na warstwie 2 — C `pre` 0,001 (8 z 15 głosów foldów), `rand` 0,1 (11 z 15);
podział wariantowy — `S_all` 81 579 = `S_main` 36 893 + 44 686 (wszystkie w genach T), 0 wspólnych
wariantów z T; próg próby generalnej 0,010. TECHNICAL §13.4 i §13.6 dostały dopiski z datą.
Do tej chwili nie powstały żadne cechy odczytu bezwzględnego dla T ani żadne predykcje.

**Do zrobienia przez zespół:** przeczytać `results/prereg_addendum.md` → tag `prereg-a1`.
`pytest -q`: 455 passed, 2 skipped. Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — PLAN: ewaluacja na T (e9-evaluate-t)

Plan zacommitowany przed kodem ewaluacji i przed odsłonięciem etykiet: commit `d817dff`
(`openspec/changes/e9-evaluate-t/design.md`, E1–E10). Ewaluacja = czysta funkcja pliku predykcji
i etykiet; lista metod, hipotez i α wyłącznie z `prereg.json` i aneksu.

**Rozstrzygnięcia zapisane z góry:**
- E4: H3 — test permutacyjny, ogon górny; H1-T — sparowany bootstrap, p dwustronne (ostrzejsze),
  potwierdzona tylko przy ΔAUC > 0.
- E5: W4 („AUC −LLR < 0,5”) — ogon dolny = test permutacyjny na wyniku z przeciwnym znakiem
  (znak metody bez zmian); p = 0 z bootstrapu → dolna granica 1/liczba powtórzeń przed korektą
  Holma; Holm po całej rodzinie wtórnej.
- E6: obok testu permutacyjnego CI z bootstrapu po genach; gdy prowadzą do różnych wniosków —
  jawna flaga, werdykt według testu z prerejestracji.
- E8: tabela testu czasowego ma nazwę T7 (T3 z TECHNICAL §16 zajęta przez sondy łączone).
- E9: próba na `S_main` tą samą funkcją; AUC seedów musi być równe wynikom walidacji krzyżowej.
- E10: właściwe uruchomienie tylko po tagu z §13.4 i na wyraźną prośbę zespołu.

Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Kod ewaluacji gotowy, próba na `S_main` zaliczona (e9-evaluate-t)

Napisano `src/wyrocznia/evaluate.py` i `scripts/09_evaluate_timetest.py` (tryby `--rehearsal`
i `--unseal`). **Trybu `--unseal` nie uruchamiano; etykiety T pozostają nieotwarte.**

**Próba na `S_main`** (ta sama funkcja ewaluacji na zapisanych OOF, wynik w
`results/timetest/rehearsal_eval/`): AUC każdego seeda 32 sond równe wynikom walidacji krzyżowej
(maks. różnica 1e-16); ogon dolny dla W4 działa (AUC −LLR 0,467, p = 0,0001); trzy uruchomienia
dały identyczne liczby. To próba kodu, nie wynik: liczby `S_main` były znane wcześniej.

Zgodnie z przewidywaniem z planu (E3) AUC wyniku uśrednionego po seedach jest nieco wyższe niż
średnia AUC seedów: metoda główna 0,561 (średnia seedów 0,558), A3 0,610 (0,606). Werdykty na T
opierają się na wyniku uśrednionym — tak metoda jest zapisana w prerejestracji.

**Znaleziony i poprawiony błąd:** podpisy na wykresie F3 zamieniały każdą kropkę na przecinek
(„pre_s0,,s2”); teraz przecinek dziesiętny dotyczy tylko liczb.

`metrics.permutation_test` dostał opcjonalny zwrot rozkładu AUC z permutacji (do F3); wynik
domyślny bez zmian (test). `pytest -q`: 491 passed, 3 skipped.
Narzędzia AI: Claude Code (Fable 5.2) — plan, kod, testy, próba.

## 2026-11-24 — WYNIK: predykcje dla T zapisane (e8-predict-t), czekają na tag

Kolejność zdarzeń: tagi `prereg` i `prereg-a1` wypchnięte na GitHub → kod ewaluacji wypchnięty
(`a5aa82f`) → dopiero potem powstał plik predykcji. Etykiety T nieotwarte.

**Cechy** (`--stage features`, ok. 39 min, 305 MB poza repozytorium): stany bezwzględne T dla
6 modeli (7 303 wiersze; `causal_max` 0; maks. różnica względem `T_site` ≤ 0,001); zbiór dodatkowy
X = `S_all` minus `S_main` (44 686): okna z kontrolą REF, Δ `down` L2 dla 6 modeli, trinuc, k-mery.

**Próba generalna na `S_main`** (ten sam kod, stałe C z prerejestracji, 6,5 min) — **zaliczona**,
próg 0,010, największa różnica względem walidacji krzyżowej +0,0036:

| Sonda | C | Próba | CV | Różnica |
|---|---|---|---|---|
| główna (`main`) | 1 | 0,5606 | 0,5582 | +0,0023 |
| `rand_same` / `rand_own` | 0,1 / 0,01 | 0,5422 / 0,5398 | 0,5411 / 0,5405 | +0,0011 / −0,0007 |
| trinuc / k-mery | 1 / 1e-5 | 0,5856 / 0,5874 | 0,5822 / 0,5837 | +0,0034 / +0,0036 |
| trinuc + `pre` / trinuc + `rand` | 0,01 / 0,1 | 0,6110 / 0,6004 | 0,6098 / 0,6005 | +0,0012 / −0,0000 |
| A3 `pre` / A3 `rand` / trinuc + A3 | 0,1 / 1 / 0,01 | 0,6073 / 0,5767 / 0,6200 | 0,6056 / 0,5752 / 0,6195 | +0,0018 / +0,0015 / +0,0005 |
| `site` `pre` / `rand` | 0,001 / 0,1 | 0,5461 / 0,5381 | 0,5450 / 0,5366 | +0,0011 / +0,0016 |

Sond podziału wariantowego nie da się sprawdzić tą próbą (brak odniesienia z walidacji krzyżowej).

**Predykcje** (`--stage predict`, 2,4 min): `results/timetest/predictions.parquet`, 7 303 wiersze
× 74 kolumny, bez wartości pustych, SHA-256 `e21ee387dd79b6d5…`; 40 sond końcowych (współczynniki
w `results/timetest/models/`); 0 ostrzeżeń o zbieżności. Drugie uruchomienie dało plik identyczny.
Manifest: sumy 110 plików wejściowych, parametry sond, commit kodu `a5aa82f`.

**Obserwacje** (`checks.json`; tylko do raportu, nie zmieniają metody): średni wynik na T bliski
średniemu na zbiorze uczącym (np. główna 0,493 vs 0,490); korelacja wyników między seedami na T:
główna 0,85–0,87, A3 0,88–0,90, `rand` 0,95–0,96; rozkład klas trinukleotydu T różni się od
`S_main` (odległość całkowitej wariacji 0,115). Żadna z tych liczb nie mówi nic o trafności.

**Do zrobienia przez zespół:** akceptacja → tag z TECHNICAL §13.4 na commicie z plikiem predykcji
(ręcznie), wypchnięcie; ewaluacja (`e9-evaluate-t`, zadania 5.x) tylko na wyraźną prośbę.
`pytest -q`: 492 passed, 2 skipped. Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Tag `predictions-sealed` (predykcje zamrożone)

Zespół zaakceptował predykcje. Tag `predictions-sealed` postawiony ręcznie (`git tag`) na commicie
`ea2666f`; suma SHA-256 pliku `results/timetest/predictions.parquet` pod tagiem równa sumie
w `manifest.json` (`e21ee387dd79b6d5…`). Od tej chwili plik predykcji się nie zmienia.
Etykiety T nadal nieotwarte; ewaluacja (`scripts/09_evaluate_timetest.py --unseal`) tylko na
wyraźną prośbę zespołu. Tag i commit lokalne — wypchnięcie na prośbę zespołu.
`e8-predict-t`: 16/16 zadań. Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — WYNIKI: test czasowy na zbiorze T (e9-evaluate-t) — K4

Etykiety T odsłonięte **raz**, na wyraźną prośbę zespołu, po tagu `predictions-sealed` (wypchniętym
wcześniej na GitHub). `scripts/09_evaluate_timetest.py --unseal`, kod z commitu `36cce31`
(ewaluacja bez zmian od `a5aa82f`); kontrole dostępu przeszły (tag, plik predykcji = wersja pod
tagiem i manifest, prerejestracja i aneks bez zmian, suma pliku etykiet). Wyniki:
`results/timetest/metrics.json`, `results/tables/T7_timetest.csv`, `results/figures/F3_timetest.*`.
Werdykty poniżej są dokładnie takie, jak dała reguła z prerejestracji — bez reinterpretacji.

**Zbiór:** 7 303 historyczne VUS, 1 134 geny; w 2026: 5 153 łagodne (VUS→B), 2 150 chorobotwórczych (VUS→P).

**Hipotezy** (α = 0,05; wtórne z korektą Holma po 4):

| Id | Treść | Wynik | p | p_Holm | Werdykt |
|---|---|---|---|---|---|
| **H3** | AUC metody głównej > 0,5 | AUC 0,5455 [0,5276; 0,5656] | 0,0001 | — | **potwierdzona** |
| **H1-T** | główna > `rand` (ta sama warstwa) | Δ +0,0070 [−0,0083; +0,0227] | 0,386 | — | **niepotwierdzona** |
| W1 | A3(`pre`) > trinuc | Δ +0,0040 [−0,0154; +0,0229] | 0,678 | 1 | niepotwierdzona |
| W2 | A3(`pre`) > A3(`rand`) | Δ +0,0237 [+0,0101; +0,0388] | < 0,001 | 0,004 | **potwierdzona** |
| W3 | trinuc + `pre` > trinuc + `rand` | Δ +0,0078 [+0,0021; +0,0132] | 0,006 | 0,018 | **potwierdzona** |
| W4 | AUC wyniku −LLR < 0,5 | AUC 0,5261 [0,5082; 0,5436] | ≈ 1 | 1 | niepotwierdzona |

Flag rozbieżności testu permutacyjnego i CI po genach nie ma (H3: CI > 0,5; W4: CI nie leży poniżej 0,5).
Żadne powtórzenie bootstrapu nie zostało pominięte.

**Metody (AUC [CI 95%]; w nawiasie średnia ± SD pojedynczych seedów):**

| Metoda | AUC na T | na `S_main` (CV) |
|---|---|---|
| główna: sonda Δ `down` | 0,5455 [0,5276; 0,5656] (0,543 ± 0,003) | 0,558 |
| `rand`, ta sama warstwa | 0,5381 [0,5162; 0,5631] (0,538 ± 0,004) | 0,541 |
| `rand`, własna warstwa | 0,5434 [0,5201; 0,5680] | 0,541 |
| trinuc | 0,5940 [0,5793; 0,6098] | 0,582 |
| k-mery | 0,5654 [0,5457; 0,5886] | 0,584 |
| −LLR `seq` (zero-shot) | 0,5261 [0,5082; 0,5436] | 0,467 |
| trinuc + `pre` Δ | 0,6034 [0,5881; 0,6185] | 0,610 |
| trinuc + `rand` Δ | 0,5957 [0,5814; 0,6105] | 0,600 |
| A3 `pre` | 0,5980 [0,5810; 0,6145] (0,595 ± 0,003) | 0,606 |
| A3 `rand` | 0,5743 [0,5575; 0,5913] | 0,575 |
| trinuc + A3 `pre` | **0,6222** [0,6074; 0,6367] | 0,620 |

Metoda główna, metryki progowe: macro-F1 0,505, zrównoważona dokładność 0,528, PR-AUC 0,310,
macierz pomyłek [[2741, 2412], [1023, 1127]] (wiersze: prawda B, P). Trinuc: 0,533 / 0,569 / 0,377.

**Analizy opisowe (bez reguły decyzyjnej):**
- główna − trinuc: **−0,0486** [−0,0721; −0,0233] — zgodne z oczekiwaniem zapisanym w prerejestracji
  (główna < trinuc); główna − k-mery −0,0198 [−0,0453; +0,0068]; główna − (−LLR) +0,0199
  [−0,0103; +0,0524]; główna − `rand` na własnej warstwie +0,0018 [−0,0143; +0,0188].
- trinuc + A3 − trinuc: **+0,0283** [+0,0137; +0,0425].
- AUC wewnątrz genów (303 geny z obiema klasami): główna 0,536, `rand` 0,522, trinuc 0,608,
  A3 `pre` 0,590, A3 `rand` 0,569, trinuc + A3 0,621.
- AUC wewnątrz klas trinukleotydu (187 klas z obiema klasami etykiet): główna 0,554, `rand` 0,541,
  A3 `pre` 0,577, A3 `rand` 0,558, −LLR **0,449**.

**Analizy wrażliwości (bez reguły decyzyjnej):**
- Pooling `site`: `pre` 0,5535 [0,5329; 0,5775], `rand` 0,5341; `pre` − `rand` +0,0196
  [+0,0077; +0,0311]; `site` − `down` dla `pre` +0,0084 [−0,0046; +0,0228].
- Gwiazdki 2026 ≥ 2: 1 931 wariantów (978 B / 953 P); główna 0,549 [0,513; 0,584], `rand` 0,526,
  trinuc 0,602, A3 `pre` 0,606, trinuc + A3 0,632 [0,608; 0,658].
- Podział wariantowy (uczenie na `S_all`): główna 0,5691 (+0,0237 względem podziału genowego),
  `rand` 0,5549 (+0,0166), trinuc 0,6291 (+0,0346), k-mery 0,6323 (+0,0671); główna − trinuc
  w tym podziale −0,0595 [−0,0842; −0,0336]. Zastrzeżenie z aneksu: mierzy także pamiętanie okolicy.

**Co z tego wynika wprost (bez wykraczania poza reguły):**
1. H3 potwierdzona: metoda główna rozróżnia przyszłe reklasyfikacje VUS lepiej niż przypadek,
   ale słabo (AUC 0,545) i wyraźnie gorzej niż trinuc.
2. H1-T niepotwierdzona: na T przewaga metody głównej nad modelem losowym (+0,007) nie odróżnia
   się od zera. Na `S_main` H1 było „istotne, ale małe” (+0,018) — na T tego nie odtworzono.
3. Wkład pretrainingu widać w dwóch hipotezach wtórnych: W2 (odczyt bezwzględny, +0,024) i W3
   (ponad trinuc, +0,008).
4. W1 niepotwierdzona: odczyt bezwzględny nie przebija trinuc na T (+0,004), choć na `S_main`
   przebijał (+0,023, eksploracyjnie).
5. W4 niepotwierdzona: odwrócony znak LLR z `S_main` (0,467) nie powtarza się na T (0,526).
   Obserwacja opisowa: wewnątrz klas trinukleotydu AUC −LLR na T to 0,449.

**Odstępstwa i uwagi:** tabela ma nazwę T7 (T3 zajęta); nic nie liczono poza listą z prerejestracji
i aneksu; etykiet pojedynczych wariantów T nie zapisano w repozytorium. Zgodnie z aneksem (zasada
po odsłonięciu) wynik z otagowanych predykcji jest ostateczny; ewentualne poprawki kodu ewaluacji
— z wpisem w `results/timetest/eval_runs.jsonl`.

`pytest -q`: 491 passed, 3 skipped. Narzędzia AI: Claude Code (Fable 5.2) — uruchomienie, zestawienie.

## 2026-11-24 — Archiwizacja zmian OpenSpec e8-predict-t i e9-evaluate-t

Zarchiwizowano `e8-predict-t` i `e9-evaluate-t` (`openspec/changes/archive/2026-11-24-*`);
specyfikacje `timetest-predictions` i `timetest-evaluation` przeniesione do `openspec/specs/`.
Pola `plan` w `results/prereg_addendum.json` i w docstringach modułów wskazują ścieżki sprzed
archiwizacji — poprawne dla commitów pod tagami; plików pod tagami nie zmieniamy.
Aktywna pozostaje `docs-teoria` (16/17). Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — PLAN: mutageneza in silico i wykresy (e10-mutagenesis-figures)

Plan zacommitowany przed losowaniem wariantów: commit `2ef4d96`
(`openspec/changes/e10-mutagenesis-figures/design.md`, M1–M6). Status: **opisowy**, bez hipotez.

**Reguła wyboru (M1):** po 5 wariantów T z kategorii TP, TN, FP, FN metody głównej (`pred_main`
vs etykieta 2026); w kategorii tasowanie generatorem o ziarnie [0, numer kategorii]; brane kolejno
warianty, których gen nie został jeszcze wybrany. Wybór wykonuje tryb `--select-mutagenesis`
skryptu 09 (jedyny z dostępem do etykiet), po tych samych kontrolach co ewaluacja. Dobierania
z `S_main` (§15) nie implementujemy — każda kategoria T ma ponad 1 000 wariantów.

**Kontrola i skala (M3–M4):** te same mapy dla modelu losowego (sondy `rand_same`); wynik bazowy
musi zgadzać się z plikiem predykcji (tolerancja 0,005); zmiany odniesione do SD wyników na T.

**Zasady interpretacji zapisane z góry (M5):** (1) analiza opisowa, 20 wariantów, bez testów;
(2) asymetria lewo/prawo wynika częściowo z konstrukcji cechy (model przyczynowy, pooling `down`)
i nie jest interpretowana biologicznie; (3) wzorzec wspólny dla `pre` i `rand` przypisujemy
architekturze i sondzie; (4) metoda główna ma na T AUC 0,545 i nie różni się istotnie od modelu
losowego — mapy pokazują, na co reaguje słaba sonda.

Poza zakresem: mutageneza dla odczytu bezwzględnego A3. Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — WYNIKI: mutageneza in silico i wykresy F2, F4–F6 (e10-mutagenesis-figures)

Status: **analiza opisowa**, bez hipotez, testów i werdyktów. Nic nie zmienia w wynikach testu czasowego.

**Wybór wariantów** (`scripts/09_evaluate_timetest.py --select-mutagenesis`, po kontrolach dostępu,
reguła z planu, ziarno 0): 20 wariantów T w 20 różnych genach, po 5 na kategorię —
TP: ACVRL1, PAH, MYH7, CHD8, COL6A1; TN: SLC6A8, COL1A1, COL5A1, DNAH11, KCNH1;
FP: NF1, KMT2D, COPA, FOXP1, CXCR4; FN: LMNA, DNAH5, ERLIN2, COL7A1, RYR2.
Lista: `results/mutagenesis/selected.csv` (zawiera etykiety 2026 tych 20 wariantów — wymóg §15).
Etykiety T były czytane drugi raz wyłącznie do tego losowania; wiersz w `eval_runs.jsonl`.

**Obliczenie** (`scripts/10_mutagenesis.py`, 4,9 min na MPS): 300 zamian na wariant (pozycje ±50,
3 litery) jednocześnie w REF i ALT, 6 020 par okien na model, wynik z zapisanych współczynników
sond końcowych. **Kontrola poprawności:** wynik bazowy policzony na nowo zgadza się z plikiem
predykcji do 0,0004 (`pre`) i 0,0001 (`rand`) przy tolerancji 0,005.

**Liczby zbiorcze** (`results/mutagenesis/summary.json`):

| | model po pretrainingu | model losowy (kontrola) |
|---|---|---|
| SD wyników sondy na T (skala odniesienia) | 0,0761 | 0,0473 |
| średnia |Δ wyniku| po wszystkich zamianach | 0,0066 | 0,0011 |
| największa |Δ| | 0,0873 | 0,0047 |
| średnia z największej |Δ| na wariant | 0,0475 (0,62 SD) | 0,0030 (0,06 SD) |
| udział zamian z |Δ| > SD | 0,0002 | 0 |
| średnia z max_b |Δ|: blisko (≤ 5 nt) / daleko (> 25 nt) | 0,0261 / 0,0058 | 0,0018 / 0,0015 |
| średnia z max_b |Δ|: lewa / prawa strona | 0,0100 / 0,0103 | 0,0015 / 0,0018 |
| największa |Δ| na wariant według kategorii (TP / TN / FP / FN) | 0,049 / 0,044 / 0,044 / 0,053 | 0,003 / 0,004 / 0,002 / 0,003 |

**Obserwacje (według zasad M5 zapisanych z góry):**
1. Sonda na modelu po pretrainingu reaguje na pojedynczą zamianę litery kilkanaście razy mocniej
   niż sonda na modelu losowym (0,62 SD vs 0,06 SD wyniku na wariant). Tego wzorca nie ma
   w kontroli, więc nie wynika z samej architektury i sondy.
2. Wrażliwość `pre` jest skupiona przy wariancie: ok. 4,5 raza większa w odległości ≤ 5 nt niż
   > 25 nt; u `rand` profil jest płaski.
3. Oczekiwana z konstrukcji cechy asymetria lewo/prawo nie wystąpiła (0,0100 vs 0,0103) — nie
   interpretujemy tego.
4. Pojedyncza zamiana prawie nigdy nie przesuwa wyniku o więcej niż jedną SD (0,02% zamian) —
   efekty są małe względem rozrzutu wyników.
5. Kategorie trafności nie różnią się wyraźnie (po 5 wariantów — tylko opisowo).
6. Zastrzeżenie: metoda główna ma na T AUC 0,545 i nie różni się istotnie od modelu losowego
   (H1-T). Mapy pokazują, że reprezentacje po pretrainingu są wrażliwe na lokalną sekwencję,
   a nie że ta wrażliwość przekłada się na trafne rozróżnianie wariantów.

**Wykresy** (`scripts/11_figures.py`, `scripts/10_mutagenesis.py`):
- F2 `F2_roc_S` — ROC na `S_main` (6 metod, AUC zgodne z wynikiem próby ewaluacji).
- F4 `F4_confusion` — macierze pomyłek metody głównej: `S_main` (OOF) TN 16 349 / FP 14 943 /
  FN 2 496 / TP 3 105; T: 2 741 / 2 412 / 1 023 / 1 127 (z zapisanych wyników, bez etykiet).
- F5 `F5_learning_curve` — 3 seedy, końcowa strata walidacyjna 1,1531 / 1,1536 / 1,1556; dane
  krzywych w `results/tables/F5_learning_curve.csv` (logi treningu nie są w repozytorium).
- F6 — 20 map (`F6_mutagenesis_<id>`) i wykres zbiorczy (`F6_mutagenesis_summary`).

Komplet wykresów z TECHNICAL §16: F1–F6. `pytest -q`: 504 passed, 4 skipped.
Narzędzia AI: Claude Code (Fable 5.2) — plan, kod, testy, uruchomienie, zestawienie.

## 2026-11-24 — Archiwizacja zmiany OpenSpec e10-mutagenesis-figures

`e10-mutagenesis-figures` zarchiwizowana (`openspec/changes/archive/2026-11-24-e10-mutagenesis-figures`);
nowa specyfikacja `in-silico-mutagenesis`, a `result-figures` uzupełniona o wykresy F2, F4, F5, F6.
Aktywna pozostaje `docs-teoria` (16/17). Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — PLAN: materiały końcowe (e11-docs-release)

Plan zacommitowany przed zmianą strony: commit `2315b2a` (`openspec/changes/e11-docs-release/design.md`, D1–D7).
**Decyzje zespołu (2026-11-24):** (1) nie robimy `scripts/run_all.sh` — procedurę uruchomienia
opisuje README (odstępstwo od PLAN_REALIZACJI i TECHNICAL §18); (2) zakaz wyników T na stronie
teorii zostaje zniesiony tą zmianą (po tagu `predictions-sealed` i odsłonięciu) i zastąpiony
wymogiem źródeł dla każdej liczby o T; (3) sprawozdanie, poster i prezentacja to praca zespołu —
tu powstają tylko tabele z wyników i szkic oznaczony „SZKIC”; regulaminu konkursu nie ma
w repozytorium; (4) po zakończeniu: tag `v1.0`, archiwizacja i wypchnięcie bez dodatkowego pytania.
Zasada narracji (D1): wyniki niepotwierdzone pokazujemy tak samo jak potwierdzone.
Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Materiały końcowe i wydanie v1.0 (e11-docs-release)

**Strona teorii** (`docs/teoria.html`, 305 KB, nadal jeden samodzielny plik): nowe rozdziały
11 „Dalsze eksperymenty na S_main” (sondy łączone, dostrajanie, etap 0, dlaczego trinuc wygrywa,
odczyt bezwzględny, dlaczego model losowy > 0,5 — każdy wynik z plakietką „eksploracyjne”
i informacją, czy potwierdził się na T) i 12 „Test czasowy na T” (oś czasu z tagami, 6 hipotez
z werdyktami, 10 metod, analizy opisowe i wrażliwości, mutageneza, osadzone wykresy F3 i zbiorczy
F6, lista „czego nie wolno nam twierdzić”); w rozdziale 9 dopisany aneks i jedno otwarcie plomby;
10 nowych pytań jury (razem 31), 10 nowych haseł słowniczka; poprawione zdania w czasie przyszłym.
Liczb ze źródłem jest teraz 208 (było 29); wszystkie nowe liczby wstawił generator czytający
`results/`, nie ręka.

**Test strony:** zakaz źródeł `results/timetest/` zniesiony (decyzja zespołu, po tagu
`predictions-sealed` i odsłonięciu); w zamian: każda hipoteza z prerejestracji musi mieć na
stronie wiersz z werdyktem równym `metrics.json`, tagi wymienione na stronie muszą istnieć, zakaz
pozostaje dla próby ewaluacji na `S_main` i dla etykiet wariantów. Wymaganie w `docs-teoria`
(`theory-guide`) zmienione jawnie, z datą.

**README:** pełna procedura uruchomienia (kroki 0–12 z czasem i sprzętem), co da się powtórzyć,
stan plomby, tagi, mapa wyników. **Tabele do sprawozdania:** `scripts/12_report_tables.py` →
`docs/sprawozdanie_tabele.md` (z wyników; test pilnuje aktualności). **Szkic sprawozdania:**
`docs/sprawozdanie_szkic.md` — oznaczony „SZKIC”, z miejscami do uzupełnienia przez zespół.
Dopiski z datą w `PLAN_REALIZACJI.md` (stan faktyczny) i TECHNICAL §16, §18.

**Errata:** w kilku dzisiejszych wpisach i w CLAUDE.md AUC metody głównej na T podano jako 0,546;
dokładna wartość to 0,54547, czyli po zaokrągleniu **0,545**. Poprawiono w tekście; tabele
i `metrics.json` były poprawne (0,5455). W zarchiwizowanym planie `e10-mutagenesis-figures`
zostaje 0,546 (dokument historyczny). Błąd wyszedł przy generowaniu tabel z plików wyników.

**Znalezione przez strażnika plomby:** nazwa taga predykcji trafiła do `src/wyrocznia/report.py`;
test `test_sealed_access` to wykrył, lista tagów przeniesiona do `configs/default.yaml`.

**Odstępstwa i rzeczy niezrobione przy wydaniu v1.0:**
1. Brak `scripts/run_all.sh` — decyzja zespołu; procedura w README.
2. Kontrola na „czystym” komputerze — niewykonana (zadanie dla człowieka).
3. Przegląd `docs/teoria.html` w przeglądarce (jasny/ciemny motyw, telefon) i merytoryczny przez
   członka zespołu — niewykonany; zadanie 7.1 w `docs-teoria` pozostaje otwarte i obejmuje nowe rozdziały.
4. Sprawozdanie, poster, prezentacja — praca zespołu; regulaminu konkursu nie było w repozytorium.
5. Domieszka 346 wariantów kodonu start i 39 nonsense w `S_main` — bez zmian, zastrzeżenie.
6. Eksperymenty E4–E7 mają status eksploracyjny; mutageneza — opisowy.

Tag `v1.0`, archiwizacja zmiany i wypchnięcie — bez dodatkowego pytania, zgodnie z poleceniem
zespołu z 2026-11-24. `pytest -q`: 519 passed, 3 skipped.
Narzędzia AI: Claude Code (Fable 5.2) — plan, treść strony, README, generator tabel, szkic, testy.

## 2026-11-24 — Archiwizacja e11-docs-release i tag `v1.0`

`e11-docs-release` zarchiwizowana (`openspec/changes/archive/2026-11-24-e11-docs-release`), nowa
specyfikacja `project-release` w `openspec/specs/`. Tag `v1.0` postawiony na commicie z tym wpisem
i wypchnięty razem z gałęzią `main`. Aktywna pozostaje tylko `docs-teoria` (zadanie 7.1: przegląd
strony przez człowieka). Narzędzia AI: Claude Code (Fable 5.2).

## 2026-11-24 — Demonstrator i wypełnione sprawozdanie konkursowe (sesja 2, maszyna Michała)

**Zrobiono:** (1) **`docs/demonstrator.html`** — obiecany we wniosku (zad. 5) demonstrator
„reakcji modelu na mutację”: jeden samodzielny plik offline w stylu `teoria.html`; 20 wariantów T
z mutagenezy (kafelki wg TP/TN/FP/FN), wynik sondy głównej wariantu na tle histogramu całego T
(7 303), mapa wrażliwości ±50 nt (pre vs rand na wspólnej skali, tooltip z trzema zamianami,
sekwencja z genomu pod słupkami) i krzywa „AUC vs warstwa” z T2; design minimalistyczny
(biel/czerń/szarości, bez trybu ciemnego — na prośbę zespołu po pierwszej wersji w palecie
`teoria.html`); dane osadzone w bloku JSON,
zgodność ze źródłami (`selected.csv`, `delta_scores.parquet`, `predictions.parquet`, `T2_probe.csv`,
`data/genome/`) sprawdza nowy **`tests/test_demonstrator.py`** (7 testów; sekwencje pomijane, gdy
genomu nie ma na dysku). `pytest -q`: **526 passed, 3 skipped**. (2) **Sprawozdanie z realizacji**
(załącznik 2 regulaminu): wypełniony `docs/Sprawozdanie_Naukolatek_Wyrocznia_DNA.docx` — szablon
organizatora modyfikowany na poziomie XML (nagłówki z logotypami i bloki podpisów nietknięte);
treść na bazie `docs/sprawozdanie_szkic.md` i `docs/sprawozdanie_tabele.md`, przełożona na układ
konkursu: cel (z H1–H3 i werdyktami), metodologia (lejek filtrów, plomba, prerejestracja, 3 ziarna),
realizacja zadań 1–5 z wniosku z kosztami i uzasadnieniami, rezultaty z tabelą 6 hipotez,
rys. F1/F3/F6 + zrzut demonstratora, tabela kosztów.

**Decyzje i fakty od zespołu (Michał):** okres realizacji 1.10–30.11.2026; osoba odpowiedzialna za
raport: Michał Karonczyk; koszty poniesione: MacBook Air M5 24 GB/512 GB **7 499 zł** (plan 6 999),
SSD 256 GB **305 zł** (plan: 1 TB / 400 zł — wystarczyła mniejsza pojemność), hub USB-C **169 zł**
(plan 150); poster A0 (plan 150 zł) **nie został kupiony — zabrakło budżetu** (wyższa cena laptopa);
w tabeli 0 zł z adnotacją, materiały na finał w wersji elektronicznej / wydruk we własnym zakresie;
razem poniesione 7 973 zł wobec 7 699 zł planu (przekroczenie 274 zł po stronie laptopa —
do wyjaśnienia z organizatorem, czy wymaga korekty). Konsultacje z opiekunem odbywały się — w
sprawozdaniu zapisane ogólnie. Demonstrator zbudowany na tej sesji właśnie po to, żeby zapis we
wniosku był pokryty rzeczywistym produktem.

**Odstępstwo od zasady 8 (jedno zadanie na sesję):** na wyraźną prośbę zespołu sesja objęła
demonstrator + sprawozdanie; wcześniej w tej samej sesji scalono też zaległy lokalny wpis
o `docs/prezentacja.html` (sesja 2026-11-18, nigdy nie scommitowana) z historią z GitHuba.

**Do zrobienia przez zespół:** przeczytać sprawozdanie zdanie po zdaniu (zwł. streszczenie, koszty,
fragmenty o konsultacjach i harmonogramie), podpisy; zaktualizować
`docs/prezentacja.html` przed pokazaniem opiekunowi (liczby z 18.11); scommitować nowe pliki.

**Narzędzia AI:** Claude Code (Opus 5) — demonstrator z testem, ekstrakcja danych z wyników,
wypełnienie szablonu DOCX, treść sprawozdania na bazie szkicu i tabel; fakty o kosztach i metryczce
podał zespół.

## 2026-11-27 — Pakiet do oddania organizatorowi (sesja na maszynie Michała)

**Zrobiono:** komplet do złożenia zgodnie ze s. 8 regulaminu (kody źródłowe + procedury uruchomienia
+ wykaz utworów): (1) **`docs/Wykaz_utworow_Wyrocznia_DNA.docx`** — 13 pozycji (oprogramowanie,
README/instrukcja, dokumentacja, sprawozdanie, teoria.html, demonstrator, prezentacja, dziennik,
prerejestracja, wykresy, tabele, raport QC, zbiory danych), z uwagą o narzędziach AI i miejscem na
podpis; (2) **`Wyrocznia_DNA_NAUKOLATEK_pakiet.zip`** (17,7 MB, 467 plików, w korzeniu repo —
nie commitować): `CZYTAJ_MNIE.txt` + `sprawozdanie/` + `wykaz_utworow/` + `kod/` (pełne drzewo
robocze śledzone w Git + demonstrator i jego test; **bez** 158 pośrednich `oof_*.parquet` ze
`results/probe/` — 102 MB, są na GitHubie, co wyjaśnia CZYTAJ_MNIE) + `dane/` (S_all, S_main,
T_ids, lejki, MANIFEST — bez plomby) + `wyniki/` (kopie F1–F6 i T1–T7); (3) w sprawozdaniu pełny
adres repo (https://github.com/TeamMichal-Alexander/genomic-variant-predictor) i wzmianka
o paczce ZIP — docx przebudowany. Wcześniej w tej sesji: redesign demonstratora na
minimalistyczny i zamiana długich myślników na "-" (prośby zespołu), zrzut Rys. 4 odświeżony.

**Do zrobienia przed wysyłką (zespół):** podpisy na sprawozdaniu (osoba odpowiedzialna, opiekun
z uczelni, nauczyciel, dyrektor + pieczątka) i na wykazie utworów; **commit i push nowych plików**
(demonstrator, test, sprawozdanie, wykaz) — paczka i sprawozdanie odsyłają do repo, więc repo musi
je zawierać; decyzja, co z **`docs/prezentacja.html`** (w paczce i wykazie, ale liczby z 18.11 —
zaktualizować albo usunąć z wykazu); rozważyć GitHub Release z 6 checkpointami modeli (u Alexandra;
wniosek wymieniał checkpointy jako rezultat zad. 2, w paczce jest tylko procedura treningu);
sprawdzić w regulaminie formalną drogę złożenia (portal/e-mail/wersja papierowa).

**Narzędzia AI:** Claude Code (Opus 5) — wykaz utworów, skrypt paczki, CZYTAJ_MNIE, aktualizacja
sprawozdania; zawartość zaakceptował Michał.

## 2026-11-27 — Prezentacja finałowa (PDF) i commit materiałów

**Zrobiono:** `docs/prezentacja_final.html` → **`docs/Prezentacja_final_Wyrocznia_DNA.pdf`**
(19 stron 16:9: 14 slajdów głównych + przerywnik + 4 zapasowe Z1–Z4 do pytań). Układ według
wniosku: problem (VUS) → pytanie i H1–H3 → znaczenie → dane (lejek) → model → sondowanie →
uczciwość (oś czasu tagów) → wynik 1 (warstwy, S_main) → eksperymenty dodatkowe (eksploracja:
dostrajanie, sondy łączone, odczyt bez odejmowania) → wynik 2 (test czasowy, wykres z CI) →
werdykty 6 hipotez → wnioski (w tym mutageneza ≈16×) → podziękowania. Zapasowe: Z1 szczegóły
modelu/treningu, Z2 pełna tabela hipotez z p, Z3 „dlaczego odejmowanie szkodzi”, Z4 ograniczenia
i analizy wrażliwości. **Design na prośbę zespołu:** minimalistyczny, biel + granat/niebieski
(skojarzenie z DNA), bez drobnych tekstów; terminy tłumaczone w nawiasach albo w słowniczku na
dole slajdu; wykresy rysowane od nowa (SVG) z **kompletnymi osiami i legendami** (uwaga zespołu
do wcześniejszych). Liczby przepisane z `results/` (źródła w komentarzu pliku); bez testu
zgodności — jak `prezentacja.html`, migawka (po zmianie wyników eksport ponowić:
Chrome `--headless --print-to-pdf`). Alexander dorzuci swoje poprawki do HTML. `pytest -q`:
526 passed, 3 skipped.

**Narzędzia AI:** Claude Code (Opus 5) — treść i skład slajdów, wykresy, eksport PDF;
wytyczne designu i zakresu od Michała.

## 2026-11-27 — Prezentacja: poprawki po uwagach zespołu (v2)

**Problem wykryty przez zespół:** w wyeksportowanym PDF **nie było wykresów** — rysował je
JavaScript, którego Chrome nie wykonał przy `--print-to-pdf` (podgląd HTML wyglądał dobrze,
więc pierwsza kontrola tego nie złapała). **Naprawa u źródła:** wykresy to teraz **statyczne SVG**
wpisane w plik przez `scratchpad/build_deck.py` (deck bez JS; PDF = podgląd z definicji);
kontrola jakości robiona od tej pory **na samym PDF** (rasteryzacja PyMuPDF).

**Pozostałe uwagi zespołu wdrożone:** 12 slajdów głównych zamiast 14 (połączone: model+metoda
pomiaru; wynik testu czasowego+werdykty) · tytuły slajdów czarne, niebieski oszczędnie ·
werdykty zwykłym tekstem zielonym/czerwonym zamiast „plakietek” · mniej kafelków — liczby
w stylu pitch-decków (cienka linia nad liczbą), notki boczne bez tła · **kod QR do repozytorium**
(slajd tytułowy mały + duży na „Dziękujemy”; generowany lokalnie biblioteką qrcode, wklejony
jako data-URI). Układ: 12 + przerywnik + 4 zapasowe = 17 stron.

**Narzędzia AI:** Claude Code (Opus 5); uwagi do designu i treści — Michał.

## 2026-11-27 — Checkpointy modeli od Alexandra: zweryfikowane i dołączone do oddania

Alexander przekazał `checkpoints-v1.0.zip` (218 MB): `pre_s0..s2` (krok 16 000) i `rand_s0..s2`
(krok 0) z `meta.json` i `log.csv`. **Weryfikacja na maszynie Michała:** SHA-256 całego archiwum
zgodny (`610c8e63…aebc`), wszystkie 18 plików zgodne z `checkpoints/SHA256SUMS`, kontrolne
załadowanie `pre_s0` kodem projektu — 4 871 424 parametry, krok 16 000. Rozpakowane do
`checkpoints/` (poza Git, jak zawsze). **Oddanie:** wagi jako OSOBNE archiwum obok paczki ZIP
(żeby nie rozdąć jej z 18 do 237 MB); w `CZYTAJ_MNIE` sekcja „WAGI WYTRENOWANYCH MODELI”
z hashem i instrukcją kontroli. Jeśli limit rozmiaru zgłoszenia pozwala, archiwum można po prostu
włożyć do środka paczki — decyzja zespołu przy wysyłce. Narzędzia AI: Claude Code (Opus 5).
