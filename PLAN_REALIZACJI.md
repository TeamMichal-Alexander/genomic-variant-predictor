# Wyrocznia DNA — plan realizacji (20 dni: dane, kod, trening, eksperymenty)

**Okres:** sob. 10.10.2026 (dzień 1) → czw. 29.10.2026 (dzień 20)
**Zakres tego planu:** dane → model → pretraining → eksperymenty 1–3 → zamrożenie kodu i wyników.
**Poza zakresem (później):** sprawozdanie końcowe, poster, demonstrator, prezentacja.
**Dokument techniczny:** `TECHNICAL.md` (specyfikacja dla kodu — każdy krok poniżej odsyła do jego sekcji).

---

## 1. Zasady pracy

**Role (przypiszcie osoby wg umiejętności):**

| Rola | Odpowiada za | Główne moduły |
|---|---|---|
| **A — Dane** | genom, ClinVar, filtry, zbiory, kontrola jakości, „zaplombowane” etykiety 2026 | `genome.py`, `clinvar.py`, `build_datasets.py` |
| **B — Model** | Transformer, pretraining, checkpointy, ekstrakcja reprezentacji | `model.py`, `train_lm.py`, `extract.py` |
| **C — Ewaluacja** | metryki, statystyka, baseline'y, probing, test czasowy, wykresy | `metrics.py`, `baselines.py`, `probe.py`, `timetest.py` |

Lider (Zofia) dodatkowo: codzienny 15-min „stand-up” (co zrobione / co dziś / co blokuje), pilnowanie punktów kontrolnych, prowadzenie **dziennika projektu** (`docs/dziennik.md` — data, co zrobiono, decyzje i ich powód). Dziennik bardzo ułatwi pisanie sprawozdania.

**Praca z Claude / ChatGPT / Claude Code — reguły, które chronią wynik i ocenę „samodzielności”:**
1. W repo leży `CLAUDE.md` + `TECHNICAL.md` — Claude Code czyta je na starcie; każda sesja = **jedno zadanie** z tego planu.
2. AI pisze kod, ale **każdy merge przegląda druga osoba** z zespołu i musi umieć wyjaśnić, co kod robi (na finale jury będzie pytać).
3. Każdy moduł ma testy (`pytest`) zanim zostanie użyty w eksperymencie.
4. **Nikt (ani człowiek, ani AI) nie otwiera pliku z etykietami 2026 dla testu czasowego przed dniem 15** — patrz TECHNICAL §13.
5. Użycie narzędzi AI odnotowujemy w dzienniku — w sprawozdaniu napiszemy o tym otwarcie.

**Sprzęt:** jeśli MacBook z budżetu nie dotrze przed dniem 5, pretraining robimy na własnych komputerach lub w Google Colab (darmowe GPU). Kod jest od początku niezależny od urządzenia (`cuda` / `mps` / `cpu`, TECHNICAL §2) i zapisuje checkpointy co N kroków, więc przerwaną sesję da się wznowić.

**Priorytety (gdy zabraknie czasu, tniemy od dołu):**
- **MUSI:** dane + pretraining 1 modelu + probing warstw (Eksp. 1) + model losowy (Eksp. 2a) + test czasowy (Eksp. 3).
- **POWINNO:** 3 ziarna losowości, baseline k-mer i trinukleotydowy, zero-shot LLR, przedziały ufności.
- **MOŻE:** mutageneza in silico, analizy wrażliwości (inne pooling, podział wariantowy).

---

## 2. Harmonogram w skrócie

| Etap | Dni | Daty | Kto | Wynik etapu |
|---|---|---|---|---|
| E0 Start | 1–2 | 10–11.10 | wszyscy | repo, środowisko, dane pobrane, genom zakodowany |
| E1 Dane | 2–6 | 11–15.10 | A (+C do QC) | zbiór `S_main`, zbiór `T`, okna DNA, raport jakości → **tag `data-v1`** |
| E2 Model i pretraining | 2–9 | 11–18.10 | B | model + testy, trening próbny, 3 wytrenowane modele |
| E3 Narzędzia ewaluacji i baseline'y | 3–9 | 12–18.10 | C | metryki, bootstrap, permutacje, baseline'y |
| E4 Ekstrakcja i probing (Eksp. 1–2) | 10–14 | 19–23.10 | B + C | wykres „AUC vs warstwa”, H1, H2 → **prereg zatwierdzony** |
| E5 Test czasowy (Eksp. 3) | 15–17 | 24–26.10 | C (+A) | predykcje zaplombowane → ewaluacja H3 |
| E6 Mutageneza, odporność, porządki | 18–20 | 27–29.10 | wszyscy | komplet wyników, `run_all`, **tag `v1.0`** |

**Punkty kontrolne (go / no-go):**

| # | Data | Warunek przejścia | Co, jeśli nie |
|---|---|---|---|
| K1 | czw. 15.10 | `data-v1`: ≥ ~95% wariantów zgodnych z genomem, ręczna kontrola 100/100 OK, liczności klas znane | dzień buforu, E2 i E3 nie czekają (pracują na danych częściowych) |
| K2 | niedz. 18.10 | model seed 0 wytrenowany, strata wyraźnie < ln 4 ≈ 1,386 | trenujemy krócej / mniejszy model (4 warstwy); seedy 1–2 przesunięte na noce dni 10–12 |
| K3 | pt. 23.10 | wyniki Eksp. 1–2 + plik `prereg.json` zacommitowany | test czasowy tylko dla seed 0 |
| K4 | pon. 26.10 | AUC dla zbioru T policzone z przedziałem ufności | — |

---

## 3. Etapy szczegółowo

### E0 — Start (dni 1–2, 10–11.10) · wszyscy
**Cel:** każdy członek zespołu może uruchomić projekt u siebie; duże pliki pobrane.

Zadania:
1. Repozytorium Git (GitHub, prywatne) wg struktury z TECHNICAL §3; `.gitignore` z `data/`, `checkpoints/`.
2. Środowisko Python 3.11 + `requirements.txt` (TECHNICAL §2); test: `python -c "import torch; print(torch.backends.mps.is_available(), torch.cuda.is_available())"`.
3. `CLAUDE.md` do korzenia repo (gotowy plik obok).
4. Pobranie danych (TECHNICAL §4): genom GRCh38 (~1 GB), ClinVar 2026 i archiwalny ze stycznia 2023. Zapis sum SHA-256 i dat pobrania w `data/MANIFEST.json` (commitujemy manifest, nie dane).
5. **A:** `01_prepare_genome.py` → genom zakodowany do `data/genome/*.npy` (TECHNICAL §5–7).

**Gotowe gdy:** `pytest tests/test_genome.py` przechodzi, manifest zacommitowany.

### E1 — Dane (dni 2–6, 11–15.10) · A, QC razem z C
**Cel:** czyste, sprawdzone zbiory wariantów i okna DNA, w tym zbiór do testu czasowego z etykietami 2026 **zaplombowanymi**.

Zadania:
1. Parser ClinVar VCF (czysty Python, bez bibliotek kompilowanych) → `variants_2023.parquet`, `variants_2026.parquet` (TECHNICAL §6).
2. Filtry: germline, SNV, missense, gwiazdki ≥ 1, bez konfliktów, REF zgodny z genomem, chromosomy 1–22 i X (TECHNICAL §6.2). Licznik odrzuceń na każdym kroku (tzw. „lejek”).
3. Zbiory (TECHNICAL §6.4):
   - `S_main` — warianty jednoznaczne (B/P) z 2023, bez genów zbioru T, z przypisanym foldem (podział według genów);
   - `T_ids` — historyczne VUS z 2023 przeklasyfikowane do 2026 (bez etykiet);
   - `T_labels_SEALED` — etykiety 2026 do T, **zapisane, ale nie otwierane do dnia 15**.
4. Okna 512 liter (TECHNICAL §7) → `windows_S.npy`, `windows_T.npy`.
5. Raport jakości `results/qc/data_report.md`: lejek filtrów, liczności klas, liczba genów, top 20 genów, rozkład po chromosomach, % niezgodności REF.
6. Ręczna kontrola 100 losowych wariantów (CSV z linkami do stron ClinVar; każda osoba sprawdza ~33): gen, typ missense, klasyfikacja, litera REF.
7. Tag `data-v1`. Od tej chwili dane się nie zmieniają (zmiana = nowy tag + wpis w dzienniku).

**Gotowe gdy:** K1 spełniony; liczności S i T wpisane do dziennika.
**Ryzyko:** zbiór T zbyt mały (< ~300 wariantów) → wcześniejsze wydanie archiwalne (np. styczeń 2022) — decyzja w dzienniku *przed* ewaluacją.

### E2 — Model i pretraining (dni 2–9, 11–18.10) · B
**Cel:** 3 wytrenowane modele DNA-GPT (seed 0, 1, 2) + 3 modele losowe tej samej architektury.

Zadania:
1. (dzień 2–3) `model.py` wg TECHNICAL §8 + testy: kształty, **test przyczynowości** (zmiana litery na pozycji 300 nie zmienia stanów na pozycjach < 300), przeuczenie jednej partii danych.
2. (dzień 3) Losowanie fragmentów genomu „w locie” (TECHNICAL §9.1).
3. (dzień 4) `train_lm.py`: AdamW, rozgrzewka + cosinus, checkpointy, log CSV, wznawianie.
4. (dzień 4) **Trening próbny** ~800 kroków (≈ 50 tys. fragmentów): strata spada? zmierzyć kroki/s i oszacować czas pełnego treningu.
5. (dni 5–6, noce) **Pełny pretraining seed 0** (~16 tys. kroków ≈ 1 mln fragmentów).
6. (dni 7–9, noce) Seedy 1 i 2. W dzień: zero-shot LLR (TECHNICAL §11.3) i skrypt ekstrakcji (`extract.py`) testowany na seed 0.
7. Wykres krzywej uczenia (`results/figures/F5_learning_curve.png`).

**Gotowe gdy:** K2 spełniony, checkpointy z opisem w `checkpoints/README.md`.

### E3 — Narzędzia ewaluacji i baseline'y (dni 3–9, 12–18.10) · C
**Cel:** gdy przyjdą reprezentacje z modelu, analiza jest „jednym poleceniem”.

Zadania:
1. (dni 3–5, na danych syntetycznych, zanim jest `data-v1`) `metrics.py`: ROC-AUC, PR-AUC, macro-F1, zrównoważona dokładność, macierz pomyłek; bootstrap po genach; test permutacyjny; sparowany bootstrap do porównania dwóch modeli (TECHNICAL §14).
2. (dzień 5) `probe.py`: protokół regresji logistycznej z walidacją krzyżową po genach (TECHNICAL §12).
3. (dni 6–8, po `data-v1`) Baseline 0 — kontekst trinukleotydowy; Baseline 1 — k-mery (TECHNICAL §11).
4. (dzień 9) Pierwsze liczby baseline'ów na `S_main` → wpis w dzienniku („do pobicia”).

**Gotowe gdy:** `python scripts/run_probe.py --features baseline_kmer` daje tabelę z AUC ± CI.

### E4 — Ekstrakcja i probing: Eksperymenty 1–2 (dni 10–14, 19–23.10) · B + C
**Cel:** odpowiedź na H1 (czy pretraining pomaga) i H2 (która warstwa).

Zadania:
1. (B, dni 10–11) Ekstrakcja reprezentacji dla `S_main` i `T`: 3 modele wytrenowane + 3 losowe → `features/` (TECHNICAL §10).
2. (C, dni 11–13) Probing na 7 warstwach × 6 modeli × 2 warianty puli; wykres F1 „AUC vs warstwa” (TECHNICAL §16).
3. (C, dzień 13) H1: sparowany bootstrap wytrenowany vs losowy dla najlepszej warstwy; H2: test różnicy najlepsza vs warstwa 0.
4. (wszyscy, dzień 14) **Prerejestracja** `results/prereg.json`: wybrana warstwa, pooling, C, próg — wybrane *wyłącznie* na podstawie walidacji krzyżowej na `S_main`. Commit + tag `prereg`.

**Gotowe gdy:** K3 spełniony.
**Uwaga:** jeśli model wytrenowany ≈ losowy, to też jest wynik (negatywny) — nie zmieniamy metody „pod wynik”, idziemy dalej.

### E5 — Test czasowy: Eksperyment 3 (dni 15–17, 24–26.10) · C (+A)
**Cel:** odpowiedź na H3 bez przecieku informacji z przyszłości.

Kolejność **ściśle** wg TECHNICAL §13:
1. Audyt przecieku (`tests/test_leakage.py`) — brak wspólnych ID i genów między S_main a T.
2. Trening końcowych sond na całym `S_main` wg `prereg.json` → predykcje dla T → zapis → **commit + tag `predictions-sealed`**.
3. Dopiero teraz `evaluate_timetest.py` otwiera `T_labels_SEALED`: AUC, przedział ufności, test permutacyjny, porównanie z baseline'ami i modelem losowym na tym samym T.
4. Wyniki do dziennika natychmiast, niezależnie od tego, czy są dobre.

**Gotowe gdy:** K4 spełniony; wykres F3.

### E6 — Mutageneza, odporność, porządki (dni 18–20, 27–29.10) · wszyscy
1. (B) Mutageneza in silico dla ~20 wariantów → mapy wrażliwości F6 (TECHNICAL §15).
2. (C) Analizy wrażliwości: podział wariantowy zamiast genowego, inne pooling, gwiazdki ≥ 2 — jako *dodatkowe*, wyraźnie oznaczone.
3. (A) `scripts/run_all.sh` odtwarza wszystko od surowych danych; README z instrukcją; sprawdzenie na „czystym” komputerze (wymóg regulaminu: kod + procedura uruchomienia).
4. (wszyscy) Tabele T1–T3 i wykresy F1–F6 w `results/`; krótkie podsumowanie liczbowe w dzienniku → materiał do sprawozdania.
5. Tag `v1.0` — zamrożenie kodu.

---

## 4. Plan dzień po dniu

| Dzień | Data | A — Dane | B — Model | C — Ewaluacja |
|---|---|---|---|---|
| 1 | sob 10.10 | repo, środowisko, pobieranie danych | repo, środowisko | repo, środowisko, `CLAUDE.md` |
| 2 | ndz 11.10 | kodowanie genomu + test | `model.py` | szkielet `metrics.py` |
| 3 | pon 12.10 | parser ClinVar | testy modelu, sampler | metryki + testy na danych syntetycznych |
| 4 | wt 13.10 | filtry + lejek | `train_lm.py`, **trening próbny** | bootstrap po genach, permutacje |
| 5 | śr 14.10 | zbiory S/T, foldy, okna | **pretraining seed 0 (noc)** | `probe.py` |
| 6 | czw 15.10 | raport QC, kontrola 100 → **K1, `data-v1`** | analiza krzywej uczenia | kontrola 100 (z A), baseline 0 |
| 7 | pt 16.10 | wsparcie B: dane do ekstrakcji | seed 1 (noc), `extract.py` | baseline k-mer |
| 8 | sob 17.10 | dziennik, porządki | seed 2 (noc), zero-shot LLR | baseline'y na S_main |
| 9 | ndz 18.10 | bufor | **K2** | wyniki baseline'ów do dziennika |
| 10 | pon 19.10 | wsparcie | ekstrakcja: 3 wytrenowane | wykresy — szablony |
| 11 | wt 20.10 | wsparcie | ekstrakcja: 3 losowe | probing seed 0 |
| 12 | śr 21.10 | przegląd kodu C | przegląd kodu C | probing wszystkich modeli |
| 13 | czw 22.10 | — | — | H1, H2, wykres F1 |
| 14 | pt 23.10 | **prereg (wszyscy) → K3** | | |
| 15 | sob 24.10 | audyt przecieku | sondy końcowe | predykcje T → **tag `predictions-sealed`** |
| 16 | ndz 25.10 | — | — | ewaluacja T, permutacje |
| 17 | pon 26.10 | porównanie z baseline'ami | — | **K4**, wykres F3 |
| 18 | wt 27.10 | `run_all.sh` | mutageneza | analizy wrażliwości |
| 19 | śr 28.10 | test na czystym komputerze | mapy F6 | tabele T1–T3 |
| 20 | czw 29.10 | **tag `v1.0`**, dziennik → sprawozdanie | | |

Weekendy (dni 1–2, 8–9, 15–16) traktujcie jako częściowy bufor.

---

## 5. Przykładowe polecenia dla Claude Code

- *„Przeczytaj TECHNICAL.md §6. Zaimplementuj `src/wyrocznia/clinvar.py`: funkcję `parse_clinvar_vcf(path) -> pd.DataFrame` i `apply_filters(df, genome) -> (df, funnel)` dokładnie wg reguł §6.2. Dopisz testy w `tests/test_clinvar.py` na małym ręcznie napisanym pliku VCF z 10 wierszy. Nie dodawaj nowych zależności.”*
- *„Na podstawie §8 napisz `model.py` i test przyczynowości z §17. Uruchom testy i pokaż wynik.”*
- *„Dodaj do `train_lm.py` wznawianie z checkpointu (stan modelu, optymalizatora, schedulera, krok, RNG). Napisz test: 20 kroków ciągiem = 10 + wznowienie + 10.”*

Po każdej sesji: `pytest`, przegląd zmian przez drugą osobę, commit z opisem.

---

## Stan faktyczny (dopisek 2026-11-24, OpenSpec `e11-docs-release`)

Harmonogram powyżej jest planem z października; faktyczny przebieg zapisuje `docs/dziennik.md`.

| Punkt | Plan | Faktycznie | Znak w repozytorium |
|---|---|---|---|
| K1 dane | 15.10 | zaliczony | tag `data-v1` |
| K2 model | 18.10 | 15.11 (3 modele `pre`, 3 `rand`) | `checkpoints/README.md` |
| K3 prerejestracja | 23.10 | 24.11 | tagi `prereg`, `prereg-a1` |
| K4 test czasowy | 26.10 | 24.11 | tag `predictions-sealed`, `results/timetest/metrics.json` |

**Odstępstwa od planu:**
- przesunięcie o ok. miesiąc; między E4 a E5 doszły eksperymenty eksploracyjne (sondy łączone,
  dostrajanie, etap 0, odczyt bezwzględny) z osobnymi planami w `openspec/changes/archive/`;
- prerejestracja ma aneks nr 1 (bez nowych hipotez) i cztery hipotezy wtórne;
- tabela testu czasowego ma nazwę T7 (T3 zajęły sondy łączone);
- **nie powstał `scripts/run_all.sh`** (decyzja zespołu 2026-11-24) — procedurę uruchomienia
  opisuje `README.md`, sekcja 3;
- kontrola na „czystym” komputerze i przegląd `docs/teoria.html` w przeglądarce — do zrobienia
  przez członka zespołu;
- sprawozdanie, poster i prezentacja — praca zespołu; w repozytorium są tabele
  (`docs/sprawozdanie_tabele.md`) i szkic (`docs/sprawozdanie_szkic.md`).

