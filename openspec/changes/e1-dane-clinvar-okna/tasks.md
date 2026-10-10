## 1. Parser ClinVar i normalizacja etykiet (§6.1, §6.3)

- [ ] 1.1 Utworzyć `src/wyrocznia/clinvar.py` z `parse_info()` wyciągającym tylko sześć kluczy INFO (`CLNSIG`, `CLNREVSTAT`, `CLNVC`, `MC`, `ORIGIN`, `GENEINFO`)
- [ ] 1.2 Dodać `normalize_clnsig()` → `"B" | "P" | "VUS" | None` (część przed `|`, tabela z §6.3) oraz `label_from_class()`
- [ ] 1.3 Dodać `stars_from_revstat()` → 0–4 z ostrzeżeniem przy nieznanej wartości
- [ ] 1.4 Dodać `parse_clinvar_vcf(path, max_records=None)` → `DataFrame` z `variation_id, chrom, pos, ref, alt` + pola INFO; obsługa `.vcf` i `.vcf.gz`
- [ ] 1.5 Napisać `tests/test_clinvar.py`: ręczny VCF (kilkanaście wierszy), pomijanie nagłówków, wyciąganie INFO, brakujące pola, zgodność `.vcf` z `.vcf.gz`
- [ ] 1.6 Dodać testy normalizacji `CLNSIG` (P, B, VUS, obcięcie po `|`, konflikty, `low_penetrance`) i gwiazdek (wszystkie wiersze tabeli, wartość nieznana, brak pola)

## 2. Filtry F1–F10 i lejek (§6.2)

- [ ] 2.1 Dodać klasę `Funnel` (kroki `nazwa, pozostało, odrzucono, uwagi`, zapis do CSV, porównywalność w testach)
- [ ] 2.2 Zaimplementować F1–F7 jako predykaty jednego wiersza (chromosom, SNV, germline z osobnym licznikiem braku `ORIGIN`, missense bez `splice`, jeden gen, klasa, gwiazdki)
- [ ] 2.3 Zaimplementować F8 (zgodność REF z genomem) i F9 (okno w chromosomie i bez N) wektorowo, chromosom po chromosomie
- [ ] 2.4 Zaimplementować F10 (duplikaty `(chrom,pos,ref,alt)`: zgodne etykiety → pierwszy, sprzeczne → odrzuć wszystkie)
- [ ] 2.5 Złożyć `apply_filters(df, genome, cfg)` → `(DataFrame, Funnel)` w kolejności F1→F10
- [ ] 2.6 Dodać `parse_and_filter(path, genome, cfg)` — ścieżka strumieniowa z F1–F7 w trakcie czytania, potem F8–F10
- [ ] 2.7 Napisać test osobno dla każdego filtru F1–F10 (po jednym wierszu VCF celowo łamiącym daną regułę) i sprawdzić liczniki lejka
- [ ] 2.8 Napisać `test_both_paths_agree`: ścieżka strumieniowa i tabelaryczna dają identyczne tabele i identyczne lejki

## 3. Okna DNA (§7)

- [ ] 3.1 Utworzyć `src/wyrocznia/windows.py` z docstringiem wyjaśniającym przyczynowość i wybór indeksu 256
- [ ] 3.2 Dodać `window_bounds(pos, cfg)` → `(start, end)` licząc z `window` i `var_index` z configu
- [ ] 3.3 Dodać `window_is_valid(chrom_array, pos, cfg)` — mieści się w chromosomie i bez N (treść F9, używana też w filtrach)
- [ ] 3.4 Dodać `extract_windows(df, genome, cfg)` → `(windows uint8 N×512, alt uint8 N)` z asercją `ref_window[var_index] == code(ref)`
- [ ] 3.5 Dodać `make_alt_window(ref_window, alt_code, cfg)` tworzące okno ALT w locie
- [ ] 3.6 Napisać `tests/test_windows.py`: granice okna, `ref_window[256] == ref`, ALT różni się tylko na 256, krawędź początku i końca chromosomu, okno z N, zgodność kolejności wierszy z tabelą

## 4. Budowa zbiorów i plomba (§6.4, §13.2)

- [ ] 4.1 Utworzyć `scripts/02_build_variants.py` z `--config`, wczytaniem genomu i obu wydań ClinVar z manifestu
- [ ] 4.2 Zapisać `funnel_2023.csv` i `funnel_2026.csv` oraz `S_all.parquet` (klasa B/P z 2023)
- [ ] 4.3 Zbudować `T`: VUS z 2023 × (B/P, `stars ≥ min_stars`) z 2026 przy zgodnym `variation_id` **i** `chrom,pos,ref,alt`
- [ ] 4.4 Zapisać `T_ids.parquet` bez żadnej kolumny z etykietą oraz `data/sealed/T_labels_SEALED.parquet` (`variation_id, label_2026, stars_2026`)
- [ ] 4.5 Policzyć SHA-256 pliku z etykietami i wpisać do `MANIFEST.json`; wypisać na ekran wyłącznie łączną liczność `T`
- [ ] 4.6 Zbudować `S_main` = `S_all` bez genów obecnych w `T`; zaraportować, ile wariantów i genów odpadło; ostrzec, gdy `S_main` < 30% `S_all` albo `T` < 300
- [ ] 4.7 Przypisać foldy `StratifiedGroupKFold(n_splits, shuffle=True, random_state)` z grupami `gene`, zapisać `S_main.parquet`
- [ ] 4.8 Zapisać `meta.json` obok wyników (config + commit + urządzenie + wersje)
- [ ] 4.9 Sprawdzić, że `pytest tests/test_sealed_access.py` nadal przechodzi (słowo `sealed` tylko w dozwolonym skrypcie)

## 5. Raport jakości i próbka do kontroli ręcznej (E1.5, E1.6)

- [ ] 5.1 Wygenerować `results/qc/data_report.md`: lejki obu wydań, liczności klas, liczba genów, top 20 genów, rozkład po chromosomach, odsetek niezgodności REF z oceną warunku K1 (≥ 95%)
- [ ] 5.2 Upewnić się, że raport podaje tylko łączną liczność `T`, bez rozkładu klas
- [ ] 5.3 Wygenerować `results/qc/manual_check_100.csv` — 100 wariantów z `S_main` (ziarno z configu), z odnośnikiem do ClinVar i pustymi kolumnami do wypełnienia
- [ ] 5.4 Zapisać `results/tables/T1_data.csv` (lejek + liczności `S_all`, `S_main`, `T`, liczba genów)

## 6. Okna na prawdziwych danych (§7)

- [ ] 6.1 Utworzyć `scripts/03_build_windows.py` z `--config`, czytające `S_main.parquet` i `T_ids.parquet`
- [ ] 6.2 Zapisać `windows_S.npy`, `alt_S.npy`, `windows_T.npy`, `alt_T.npy` w kolejności wierszy z parquet + `meta.json`
- [ ] 6.3 Sprawdzić kształty i zgodność `windows[i, var_index]` z literą REF wiersza `i` dla próbki wariantów

## 7. Audyt przecieku i domknięcie etapu

- [ ] 7.1 Napisać `tests/test_leakage.py`: brak wspólnych `variation_id` i genów `S_main` ∩ `T`, foldy rozłączne genowo, pomijanie testu bez danych na dysku
- [ ] 7.2 Uruchomić `scripts/02_build_variants.py` na pełnych wydaniach ClinVar i zanotować liczności
- [ ] 7.3 Uruchomić `scripts/03_build_windows.py` i sprawdzić rozmiary plików wyjściowych
- [ ] 7.4 Uruchomić `pytest -q` i pokazać wynik
- [ ] 7.5 Dopisać wpis do `docs/dziennik.md` (liczności, decyzje, odstępstwo od §6.1, użyte narzędzia AI) i nadpisać migawkę „Stan projektu" w `CLAUDE.md`
- [ ] 7.6 Zostawić nadanie taga `data-v1` człowiekowi — wymaga ręcznej kontroli 100 wariantów (K1)
