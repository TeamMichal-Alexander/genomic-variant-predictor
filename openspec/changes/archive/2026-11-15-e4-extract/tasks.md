## 1. Config

- [x] 1.1 Dodać `extract.batch_pairs: 32` do `configs/default.yaml` z komentarzem (pomiar M1 8 GB, wynik niezależny od partii); sprawdzenie: `pytest -q` bez regresji

## 2. Testy najpierw (TDD, `tests/test_extract.py`, CPU, mini-model)

- [x] 2.1 Kształt `(N, 7, d)`; `down`/`site` = definicja z pełnych stanów; kolejność wierszy; ALT = REF → `ValueError`
- [x] 2.2 Przyczynowość: max |Δ| przed wariantem ≤ 1e-4; model bez maski (monkeypatch `is_causal`) → błąd
- [x] 2.3 LLR site i seq = ręczne wyliczenie z logitów
- [x] 2.4 Niezależność od partii (3 vs 32)
- [x] 2.5 Wczytanie checkpointu z `train(steps=0)`; niezgodny config i niepełny trening `pre` → błąd
- [x] 2.6 Zapis: float16, kontrola zakresu (wartość > 65 504 → błąd), ids, `meta.json`; `probe.load_features(..., pool="down", layer=l)` czyta wynik
- [x] 2.7 Potwierdzić, że testy padają bez `extract.py`

## 3. Implementacja

- [x] 3.1 `src/wyrocznia/extract.py` (D1–D5, D7) z docstringami po polsku; sprawdzenie: testy 2.1–2.6
- [x] 3.2 `scripts/05_extract.py` (`--config`, `--models`, `--sets`): domyślnie 6 modeli × 2 zbiory, postęp na ekranie; sprawdzenie: `--models rand_s0 --sets T` na prawdziwych danych

## 4. Uruchomienie i dokumentacja

- [x] 4.1 Pełna ekstrakcja 6 modeli × 2 zbiory na MPS; sprawdzenie: max |Δ| przed wariantem w każdym `meta.json`, czas, rozmiar na dysku
- [x] 4.2 Szybka kontrola: `07_probe.py --features pre_s0 --pool down --layers 4` działa na nowych cechach
- [x] 4.3 `pytest -q`; `TECHNICAL.md` §10 (partia 32) i §18; `CLAUDE.md` „Stan projektu”, polecenie 05; wpis w `docs/dziennik.md`

## Workflow follow-up

- `/opsx:archive e4-extract`, commit.
- Następna zmiana: `e4-probe-layers` — sonda 6 modeli × 7 warstw × 2 poolingi, AUC zero-shot LLR, H1 (pre vs rand), H2 (warstwy), wykres F1.
