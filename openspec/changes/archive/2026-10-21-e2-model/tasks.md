## 1. Infrastruktura testów (D8)

- [x] 1.1 W głównym `conftest.py` dodać opcję `--slow` (`pytest_addoption`), rejestrację markera `slow` (`config.addinivalue_line`) i pomijanie testów `slow` bez opcji (`pytest_collection_modifyitems`, powód „uruchom z --slow”)
- [x] 1.2 Sprawdzić, że `pytest -q` nadal daje 181 passed (istniejące testy bez zmian)

## 2. Testy modelu najpierw (TDD, `tests/test_model.py`)

- [x] 2.1 Fixture'y: pełny model z `configs/default.yaml` (CPU, `eval`, ustalone ziarno) i mini-konfig z D7; losowe okna ACGT z `np.random.Generator(seed)`
- [x] 2.2 Testy konfiguracji: `from_config` = sekcja `model` configu; nieznany klucz → błąd; `d_model % n_head ≠ 0` → `ValueError`
- [x] 2.3 Testy parametrów i wag: `count_params == 4_871_424` i w przedziale 4,5–5,5 mln; `head.weight is tok.weight`
- [x] 2.4 Testy kontraktu `forward`: kształty `(B, T, 5)`; `loss`/`hidden` = `None` bez argumentów; strata = ręczna `cross_entropy` bez przesunięcia; `T > ctx_len` → `ValueError`
- [x] 2.5 Testy `hidden`: 7 tensorów `(B, T, 256)`; `hidden[0] == tok(idx) + pos(arange(T))`; `head(ln_f(hidden[6])) == logits`
- [x] 2.6 Test przyczynowości na CPU: zmiana pozycji 300 → `torch.equal` logitów i `h_0…h_6` na 0–299 + kontrola pozytywna na ≥ 300
- [x] 2.7 Test przyczynowości na MPS z `atol = 1e-5`, pomijany bez MPS
- [x] 2.8 Test warstwy 0: para REF/ALT różniąca się na 256 → `Δ_0` niezerowe tylko na pozycji 256
- [x] 2.9 `test_overfit_one_batch_tiny` (mini-konfig, 4 × 64, CPU) i `test_overfit_one_batch_full` (`@pytest.mark.slow`, 64 × 512, `get_device()`) — na razie z tymczasowym progiem
- [x] 2.10 Uruchomić testy i potwierdzić, że padają z powodu braku `model.py` (a nie błędu w teście)

## 3. Implementacja `src/wyrocznia/model.py` (D1–D5)

- [x] 3.1 Przepisać wzorzec z §8 (`GPTConfig`, `Block`, `DNAGPT`) z typowaniem i docstringami (komentarze po polsku)
- [x] 3.2 Dodać `GPTConfig.from_config(cfg)` i `count_params(model)`
- [x] 3.3 Dodać walidację: `ValueError` dla `d_model % n_head ≠ 0` w `__init__` i `T > ctx_len` w `forward`
- [x] 3.4 Docstring `forward`: opis `(logits, loss, hidden)`, warstwy `h_0…h_6` przed `ln_f`, „model nie przesuwa celu — robi to `data_lm`”
- [x] 3.5 `pytest -q tests/test_model.py` — wszystkie testy niebędące `slow` przechodzą

## 4. Kalibracja przeuczenia (Open Questions w design)

- [x] 4.1 Zmierzyć stratę końcową i czas mini-testu na CPU; ustawić próg z zapasem ~2× i liczbę kroków/lr, tak by test trwał kilka sekund
- [x] 4.2 Uruchomić `pytest -q --slow tests/test_model.py` na MPS; zmierzyć stratę i czas; ustawić próg pełnego testu z zapasem
- [x] 4.3 Wpisać zmierzone wartości (strata, czas, urządzenie) do docstringów testów

## 5. Weryfikacja i dokumentacja

- [x] 5.1 `pytest -q` na całym repo — pokazać wynik (oczekiwane: 181 + nowe testy, pełny test przeuczenia pominięty)
- [x] 5.2 Wpis w `docs/dziennik.md`: model, liczba parametrów, progi przeuczenia, decyzja „wariant D”, **predykcja przed eksperymentem**: `Δ_0` ma 12 wartości → na warstwie 0 oczekujemy AUC `pre ≈ rand`; użyte narzędzia AI
- [x] 5.3 Zaktualizować „Stan projektu” w `CLAUDE.md` (model gotowy + testy, następny krok: `data_lm.py`)
- [x] 5.4 Krótkie wyjaśnienie dla zespołu, co robi `model.py` (do obrony przed jury)
