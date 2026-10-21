## Why

Etap E1 jest zamknięty (`data-v1`), a E2 nie ruszył — jesteśmy ok. 5 dni za planem, a punkt
kontrolny **K2** (model seed 0 wytrenowany, strata wyraźnie < ln 4) już minął. Model DNA-GPT jest
pierwszym ogniwem ścieżki krytycznej: bez niego nie ma pretrainingu (`04_train_lm.py`), ekstrakcji
reprezentacji (§10), probingu (§12) ani żadnej z hipotez H1–H3. Błąd w modelu — zwłaszcza przeciek
przyszłości w masce uwagi — byłby cichy i unieważniłby wszystkie późniejsze wyniki, dlatego model
musi przyjść razem z testami, zanim zacznie się trening.

## What Changes

- **Nowy moduł `src/wyrocznia/model.py`** — Transformer decoder-only (GPT, pre-LayerNorm) dokładnie
  wg TECHNICAL §8: słownik 5, kontekst 512, 6 bloków, `d_model` 256, 8 głów, MLP 1024 z GELU,
  wyuczone pozycje, dropout 0, wiązanie wag embedding ↔ głowa. 4 871 424 parametrów.
- **Interfejs `forward(idx, targets=None, return_hidden=False) → (logits, loss, hidden)`** bez zmian
  względem wzorca z §8. `hidden` = 7 tensorów `h_0…h_6`: osadzenie oraz strumień rezydualny po każdym
  bloku, **przed** końcowym `ln_f`.
- **Drobne dopracowania bez zmiany zachowania:** `GPTConfig.from_config(cfg)` (parametry tylko
  z `configs/default.yaml`), `count_params()`, asercje `T ≤ ctx_len` i `d_model % n_head == 0`,
  docstring mówiący wprost, że **model nie przesuwa celu** — robi to `data_lm` (513 → 512 + 512).
- **Nowy plik `tests/test_model.py`**: kształty, liczba parametrów 4,5–5,5 mln, przyczynowość
  (zmiana litery na pozycji 300 nie zmienia logitów ani stanów `h_0…h_6` na pozycjach < 300),
  przeuczenie jednej partii w dwóch wariantach:
  - szybki — mini-konfig w zwykłym `pytest -q` (~2 s),
  - pełny — prawdziwa architektura, partia 64×512, oznaczony markerem `slow` i domyślnie pomijany.
- **Infrastruktura testów:** rejestracja markera `slow` i opcji `--slow` w `conftest.py`.
- **Wpis w `docs/dziennik.md` z predykcją przed eksperymentem:** `Δ_0` przyjmuje tylko 12 wartości
  (typ zamiany), więc na warstwie 0 oczekujemy AUC `pre ≈ rand`.

**Poza zakresem:** `data_lm.py`, `04_train_lm.py` (osobne zadania E2), `log_probs` / zero-shot LLR
(§11.3, etap E3), ekstrakcja (`05_extract.py`, E4). Żadnych zmian w hiperparametrach ani w configu.

## Capabilities

### New Capabilities

- `dna-gpt-model`: architektura DNA-GPT, budowa z configu, kontrakt `forward` (logity, strata,
  stany ukryte `h_0…h_6`), gwarancja przyczynowości i liczba parametrów.
- `model-tests`: zestaw testów modelu, w tym podział na szybkie i wolne (`slow`) oraz kryteria
  przeuczenia jednej partii.

### Modified Capabilities

(brak — E1 nie definiował wymagań dotyczących modelu)

## Impact

- **Nowy kod:** `src/wyrocznia/model.py`, `tests/test_model.py`.
- **Zmieniony kod:** `conftest.py` (marker `slow`, opcja `--slow`) — bez wpływu na istniejące testy.
- **Zależności:** brak nowych (tylko `torch` z `requirements.txt`).
- **Konsumenci interfejsu:** `04_train_lm.py` (logity + strata), `05_extract.py` (`hidden`),
  zero-shot LLR (logity) — interfejs zamrażamy teraz, żeby te moduły mogły powstawać równolegle.
- **Dane:** nie dotyka `data/` ani plomby; `data-v1` bez zmian.
- **Czas `pytest -q`:** wzrost o kilka sekund; pełny test przeuczenia tylko z `--slow`.
