# model-tests Specification

## Purpose
Zestaw testów modelu DNA-GPT: szybkie testy w każdym `pytest -q` oraz wolne (`--slow`) na pełnej architekturze, w tym kryteria przeuczenia jednej partii.

## Requirements
### Requirement: Testy modelu w tests/test_model.py

Projekt MUST mieć `tests/test_model.py` pokrywający każdy wymóg `dna-gpt-model`: kształty,
liczbę parametrów, wiązanie wag, kontrakt straty, zakres `hidden`, przyczynowość, reakcję
warstwy 0 i walidację wejścia. Testy MUST działać na czystym klonie, bez plików z `data/`.

#### Scenario: Czysty klon

- **WHEN** `pytest -q tests/test_model.py` uruchomiono bez katalogu `data/`
- **THEN** wszystkie testy niebędące `slow` przechodzą, żaden nie jest pomijany z powodu braku danych

### Requirement: Przyczynowość dokładna na CPU, z tolerancją na MPS

Test przyczynowości MUST na CPU wymagać dokładnej równości (`torch.equal`) logitów i stanów
na pozycjach < 300. Wariant na MPS MUST używać tolerancji `atol = 1e-5` i MUST być pomijany,
gdy MPS jest niedostępne. Oba warianty MUST zawierać kontrolę pozytywną (zmiana na pozycjach ≥ 300).

#### Scenario: CPU

- **WHEN** test przyczynowości działa na CPU
- **THEN** porównanie pozycji < 300 odbywa się przez `torch.equal`

#### Scenario: Brak MPS

- **WHEN** `torch.backends.mps.is_available()` zwraca `False`
- **THEN** test przyczynowości na MPS jest pomijany z czytelnym powodem

### Requirement: Przeuczenie jednej partii w dwóch wariantach

Projekt MUST mieć szybki test przeuczenia na mini-konfiguracji (2 bloki, `d_model` 64,
4 głowy, `d_ff` 256, `ctx_len` 64, partia 4 × 64, CPU) uruchamiany w zwykłym `pytest -q`
i trwający rząd kilku sekund, oraz pełny test na konfiguracji z `configs/default.yaml`
(partia 16 × 512, urządzenie z `get_device()`) oznaczony markerem `slow`. Oba MUST używać
losowych liter ACGT z ustalonego ziarna, AdamW z harmonogramem cosinusowym, i MUST wymagać
spadku straty poniżej jawnego progu zapisanego w teście: mini < 0,05 po 200 krokach,
pełny < 1,0 (zejście z plateau ln 4) po 600 krokach.

#### Scenario: Szybki test w zwykłym przebiegu

- **WHEN** `pytest -q`
- **THEN** test przeuczenia mini-modelu jest uruchamiany, a strata końcowa jest poniżej progu

#### Scenario: Pełny test tylko na żądanie

- **WHEN** `pytest -q` bez opcji `--slow`
- **THEN** pełny test przeuczenia jest pomijany z powodem „uruchom z --slow”

#### Scenario: Pełny test z opcją --slow

- **WHEN** `pytest -q --slow tests/test_model.py`
- **THEN** pełny test przeuczenia jest uruchamiany na `get_device()`

### Requirement: Marker slow i opcja --slow

Główny `conftest.py` MUST rejestrować marker `slow` i opcję wiersza poleceń `--slow`.
Bez opcji testy `slow` MUST być pomijane; z opcją — uruchamiane. Istniejące testy
MUST zachowywać się tak jak wcześniej.

#### Scenario: Istniejące testy bez zmian

- **WHEN** `pytest -q` po dodaniu markera
- **THEN** wszystkie dotychczasowe 181 testów nadal przechodzi

