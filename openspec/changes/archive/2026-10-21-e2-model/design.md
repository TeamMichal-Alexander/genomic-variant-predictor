## Context

Dane są zamrożone (`data-v1`): okna REF 512 nt z wariantem na indeksie 256, litery ALT osobno,
kodowanie A=0, C=1, G=2, T=3, N=4. TECHNICAL §8 podaje gotowy wzorzec modelu i mówi, że „można go
dopracować, ale interfejs `forward` musi zostać”. Środowisko: Python 3.11, torch 2.14.1, MPS
na MacBooku; część zespołu może pracować na CPU albo w Colab (CUDA).

Model ma trzech konsumentów, którzy jeszcze nie istnieją i powstaną równolegle:

```
                  ┌─► 04_train_lm.py   logits + loss        (E2)
 DNAGPT.forward ──┼─► 05_extract.py    hidden[0..6]          (E4, Δ = ALT − REF)
                  └─► zero-shot LLR    logits                (E3, §11.3)
```

Wyniki eksploracji (eksperyment w scratchpadzie na wzorcu z §8, 64 okna z `S_main`, wagi losowe):

- liczba parametrów: **4 871 424**;
- przyczynowość na CPU: różnica stanów na pozycjach < 256 wynosi **dokładnie 0.0** na wszystkich
  7 warstwach;
- `Δ_0` jest niezerowe tylko na pozycji wariantu, więc `down`-pooling `Δ_0` = `site` / 256;
- `float16` w `features/` traci ok. 2e-4 względnej precyzji nawet dla małych Δ modelu losowego —
  nie jest problemem (zapisane jako niepotrzebna obawa, nie jako zmiana).

## Goals / Non-Goals

**Goals:**

- Model zgodny z §8 co do architektury, inicjalizacji i interfejsu, budowany wyłącznie z configu.
- Testy, które łapią błędy ciche: przeciek przyszłości w uwadze, zły zakres `hidden`, zła liczba
  parametrów, model, który „nie umie się uczyć”.
- `pytest -q` dalej szybki (sekundy), a pełny test na prawdziwej architekturze dostępny jednym
  przełącznikiem.

**Non-Goals:**

- Sampler danych (`data_lm.py`), pętla treningowa, checkpointy, scheduler — kolejne zadania E2.
- Funkcje log-prawdopodobieństwa / LLR (§11.3) — etap E3.
- Optymalizacje wydajności (`torch.compile`, autocast na CUDA) — dopiero jeśli trening próbny
  pokaże > 12 h na pełny przebieg.
- Jakakolwiek zmiana hiperparametrów modelu.

## Decisions

### D1. Wzorzec z §8 przepisany 1:1, dopracowania tylko „dookoła”

Architektura, inicjalizacja (N(0; 0,02), skalowanie `proj` i `mlp.2` przez `1/√(2·n_layer)`),
wiązanie wag i sygnatura `forward` — bez zmian. Dodajemy wyłącznie: docstringi, typowanie,
`GPTConfig.from_config`, `count_params`, walidację wejścia.
*Alternatywa:* własna implementacja uwagi (ręczna maska) — odrzucona: `scaled_dot_product_attention`
z `is_causal=True` jest prostsze, szybsze na MPS i mniej podatne na błąd maski.

### D2. `GPTConfig.from_config(cfg)` = `GPTConfig(**cfg["model"])`

Nieznany klucz w configu kończy się `TypeError` z dataclass — to pożądane: literówka w YAML nie
może po cichu dać modelu z domyślnymi wartościami. Brakujący klucz bierze wartość domyślną z §8,
która jest identyczna z `configs/default.yaml`.
*Alternatywa:* ręczne mapowanie pól — więcej kodu, ten sam efekt.

### D3. Walidacja wejścia przez `ValueError`, nie `assert`

`T > ctx_len` daje na MPS niezrozumiały błąd indeksu w `nn.Embedding`; `d_model % n_head ≠ 0`
psuje `view` dopiero w `forward`. Sprawdzamy jawnie i rzucamy `ValueError` z czytelnym
komunikatem. `assert` znika przy `python -O`, więc się nie nadaje.

### D4. Model nie przesuwa celu

`forward` liczy `cross_entropy(logits[t], targets[t])` bez przesunięcia; przesunięcie robi
`data_lm` (513 liter → wejście `[:512]`, cel `[1:513]`). Mówi to docstring, a test sprawdza,
że strata równa się ręcznie policzonej `cross_entropy` na tych samych indeksach. Zły podział
odpowiedzialności to najczęstszy powód straty „zawieszonej” na ~1,38 (§9.5).

### D5. `hidden` = `h_0…h_6` przed `ln_f`, zwracane bez `detach`

`h_0` = `tok + pos`, `h_1…h_6` = wyjścia bloków. Brak `detach`, bo ekstrakcja i tak działa
pod `torch.no_grad()`, a ewentualna analiza gradientowa (mutageneza, §15) może ich potrzebować.

### D6. Przyczynowość: dokładna równość na CPU, tolerancja na MPS

Test zmienia literę na pozycji 300 i wymaga, by logity i wszystkie 7 stanów na pozycjach < 300
były **identyczne** (`torch.equal`) na CPU — eksperyment pokazał, że tak jest. Na MPS kernele
mogą różnić się kolejnością sumowania, więc osobny test (pomijany bez MPS) używa
`atol = 1e-5`. Każdy test przyczynowości ma też **kontrolę pozytywną**: na pozycjach ≥ 300
stany *muszą* się zmienić — inaczej test przeszedłby dla modelu, który ignoruje wejście.

### D7. Przeuczenie jednej partii — wariant D (szybki + `slow`)

| Test | Konfig | Partia | Urządzenie | Kiedy |
|---|---|---|---|---|
| `test_overfit_one_batch_tiny` | 2 bloki, `d_model` 64, 4 głowy, `d_ff` 256, `ctx_len` 64 | 4 × 64 | CPU | zawsze (~2 s) |
| `test_overfit_one_batch_full` | prawdziwy config z §8 | **16 × 512** | `get_device()` | tylko `pytest --slow` |

Dane: losowe litery ACGT z ustalonego ziarna (bez genomu z dysku — test działa na czystym klonie).
Oba warianty: AdamW + cosinus (jak w §9.2). Progi z kalibracji (2026-10-21, M1 8 GB):

| Test | Kroki | lr | Zmierzono | Próg |
|---|---|---|---|---|
| tiny | 200 | 3e-3 | 0,014 (CPU, 0,5 s) | < 0,05 |
| full | 600 | 1e-3 | 0,264 i 0,468 (MPS, 6–12 min; zejście z plateau „pływa”) | < 1,0 |

**Zmiana względem pierwotnego planu (implementacja):**
- partia 64 × 512 nie mieści się w 8 GB RAM (swap 17 GB, test stał 12 min) → 16 × 512;
- pełny model stoi na plateau ln 4 przez ~250 kroków (identycznie na CPU i MPS — to dynamika
  zapamiętywania 8 192 losowych liter, nie błąd), więc „blisko 0 w ~200 krokach” z §17 jest
  nieosiągalne w rozsądnym czasie; kryterium pełnego testu = zejście z plateau poniżej 1,0;
- bez cosinusa strata pod koniec skakała (0,30 → 0,66), stąd harmonogram w obu testach.
*Alternatywy:* tylko pełny model (A) — minuty na CPU, zabija rytm `pytest -q`; tylko mini (C) —
nie sprawdza prawdziwej architektury. D łączy oba.

### D8. Marker `slow` w głównym `conftest.py`

Rejestracja markera przez `config.addinivalue_line` i opcja `--slow` przez `pytest_addoption`;
`pytest_collection_modifyitems` dokleja `skip` testom `slow`, jeśli opcji nie ma. Bez nowego
`pytest.ini` — projekt trzyma konfigurację pytest w `conftest.py`.

### D9. Właściwość warstwy 0 jako test i jako predykcja w dzienniku

Test: dla pary REF/ALT `Δ_0` jest niezerowe wyłącznie na pozycji wariantu. To utrwala obserwację
z eksploracji: `Δ_0` zależy tylko od pary (REF, ALT), czyli przyjmuje 12 wartości. Wniosek
metodologiczny trafia do `docs/dziennik.md` **przed** probingiem: na warstwie 0 oczekujemy
AUC `pre ≈ rand`; rozjazd = błąd w potoku, a nie odkrycie.

## Risks / Trade-offs

- [Próg przeuczenia za ostry → test „migocze” między maszynami] → próg z dużym zapasem względem
  wartości zmierzonej, stałe ziarno, mini-test zawsze na CPU.
- [Pełny test `slow` trwa długo na komputerach bez MPS/CUDA] → domyślnie pomijany; w docstringu
  szacowany czas; uruchamiany świadomie przed treningiem próbnym.
- [`self.apply(_init)` po wiązaniu wag inicjalizuje wspólny tensor dwa razy] → oba razy tym samym
  rozkładem N(0; 0,02); test sprawdza, że `head.weight is tok.weight`, a liczba parametrów liczona
  bez duplikatu (4 871 424, nie 4 872 704).
- [Różnice numeryczne MPS vs CPU] → testy deterministyczne na CPU; na MPS tylko tolerancja (D6).
- [Zamrożenie interfejsu teraz utrudni późniejsze zmiany] → świadomie: trzej konsumenci powstają
  równolegle, stabilny kontrakt jest ważniejszy.

## Open Questions

- ~~Progi przeuczenia~~ — rozstrzygnięte, patrz D7.
- **Do decyzji zespołu przed `04_train_lm.py`:** partia 64 × 512 nie mieści się na M1 8 GB —
  akumulacja gradientu (np. 4 × 16) albo Colab; szacowany czas pełnego treningu ~11 h/model.
