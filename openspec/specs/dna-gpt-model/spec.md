# dna-gpt-model Specification

## Purpose
Model DNA-GPT (TECHNICAL §8): architektura, budowa z configu, kontrakt `forward` (logity, strata, stany `h_0…h_6`) i gwarancja przyczynowości, na których opierają się pretraining, ekstrakcja reprezentacji i zero-shot LLR.

## Requirements
### Requirement: Architektura DNA-GPT zgodna z §8

System MUST udostępniać w `src/wyrocznia/model.py` klasę `DNAGPT` — Transformer decoder-only
(pre-LayerNorm) ze słownikiem 5, kontekstem 512, 6 blokami, `d_model` 256, 8 głowami,
MLP 1024 z GELU, wyuczonymi osadzeniami pozycyjnymi, dropoutem 0 i wagami głowy wyjściowej
związanymi z osadzeniem liter. Inicjalizacja MUST być N(0; 0,02) dla `Linear` i `Embedding`,
zera dla biasów, a wagi `proj` i ostatniej warstwy MLP MUST mieć odchylenie `0,02 / √(2·n_layer)`.

#### Scenario: Liczba parametrów pełnego modelu

- **WHEN** model zostanie zbudowany z `configs/default.yaml`
- **THEN** `count_params(model)` zwraca 4 871 424, co mieści się w przedziale 4,5–5,5 mln

#### Scenario: Wagi głowy są związane z osadzeniem

- **WHEN** model zostanie zbudowany
- **THEN** `model.head.weight` jest tym samym tensorem co `model.tok.weight`,
  a związany tensor jest liczony w `count_params` tylko raz

### Requirement: Budowa modelu wyłącznie z configu

System MUST udostępniać `GPTConfig.from_config(cfg)`, który tworzy konfigurację modelu z sekcji
`model` configu. Nieznany klucz w tej sekcji MUST kończyć się błędem, a nie być ignorowany.

#### Scenario: Config projektu daje parametry z §8

- **WHEN** `GPTConfig.from_config(load_config("configs/default.yaml"))`
- **THEN** pola konfiguracji równają się wartościom z sekcji `model` configu

#### Scenario: Literówka w configu

- **WHEN** sekcja `model` zawiera nieznany klucz (np. `n_layers`)
- **THEN** budowa konfiguracji zgłasza błąd

### Requirement: Kontrakt metody forward

`DNAGPT.forward(idx, targets=None, return_hidden=False)` MUST zwracać krotkę
`(logits, loss, hidden)`, gdzie `logits` ma kształt `(B, T, 5)`, `loss` jest `None` bez `targets`,
a `hidden` jest `None` bez `return_hidden`. Model MUST NOT przesuwać celu: `loss` to średnia
`cross_entropy(logits[b, t], targets[b, t])` po wszystkich pozycjach — przesunięcie o 1 jest
obowiązkiem wywołującego.

#### Scenario: Kształty bez celu

- **WHEN** `forward` dostaje `idx` o kształcie `(2, 512)` bez `targets`
- **THEN** `logits` ma kształt `(2, 512, 5)`, a `loss` i `hidden` są `None`

#### Scenario: Strata bez przesunięcia

- **WHEN** `forward` dostaje `idx` i `targets` o tym samym kształcie
- **THEN** `loss` równa się `F.cross_entropy(logits.reshape(-1, 5), targets.reshape(-1))`
  policzonej ręcznie na tych samych indeksach

### Requirement: Stany ukryte h_0…h_6

Przy `return_hidden=True` `hidden` MUST być listą 7 tensorów o kształcie `(B, T, d_model)`:
`h_0` = osadzenie litery + pozycji, `h_1…h_6` = strumień rezydualny po kolejnych blokach,
**przed** końcowym `ln_f`.

#### Scenario: Siedem warstw do sondowania

- **WHEN** `forward(idx, return_hidden=True)` dla `idx` o kształcie `(2, 512)`
- **THEN** `hidden` ma 7 elementów, każdy o kształcie `(2, 512, 256)`

#### Scenario: Warstwa 0 to samo osadzenie

- **WHEN** `forward(idx, return_hidden=True)`
- **THEN** `hidden[0]` równa się `model.tok(idx) + model.pos(arange(T))`

#### Scenario: Warstwa 6 jest przed ln_f

- **WHEN** `forward(idx, return_hidden=True)`
- **THEN** `model.head(model.ln_f(hidden[6]))` równa się zwróconym `logits`

### Requirement: Przyczynowość

Stan i logity na pozycji `t` MUST zależeć wyłącznie od liter na pozycjach `0…t`.

#### Scenario: Zmiana litery nie cofa się w czasie

- **WHEN** dwa wejścia różnią się tylko literą na pozycji 300
- **THEN** logity i wszystkie stany `h_0…h_6` na pozycjach 0–299 są identyczne,
  a na pozycji 300 i dalej przynajmniej jedna z warstw `h_1…h_6` się różni

#### Scenario: Reakcja warstwy 0 na mutację

- **WHEN** okna REF i ALT różnią się tylko na pozycji 256
- **THEN** `h_0(ALT) − h_0(REF)` jest niezerowe wyłącznie na pozycji 256

### Requirement: Walidacja wejścia

Model MUST odrzucać błędną konfigurację i za długie wejście czytelnym `ValueError`
(nie `assert`, który znika przy `python -O`).

#### Scenario: Wejście dłuższe niż kontekst

- **WHEN** `forward` dostaje `idx` o długości 513 przy `ctx_len` 512
- **THEN** zgłaszany jest `ValueError` z informacją o długości i limicie

#### Scenario: d_model niepodzielne przez liczbę głów

- **WHEN** konfiguracja ma `d_model = 250` i `n_head = 8`
- **THEN** budowa modelu zgłasza `ValueError`

