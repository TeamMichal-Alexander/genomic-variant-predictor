# dna-windows Specification

## Purpose
Okna DNA 512 nt wokół wariantów (TECHNICAL §7): okno REF z wariantem na indeksie 256, litera ALT osobno, kolejność wierszy zgodna z tabelami wariantów.

## Requirements
### Requirement: Okno 512 nt z wariantem na indeksie 256

System MUST wycinać dla każdego wariantu okno o długości `window` (512) z nici **plus**,
takie że `start = (pos - 1) - var_index` i `end = start + window`, gdzie `pos` jest pozycją
1-based z VCF, a `var_index` (256) indeksem wariantu w oknie. Oznacza to 256 liter przed
wariantem i 255 po nim. Długości i indeks MUST pochodzić z configu, nie z kodu.
System MUST sprawdzać asercją, że `ref_window[var_index]` równa się kodowi litery REF.

#### Scenario: Wariant trafia dokładnie na środek okna

- **WHEN** wariant ma `pos = 1000` i `ref = "A"`
- **THEN** okno pokrywa pozycje 744–1255 (1-based), a `ref_window[256]` to kod litery `A`

#### Scenario: Niezgodność REF przerywa budowę okien

- **WHEN** litera w genomie na pozycji wariantu nie zgadza się z `ref`
- **THEN** system zgłasza błąd, a nie zapisuje cichego błędnego okna

### Requirement: Okno ALT powstaje w locie i różni się jedną literą

System MUST zapisywać osobno okna REF (`windows_S.npy`, `windows_T.npy`, kształt N×512, `uint8`)
oraz same litery ALT (`alt_S.npy`, `alt_T.npy`, kształt N, `uint8`). Pełne okno ALT MUST być
tworzone w locie jako kopia okna REF ze zmienioną pozycją `var_index` — MUST NOT być zapisywane
na dysk, bo różni się od REF dokładnie jednym bajtem.

#### Scenario: Okno ALT różni się od REF tylko na pozycji wariantu

- **WHEN** okno ALT zostanie utworzone z okna REF i litery ALT
- **THEN** oba okna są identyczne na wszystkich pozycjach poza `var_index`,
  a na `var_index` okno ALT ma kod litery ALT

### Requirement: Kolejność wierszy zgodna z tabelami wariantów

Kolejność wierszy w `windows_S.npy` i `alt_S.npy` MUST być identyczna z kolejnością wierszy
w `S_main.parquet`, a w `windows_T.npy` i `alt_T.npy` — z `T_ids.parquet`. Liczba wierszy
MUST się zgadzać z liczbą wariantów w odpowiedniej tabeli.

#### Scenario: Zgodność liczby wierszy

- **WHEN** `S_main.parquet` ma N wierszy
- **THEN** `windows_S.npy` ma kształt (N, 512), a `alt_S.npy` kształt (N,)

#### Scenario: Zgodność wiersza po wierszu

- **WHEN** wiersz `i` tabeli opisuje wariant o pozycji `pos` i literze `ref`
- **THEN** `windows_S[i, 256]` równa się kodowi tej litery `ref`

### Requirement: Obsługa krawędzi chromosomu i okien z literami N

System MUST rozpoznawać warianty, dla których okno nie mieści się w chromosomie albo zawiera
literę N, i MUST udostępniać tę informację jako wynik sprawdzenia (filtr F9), zamiast wycinać
okno skrócone, dopełniane lub wychodzące poza tablicę.

#### Scenario: Wariant zbyt blisko początku chromosomu

- **WHEN** wariant ma `pos` mniejsze lub równe `var_index`
- **THEN** sprawdzenie okna zwraca wynik negatywny, a okno nie jest wycinane

#### Scenario: Wariant zbyt blisko końca chromosomu

- **WHEN** `start + window` przekracza długość chromosomu
- **THEN** sprawdzenie okna zwraca wynik negatywny

#### Scenario: Okno zawierające literę N

- **WHEN** w oknie 512 nt występuje choć jedna litera N
- **THEN** sprawdzenie okna zwraca wynik negatywny

### Requirement: Przyczynowość uzasadniająca położenie wariantu

Dokumentacja modułu MUST wyjaśniać, dlaczego wariant stoi na indeksie 256 w modelu
przyczynowym: pozycja *t* widzi tylko pozycje ≤ *t*, więc zmiana na 256 wpływa wyłącznie
na stany 256–511, a stany 0–255 są identyczne dla REF i ALT. To uzasadnia pooling z §10.

#### Scenario: Wyjaśnienie dostępne w kodzie

- **WHEN** programista otworzy `windows.py`
- **THEN** w docstringu modułu znajduje wyjaśnienie wyboru indeksu 256 i jego skutku dla poolingu

