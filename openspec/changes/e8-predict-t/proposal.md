## Why

Prerejestracja jest zapisana i oznaczona tagiem `prereg` (K3). Następny krok testu czasowego
(TECHNICAL §13.4) to **predykcje dla zbioru T zapisane i oznaczone tagiem, zanim ktokolwiek
otworzy etykiety**. Eksploracja 2026-11-24 pokazała, czego brakuje i gdzie plan ma luki:

- nie ma cech odczytu bezwzględnego dla T (hipotezy W1, W2) ani funkcji „ucz na całym `S_main`,
  przewiduj T” — `run_probe` robi tylko walidację krzyżową;
- analizy wrażliwości z §13.6 są w prerejestracji wymienione **bez parametrów** (warstwa i C dla
  poolingu `site`; znaczenie „`stars ≥ 2`”; zakres podziału wariantowego);
- prerejestracja obiecuje wyniki pojedynczych seedów — muszą być w pliku predykcji, inaczej
  trzeba by je liczyć po odsłonięciu etykiet;
- po odsłonięciu nie ma jak sprawdzić poprawności kodu, więc kontrola musi być wcześniej.

Zasada tej zmiany: **ewaluacja ma być czystą arytmetyką na pliku predykcji i etykietach** — skrypt
ewaluacji niczego nie uczy i nie czyta cech. Decyzje zespół powierzył asystentowi („żeby nie było
do nas pytań”); są w `design.md` (T1–T9) i w aneksie, który zespół akceptuje przed predykcjami.

## What Changes

- **Aneks do prerejestracji** `results/prereg_addendum.json` + `.md` (commit + tag `prereg-a1`,
  przed predykcjami): parametry analiz wrażliwości, zawartość pliku predykcji, kontrole i kryteria
  zatrzymania, zasada postępowania przy błędzie po odsłonięciu. **Nie dodaje i nie zmienia hipotez;
  `results/prereg.json` pozostaje bez zmian.**
- **Cechy dla T:** odczyt bezwzględny (stany REF/ALT przy wariancie) dla 6 modeli, z kontrolą
  zgodności z istniejącym `site` i kontrolą przyczynowości. Tylko okna T — bez etykiet.
- **Zbiór dodatkowy do podziału wariantowego:** okna i cechy (Δ `down` warstwa 2, trinuc, k-mery)
  dla 44 686 wariantów `S_all` spoza `S_main` (wszystkie leżą w genach T, etykiety z 2023).
- **Sondy końcowe:** uczone na całym `S_main` z C z `prereg.json` (bez ponownego wyboru), dla
  wszystkich 11 metod z prerejestracji i każdego seeda; standaryzacja dopasowana tylko na zbiorze
  uczącym.
- **Próba generalna na `S_main`:** ten sam kod przewiduje każdy fold z pozostałych czterech;
  AUC porównane z wynikami walidacji krzyżowej; z góry zapisane kryteria zatrzymania.
- **Plik predykcji** `results/timetest/predictions.parquet`: wyniki średnie i dla każdego seeda,
  predykcje binarne, kolumny trzech analiz wrażliwości; obok manifest z sumami SHA-256,
  współczynniki sond, wynik próby generalnej, obserwacje o przesunięciu rozkładów.
- **Nowy moduł i skrypt** `src/wyrocznia/timetest.py`, `scripts/08_predict_timetest.py` (etapy:
  aneks, cechy, próba generalna, predykcje); sekcja `timetest` w konfiguracji; testy.
- **Tag z §13.4** stawiany ręcznie po akceptacji zespołu (kod nie może zawierać jego nazwy —
  `tests/test_sealed_access.py`).

**Poza zakresem:** odczyt etykiet T, skrypt ewaluacji (09), wykres F3, zmiana `prereg.json`,
hipotez, filtrów lub danych `data-v1`, analizy wrażliwości dla hipotez wtórnych.

## Capabilities

### New Capabilities

- `timetest-predictions`: predykcje dla historycznych VUS z sond końcowych według prerejestracji,
  zapisane przed odsłonięciem etykiet — zawartość pliku, kontrole poprawności bez etykiet T,
  dowód pochodzenia i aneks z parametrami analiz wrażliwości.

### Modified Capabilities

Brak — wymagania istniejących specyfikacji się nie zmieniają (nowe cechy powstają przez istniejące
funkcje ekstrakcji i baseline'ów zastosowane do kolejnych zbiorów).

## Impact

- Nowe pliki: `src/wyrocznia/timetest.py`, `scripts/08_predict_timetest.py`,
  `tests/test_timetest.py`, `results/prereg_addendum.{json,md}`, `results/timetest/*`.
- Zmienione: `configs/default.yaml` (sekcja `timetest`), `src/wyrocznia/absread.py` (nazwa zbioru
  jako parametr zapisu/odczytu, domyślnie bez zmian), `TECHNICAL.md` (dopisek §13.4, §13.6),
  `docs/dziennik.md`, `CLAUDE.md`.
- Nowe pliki poza repozytorium (niecommitowane): `data/processed/windows_X.npy`, `alt_X.npy`,
  `features/<tag>/T_abs_*`, `features/<tag>/X_down_L2.npy`, `features/baseline_*/X.*` — ok. 0,3 GB.
- Czas: ekstrakcja ok. 30–40 min na MPS (szacunek, niezmierzony), sondy i próba generalna —
  minuty do kilkunastu minut. Bez nowych zależności.
- Następna zmiana (ewaluacja) czyta wyłącznie `predictions.parquet` i etykiety.
