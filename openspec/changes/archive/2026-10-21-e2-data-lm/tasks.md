## 1. Testy najpierw (TDD, `tests/test_data_lm.py`)

- [x] 1.1 Fixture'y: sztuczny genom z losowych ACGT (ustalone ziarno) z chromosomami o długościach 1 : 2 : 4, wariant z blokami N, genom z samych N, chromosom o długości dokładnie `window + 1`; mały `window` (np. 32) dla szybkości (D7)
- [x] 1.2 Testy kształtu, typu i przesunięcia: `(n, window)`, `int64`, CPU; `y[:, :-1] == x[:, 1:]` przy `rc_prob = 0`, `0.5` i `1`
- [x] 1.3 Test zgodności z genomem: przez metadane `(chrom, start, rc)` okno = wycinek albo jego `reverse_complement`
- [x] 1.4 Testy N: brak wartości 4 w wielu partiach; genom z samych N → `RuntimeError`
- [x] 1.5 Testy rozkładu: proporcje chromosomów 1/7, 2/7, 4/7 i odsetek RC ≈ 0,5 z tolerancją ±5σ; `rc_prob` 0 i 1; okno przy końcu chromosomu (`start == 0`)
- [x] 1.6 Testy powtarzalności: ten sam seed → te same partie; seedy 0 i 1 → różne; wznowienie z `state_dict` po p1 daje p2, p3
- [x] 1.7 Testy walidacji: `make_val_set` dwa razy → identycznie; brak RC, dosłowne wycinki; `val_set_from_config` bierze `val_windows` i `val_seed`
- [x] 1.8 Test `from_config`: `window` i `rc_prob` z configu; chromosom `Y` spoza `data.chroms` nigdy nie losowany
- [x] 1.9 Uruchomić testy i potwierdzić, że padają z powodu braku `data_lm.py` (a nie błędu w teście)

## 2. Implementacja `src/wyrocznia/data_lm.py` (D1–D6)

- [x] 2.1 `LMSampler.__init__`: lista chromosomów, wagi ∝ długość, `np.random.Generator(PCG64(seed))`, walidacja (chromosom krótszy niż `window + 1` → pominięty albo `ValueError`, z docstringiem)
- [x] 2.2 Losowanie jednego okna: chromosom → start → odrzucenie przez N (ponowne losowanie pary, limit `max_tries` → `RuntimeError`) → rzut RC na całym oknie 513
- [x] 2.3 `batch(n)` → `(x, y)` int64 CPU; prywatny wariant z metadanymi dla testów
- [x] 2.4 `state_dict` / `load_state_dict` (`bit_generator.state`)
- [x] 2.5 `from_config`, `make_val_set`, `val_set_from_config`; docstringi i komentarze po polsku (m.in. dlaczego RC przed podziałem)
- [x] 2.6 `pytest -q tests/test_data_lm.py`: wszystkie testy przechodzą

## 3. Pomiar na prawdziwym genomie

- [x] 3.1 Jednorazowo (skrypt w scratchpadzie, nie w repo): czas `batch(64)` i `batch(16)` na mmap, odsetek odrzuceń przez N, czas `val_set_from_config`, rozkład chromosomów w 10 000 oknach
- [x] 3.2 Porównać czas losowania z ~2,5 s/krok; jeśli > 5%, zapisać to jako uwagę do `04_train_lm.py` (D2/Ryzyka)

## 4. Weryfikacja i dokumentacja

- [x] 4.1 `pytest -q` na całym repo — pokazać wynik (oczekiwane: 196 + nowe testy passed, 1 skipped)
- [x] 4.2 Wpis w `docs/dziennik.md`: co zrobiono, decyzje (RC przed podziałem, wagi ∝ pełna długość, walidacja niezależna od seeda, własny genom testowy zamiast palindromu `ACGT`), pomiary z sekcji 3, użyte narzędzia AI
- [x] 4.3 Zaktualizować „Stan projektu” w `CLAUDE.md` (`data_lm.py` gotowy; następny krok: `04_train_lm.py` i decyzja o akumulacji / liczbie kroków)
- [x] 4.4 Krótkie wyjaśnienie dla zespołu, co robi `data_lm.py` (do obrony przed jury)
