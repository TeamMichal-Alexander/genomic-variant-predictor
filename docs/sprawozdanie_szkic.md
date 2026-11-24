# SZKIC sprawozdania — materiał roboczy

> **To jest szkic, nie dokument do złożenia.** Powstał z pomocą asystenta AI jako punkt wyjścia.
> Regulaminu konkursu NAUKOLATEK nie było w repozytorium, więc **format, objętość i układ nie są
> dopasowane do wymagań konkursu**. Zespół ma go przepisać własnymi słowami, uzupełnić miejsca
> oznaczone `[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ]` i sprawdzić każde zdanie.
>
> Liczby: wszystkie tabele są w `docs/sprawozdanie_tabele.md` (generowane z wyników, sprawdzane
> testem). W tekście poniżej liczby są przepisane z tych tabel — przy przepisywaniu sprawozdania
> bierz je stamtąd, nie stąd.

## 1. Pytanie badawcze

Czy sama lokalna sekwencja DNA wokół mutacji missense zawiera informację, dzięki której mały model
językowy DNA — uczony wyłącznie na ludzkim genomie, bez żadnych etykiet klinicznych — odróżnia
warianty łagodne od chorobotwórczych? I czy przewiduje, jak zostaną w przyszłości ocenione
warianty, o których dziś nic nie wiadomo (VUS)?

Nie budujemy narzędzia diagnostycznego. Mierzymy, ile „wie” sam model DNA.

`[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ: skąd pomysł, dlaczego to pytanie was zainteresowało]`

## 2. Dane

- Genom referencyjny GRCh38 (23 chromosomy, ok. 3 mld liter).
- ClinVar w dwóch wydaniach: ze stycznia 2023 i bieżącym (2026).
- `S_main`: warianty missense ocenione w 2023 jako łagodne albo chorobotwórcze — do uczenia sond.
- `T`: warianty, które w 2023 były VUS, a do 2026 zostały rozstrzygnięte — do testu czasowego.
  Geny zbioru T zostały w całości usunięte z `S_main`.
- Liczności: tabela 1 w `docs/sprawozdanie_tabele.md`. Kontrola jakości: `results/qc/data_report.md`.

## 3. Model i metoda

- Model: mały Transformer typu GPT (6 warstw, ok. 4,9 mln parametrów), uczony przewidywania
  następnej litery DNA. Trzy niezależne treningi (różne ziarna) i trzy modele o losowych wagach
  jako kontrola.
- Cecha: różnica stanów ukrytych modelu dla okna z mutacją i okna referencyjnego (Δ = ALT − REF).
- Sonda: regresja logistyczna na tych cechach, walidacja krzyżowa z podziałem po genach.
- Punkty odniesienia bez modelu: trinukleotyd (sąsiednie litery i typ zamiany), k-mery.
- Metryka: ROC-AUC z przedziałem ufności z bootstrapu po genach.

## 4. Jak zadbaliśmy o uczciwość

1. Etykiety zbioru T leżały pod plombą; w kodzie czyta je jeden skrypt, pilnuje tego test.
2. Plan oceny (metoda główna, porównania, hipotezy, parametry) zapisaliśmy przed predykcjami
   (prerejestracja + aneks), z tagami w Git wypchniętymi na GitHub.
3. Kod liczący wyniki powstał i został sprawdzony na `S_main` przed otwarciem etykiet.
4. Predykcje zostały zamrożone tagiem; dopiero potem otworzyliśmy etykiety — raz.
5. Wszystkie hipotezy raportujemy niezależnie od wyniku.

Kolejność zdarzeń: tabela 7 w `docs/sprawozdanie_tabele.md`.

## 5. Wyniki

### 5.1 Na danych z 2023 roku (`S_main`)

- Model po pretrainingu jest nieco lepszy od modelu losowego (H1: +0,017), a informacja jest
  nierówno rozłożona w warstwach (H2).
- Ale przegrywa z prostym trinukleotydem (0,558 wobec 0,582).

### 5.2 Szukanie przyczyny (eksperymenty eksploracyjne)

- Nasza cecha to różnica, a odejmowanie usuwa informację o kontekście — tę samą, z której
  korzysta trinukleotyd.
- Sonda na stanach bez odejmowania („odczyt bezwzględny”) dała na `S_main` 0,606, więcej niż
  trinukleotyd.
- To odkrycie zrobione po obejrzeniu danych, więc **nie zmieniliśmy metody głównej**; wpisaliśmy
  je do prerejestracji jako hipotezę wtórną.

### 5.3 Test czasowy (zbiór T)

Tabele 3 i 4 w `docs/sprawozdanie_tabele.md`; rysunek `results/figures/F3_timetest.png`.

- **H3 potwierdzona:** metoda główna przewiduje reklasyfikację VUS lepiej niż przypadek
  (AUC 0,545, p = 0,0001) — ale słabo.
- **H1-T niepotwierdzona:** na T metoda główna nie różni się istotnie od modelu losowego.
- **W2 i W3 potwierdzone:** wkład pretrainingu widać przy odczycie bezwzględnym i jako dodatek
  do trinukleotydu.
- **W1 niepotwierdzona:** odczyt bezwzględny nie przebił trinukleotydu na nowych danych.
- **W4 niepotwierdzona:** odwrócony znak wyniku LLR z `S_main` się nie powtórzył.
- Metoda główna przegrywa z trinukleotydem (0,545 wobec 0,594), co zapisaliśmy jako oczekiwanie
  w prerejestracji.

### 5.4 Analizy opisowe

- Połączenie trinukleotydu z odczytem bezwzględnym daje najwyższe AUC na T (0,622) — bez werdyktu,
  bo nie było to hipotezą.
- Mutageneza in silico (20 wariantów): sonda na modelu po pretrainingu reaguje na zamianę
  pojedynczej litery wyraźnie mocniej niż na modelu losowym, głównie tuż przy wariancie. To
  pokazuje wrażliwość reprezentacji, nie trafność przewidywań.

## 6. Wnioski

1. Mały model językowy uczony tylko na ludzkim genomie niesie słaby, ale realny sygnał
   o groźności mutacji missense.
2. Zaplanowana metoda odczytu tego sygnału jest słabsza od liczenia sąsiednich liter.
3. Pomysł znaleziony po fakcie nie potwierdził się na nowych danych w najważniejszym punkcie
   (przewaga nad trinukleotydem) — dobrze, że sprawdziliśmy go osobno.
4. Wynik nie ma zastosowania klinicznego.

`[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ: czego się nauczyliście, co było najtrudniejsze]`

## 7. Ograniczenia

- Efekty są małe (AUC 0,55–0,62); do diagnostyki potrzeba wartości bliskich 0,9.
- Model uczył się równomiernie na całym genomie, w którym sekwencje kodujące to ok. 1%.
- W `S_main` zostało 346 wariantów kodonu start i 39 nonsense, które filtr przepuścił jako
  missense; ich usunięcie obniżało AUC wszystkich metod o ok. 0,007.
- Eksperymenty z rozdziału 5.2 są eksploracyjne; rejestr odczytów powstał po obejrzeniu jednego ziarna.
- Część sygnału odczytu bezwzględnego dotyczy położenia wariantu, a nie samej zamiany.
- Próbki 100 wariantów (kontrola danych) nie sprawdził ręcznie człowiek: 100 automatycznie wobec
  ClinVar, 10 wzrokowo.
- Nie powstał skrypt odtwarzający cały potok jednym poleceniem; procedura jest w `README.md`.
- Kontroli na „czystym” komputerze nie wykonano `[DO UZUPEŁNIENIA, jeśli zespół ją wykona]`.

## 8. Użycie narzędzi AI

- Kod, testy, plany eksperymentów i szkice dokumentów pisał asystent AI (Claude Code); każde
  użycie jest odnotowane w `docs/dziennik.md` przy odpowiednim wpisie.
- Decyzje metodologiczne (metoda główna, dane, zakres) podejmował zespół; tam, gdzie zespół
  zlecił decyzję asystentowi, jest to zapisane w dzienniku wprost.
- Asystent miał zakaz otwierania etykiet zbioru T; otwarcie nastąpiło jednym skryptem, na wyraźne
  polecenie zespołu, po zamrożeniu predykcji.
- Niezależny przegląd kodu i audyt przecieku wykonały osobne przebiegi asystenta.

`[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ: kto co przeglądał, co każdy potrafi wyjaśnić, czego AI nie zrobiło]`

## 9. Podział pracy

`[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ]`

## 10. Co dalej

- Uczyć model częściej na sekwencjach kodujących albo na sekwencjach wielu gatunków.
- Od początku porównywać odczyt z odejmowaniem i bez.
- Poprawić filtr missense (kodon start, nonsense) i wydać nową wersję danych.

`[DO UZUPEŁNIENIA PRZEZ ZESPÓŁ]`
