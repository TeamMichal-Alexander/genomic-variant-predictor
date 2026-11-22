# variant-finetuning Specification

## Purpose
Dostrajanie obciętego modelu DNA na etykietach B/P wariantów `S_main` z foldami genowymi i analiza,
czy pretraining na genomie pomaga dostrajaniu (dostrojony `pre` vs dostrojony `rand`).

## Requirements

### Requirement: Model z obciętą liczbą bloków i głową na Δ

System MUST budować model do dostrajania z checkpointu (`pre_*` po pełnym treningu albo `rand_*` w
kroku 0), zachowując osadzenia i pierwsze `n_blocks` bloków (z konfiguracji) z ich wagami, oraz głowę
liczącą jeden logit z Δ = h_ALT − h_REF po ostatnim zachowanym bloku, uśrednionej po pozycjach od
wariantu do końca okna. Dla wag niedostrojonych wartości Δ MUST być równe Δ z ekstrakcji
(`down`, warstwa `n_blocks`) tego samego checkpointu.

#### Scenario: Zgodność z ekstrakcją

- **WHEN** model obcięty do 3 bloków (przed dostrajaniem) liczy Δ dla par okien
- **THEN** Δ jest równe (w tolerancji float32) cechom `down` warstwy 3 z ekstrakcji tego checkpointu

#### Scenario: Przyczynowość zachowana

- **WHEN** zmieniono literę w oknie ALT na pozycji wariantu
- **THEN** stany przed pozycją wariantu są identyczne dla REF i ALT

### Requirement: Protokół foldów i wczesne zatrzymanie

Dla każdego zewnętrznego foldu genowego k system MUST uczyć model wyłącznie na wariantach pozostałych
foldów, z czego fold walidacyjny wyznaczony z góry (`(k + 1) mod 5`) służy tylko do wyboru epoki
(najwyższe AUC walidacyjne, remis → wcześniejsza); predykcje MUST powstawać tylko dla foldu k modelem
z wybranej epoki. Wariant foldu testowego MUST NOT trafić do uczenia ani walidacji. Hiperparametry
MUST pochodzić z konfiguracji i być identyczne dla `pre` i `rand`.

#### Scenario: Rozłączność

- **WHEN** wykonywany jest fold k
- **THEN** zbiory wariantów uczenia, walidacji i testu są parami rozłączne i rozłączne genowo

#### Scenario: Wybór epoki

- **WHEN** AUC walidacyjne po epokach wynosi 0,60, 0,62, 0,62
- **THEN** wybrana jest epoka 2

### Requirement: Uczenie z ważeniem klas i powtarzalnością

Funkcja straty MUST być binarną entropią krzyżową z wagą klasy P równą stosunkowi B:P w danych
uczących foldu. Przy tym samym ziarnie i urządzeniu CPU dwa przebiegi MUST dać identyczne predykcje.

#### Scenario: Powtarzalność

- **WHEN** dostrajanie na małych danych syntetycznych uruchomiono dwa razy z tym samym ziarnem na CPU
- **THEN** predykcje OOF są identyczne

#### Scenario: Uczenie się sygnału

- **WHEN** etykieta zależy od litery ALT na pozycji wariantu w danych syntetycznych
- **THEN** AUC OOF jest wyraźnie powyżej 0,5

### Requirement: Analiza dostrajania

Na wspólnych próbach bootstrapu po genach (ziarno i liczba powtórzeń jak w H1) system MUST zwracać AUC
z CI obu dostrojonych modeli, Δ FT(`pre`) − FT(`rand`) z CI, p i etykietą D5 oraz opisowe Δ względem
sondy tego seeda, trinukleotydu i zestawu C_0 (jeśli ich wyniki istnieją), a także AUC wewnątrz genów i
wewnątrz klas trinukleotydu × fold.

#### Scenario: Pytanie główne

- **WHEN** analiza zakończyła się dla `pre` i `rand`
- **THEN** wynik zawiera Δ FT(`pre`) − FT(`rand`) z CI 95%, p i etykietą D5

### Requirement: Zapis wyników dostrajania

System MUST zapisać OOF (`variation_id, gene, label, fold, score, epoch`) dla `pre` i `rand`,
`finetune.json` (analiza, krzywe uczenia, wybrane epoki, czas, liczba epok), `T4_finetune.csv` i
`meta.json`. System MUST NOT czytać cech ani etykiet zbioru T.

#### Scenario: Komplet wyników

- **WHEN** skrypt zakończył się dla `pre` i `rand`
- **THEN** istnieją OOF obu modeli z 36 893 wierszami i `finetune.json` zawiera Δ z CI i etykietą

### Requirement: Pomiar czasu i reguła awaryjna

Przed pełnym przebiegiem system MUST umożliwiać pomiar czasu kroku uczenia i wypisać prognozę
łącznego czasu dla `pre` + `rand`. Jeśli prognoza przekracza budżet z konfiguracji, liczba epok MUST
zostać zmniejszona według reguły z konfiguracji (zapisanej przed uruchomieniem), a nie dobrana ręcznie.

#### Scenario: Przekroczony budżet

- **WHEN** prognoza dla 3 epok przekracza budżet, a dla 2 epok się mieści
- **THEN** przebieg używa 2 epok i zapisuje to w `finetune.json`
