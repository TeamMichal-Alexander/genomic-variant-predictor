# combined-probing Specification

## Purpose
Sondy na połączonych blokach cech i analiza przyrostu informacji na `S_main`: czy reprezentacje modelu
DNA wnoszą coś ponad trinukleotyd (i k-mery) oraz czy ten przyrost wynika z pretrainingu.

## Requirements

### Requirement: Łączenie bloków cech

System MUST budować macierz cech z listy bloków (baseline albo warstwa i pooling modelu), wczytując
każdy blok z kontrolą zgodności kolejności wariantów z tabelą `S_main`, i łączyć je kolumnowo w tej
samej kolejności wierszy. Jeśli którykolwiek blok jest rzadki, wynik MUST być macierzą rzadką; w
przeciwnym razie gęstą. Liczba kolumn wyniku MUST być sumą kolumn bloków, a wartości każdego bloku
MUST pozostać niezmienione.

#### Scenario: Bloki gęsty i rzadki

- **WHEN** łączony jest blok gęsty 192 kolumn i blok rzadki 5 780 kolumn dla tych samych wariantów
- **THEN** wynik jest macierzą rzadką o 5 972 kolumnach, a kolumny pierwszego bloku są równe
  wczytanemu blokowi

#### Scenario: Niezgodna kolejność

- **WHEN** plik identyfikatorów jednego z bloków ma inną kolejność wariantów niż tabela `S_main`
- **THEN** system zgłasza błąd przed uruchomieniem sondy

### Requirement: Zestawy cech ustalone konfiguracją

System MUST uruchamiać sondy wyłącznie dla zestawów zdefiniowanych w konfiguracji (A, B_k, C_k, D0,
D_k), z warstwą i poolingiem `pre` oraz `rand` wziętymi z pliku reguły wyboru warstwy (`pre`: wybrana
warstwa; `rand`: jej własna najlepsza warstwa). Sonda MUST używać tego samego protokołu co sondy
pojedyncze (foldy genowe, zagnieżdżony wybór C z tej samej siatki, te same wagi klas). Wynik zestawu
A MUST być wzięty z istniejącej sondy trinukleotydu, a nie liczony ponownie.

#### Scenario: Warstwa z reguły

- **WHEN** plik reguły wskazuje dla `pre` warstwę 2 `down`, a dla `rand` warstwę 1 `down`
- **THEN** zestaw C_k zawiera trinukleotyd i `pre_k` L2 `down`, a zestaw B_k trinukleotyd i
  `rand_k` L1 `down`

#### Scenario: Brak pliku reguły

- **WHEN** plik reguły wyboru warstwy nie istnieje
- **THEN** system kończy się błędem i nie wybiera warstwy samodzielnie

### Requirement: Analiza przyrostu

Na wspólnych powtórzeniach bootstrapu po genach (te same ziarno i liczba powtórzeń co w H1/H2)
system MUST zwracać dla Q1 (C − A), Q2 (C − B) i Q3 (D − D0): Δ jako średnią po seedach różnic AUC, CI
95%, p, Δ każdego seeda z CI, informację, czy wszystkie Δ_k > 0, oraz etykietę efektu wg progów D5.
Dla Q1 i Q2 MUST podać p skorygowane metodą Holma; Q3 MUST być oznaczone jako wtórne.

#### Scenario: Zestaw z dodatkową informacją

- **WHEN** na danych syntetycznych drugi blok niesie sygnał niezależny od pierwszego
- **THEN** Δ (pierwszy + drugi − pierwszy) ma CI powyżej 0

#### Scenario: Blok szumu

- **WHEN** drugi blok to losowy szum
- **THEN** dolna granica CI Δ nie przekracza 0 (szum nie daje przyrostu; może lekko obniżyć AUC)

### Requirement: AUC wewnątrz klas trinukleotydu

System MUST liczyć AUC wyłącznie z par (P, B) o identycznej klasie trinukleotydu (kontekst i zamiana)
**i z tego samego foldu zewnętrznego** (oceny OOF z różnych foldów pochodzą z różnych modeli), łącząc
wszystkie grupy z obiema etykietami (równoważnie: średnia AUC klas ważona liczbą par P×B), z CI
z bootstrapu po genach, dla OOF `pre_k` (warstwa z reguły), `rand_k` i k-merów, oraz Δ `pre` − `rand`
(średnia seedów) z CI. Klasy z jedną etykietą MUST być pominięte i policzone w raporcie.

#### Scenario: Kontrola trinukleotydu

- **WHEN** liczone jest AUC wewnątrz klas dla OOF sondy trinukleotydu
- **THEN** wynik wynosi 0,5 (wszystkie warianty jednej klasy mają tę samą ocenę)

#### Scenario: Zgodność z liczeniem naiwnym

- **WHEN** wynik porównano z naiwnym zliczeniem par P–B w każdej klasie na małych danych
- **THEN** wartości są równe

### Requirement: Zapis wyników

System MUST zapisywać OOF każdej łączonej sondy w `results/probe/combined/`, podsumowanie wszystkich
analiz w `results/probe/combined/combined.json`, `meta.json` (konfiguracja, commit Git) i tabelę
`results/tables/T3_combined.csv` z wierszem na zestaw (AUC, CI, C w foldach, flaga krawędzi siatki,
liczba kolumn). System MUST NOT czytać cech ani etykiet zbioru T.

#### Scenario: Komplet zestawów

- **WHEN** skrypt zakończył się powodzeniem z domyślną konfiguracją
- **THEN** T3 zawiera wiersze A, D0, B_0–B_2, C_0–C_2 i D_0–D_2
