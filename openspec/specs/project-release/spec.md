# project-release Specification

## Purpose
Materiały końcowe projektu: wyniki testu czasowego opisane dla zespołu i jury ze sprawdzalnymi
źródłami liczb, pełna procedura uruchomienia, tabele do sprawozdania i warunki taga wydania.

## Requirements

### Requirement: Wyniki testu czasowego na stronie teorii

Strona teorii MUST opisywać wyniki testu czasowego: hipotezy z werdyktami, AUC metod
z przedziałami ufności i analizy wrażliwości, a każda liczba dotycząca zbioru T MUST mieć
wskazane źródło w plikach wyników i zgadzać się z nim z dokładnością do pokazanego zaokrąglenia.

#### Scenario: Liczba niezgodna ze źródłem

- **WHEN** liczba o zbiorze T na stronie różni się od wartości w pliku wyników
- **THEN** test strony kończy się błędem ze wskazaniem źródła

#### Scenario: Komplet hipotez

- **WHEN** strona jest sprawdzana
- **THEN** zawiera wszystkie hipotezy z prerejestracji wraz z werdyktami, także niepotwierdzone

#### Scenario: Bez etykiet wariantów

- **WHEN** strona jest sprawdzana
- **THEN** nie zawiera etykiet pojedynczych wariantów T poza listą wariantów wybranych do mutagenezy

### Requirement: Wyniki eksploracyjne oznaczone

Strona teorii MUST opisywać eksperymenty wykonane po obejrzeniu `S_main` (sondy łączone,
dostrajanie, odczyt bezwzględny, mutageneza) z jawnym oznaczeniem ich statusu jako
eksploracyjnych albo opisowych i odróżniać je od hipotez sprawdzonych na T.

#### Scenario: Status przy wyniku

- **WHEN** strona podaje wynik eksperymentu eksploracyjnego
- **THEN** w tym samym miejscu podany jest jego status i to, czy został potwierdzony na T

### Requirement: Oś czasu badania

Strona teorii MUST przedstawiać kolejność zdarzeń testu czasowego z tagami repozytorium:
zamrożenie danych, prerejestracja, aneks, kod ewaluacji, predykcje, odsłonięcie etykiet.

#### Scenario: Zgodność z repozytorium

- **WHEN** strona wymienia tag
- **THEN** tag o tej nazwie istnieje w repozytorium

### Requirement: Procedura uruchomienia

README MUST opisywać kolejność wszystkich skryptów potoku od pobrania danych do wykresów,
z przybliżonym czasem i wymaganiami sprzętowymi, oraz wskazywać kroki, których nie da się
powtórzyć bez etykiet T.

#### Scenario: Komplet skryptów

- **WHEN** README jest sprawdzane
- **THEN** każdy skrypt z katalogu `scripts/` o numerze w nazwie jest w nim wymieniony

### Requirement: Tabele do sprawozdania z wyników

System MUST generować plik z tabelami liczbowymi do sprawozdania wyłącznie z plików wyników
w repozytorium, w sposób powtarzalny.

#### Scenario: Aktualność tabel

- **WHEN** tabele zostaną wygenerowane ponownie
- **THEN** wynik jest identyczny z plikiem zapisanym w repozytorium

#### Scenario: Wszystkie hipotezy

- **WHEN** tabele są generowane
- **THEN** zawierają każdą hipotezę z prerejestracji z wynikiem, p i werdyktem

### Requirement: Szkic sprawozdania oznaczony jako roboczy

Szkic sprawozdania MUST być oznaczony jako materiał roboczy do przepisania przez zespół, MUST
zawierać rozdział o ograniczeniach i rozdział o użyciu narzędzi AI oraz MUST odsyłać do tabel
generowanych z wyników zamiast powielać liczby bez źródła.

#### Scenario: Oznaczenie

- **WHEN** szkic jest otwierany
- **THEN** na początku ma informację, że jest szkicem i że format konkursowy nie był znany

### Requirement: Warunki taga wydania

Tag wydania MUST być postawiony dopiero po akceptacji zespołu, przy zielonych testach, i MUST mu
towarzyszyć wpis w dzienniku z listą znanych odstępstw od planu.

#### Scenario: Odstępstwa zapisane

- **WHEN** tag wydania jest stawiany
- **THEN** dziennik zawiera listę odstępstw, w tym brak skryptu odtwarzającego cały potok i brak kontroli na czystym komputerze
