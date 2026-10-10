# Zadanie: ręczna kontrola 100 wariantów (punkt kontrolny K1)

**Plik do wypełnienia:** `results/qc/manual_check_100.csv`
**Po co:** sprawdzamy, czy nasz kod nie pomylił się przy czytaniu ClinVar. Komputer policzył
100% zgodności liter REF z genomem, ale to sprawdza tylko jedną rzecz. Ręczna kontrola
potwierdza, że **gen, typ mutacji i klasyfikacja** też są wzięte poprawnie.
**Bez tego nie wolno nadać taga `data-v1`** (plan, punkt kontrolny K1, czw. 15.10).

Próbka: 100 wariantów ze zbioru `S_main`, 97 różnych genów, 84 łagodne i 16 chorobotwórczych,
75 z jedną gwiazdką i 25 z dwiema. Wylosowana z ziarnem 0 — każdy ma dokładnie tę samą setkę.

---

## 1. Podział pracy

| Osoba | Wiersze w pliku CSV | Ile wariantów |
|---|---|---|
| **A (Dane)** | 2–35 | 34 |
| **B (Model)** | 36–68 | 33 |
| **C (Ewaluacja)** | 69–101 | 33 |

(Wiersz 1 to nagłówek z nazwami kolumn.)

Otwórzcie plik w Excelu / Arkuszach Google / LibreOffice. Wpisujcie **TAK** albo **NIE**.

---

## 2. Co zrobić z jednym wariantem

Kliknij odnośnik z kolumny `link_clinvar` — otworzy się strona tego wariantu w ClinVar.
Potem sprawdź **cztery rzeczy** i wpisz wynik w odpowiednią kolumnę:

| Kolumna do wypełnienia | Co porównać | Gdzie to jest na stronie ClinVar |
|---|---|---|
| `gen_zgodny` | nazwa genu z kolumny `gene` | tytuł wariantu, nazwa genu w nawiasie, np. `NM_000059.4(BRCA2):c.68A>G` |
| `missense_zgodny` | czy to **missense** | sekcja **Molecular consequence** — musi być `missense variant` |
| `klasyfikacja_zgodna` | klasa z kolumny `klasa_2023` | sekcja **Germline classification** (patrz pułapka niżej!) |
| `ref_zgodny` | `chrom`, `pos`, `ref`, `alt` | sekcja **Location**, wiersz **GRCh38** — np. `Chr16: 3563450 (C>T)` |

Dodatkowo wpisz swoje imię w kolumnie `sprawdzil`. Jeśli gdziekolwiek wyszło **NIE** —
**obowiązkowo** napisz w kolumnie `uwagi`, co konkretnie się nie zgadza (np. „na stronie gen
NLRC3P1, u nas NLRC3”).

---

## 3. Dwie pułapki — przeczytaj przed startem

### Pułapka 1: klasyfikacja mogła się zmienić od 2023 roku

Nasza kolumna `klasa_2023` to klasyfikacja z **wydania ClinVar ze stycznia 2023**.
Strona internetowa ClinVar pokazuje klasyfikację **dzisiejszą (2026)**. One mogą się różnić —
i to **nie jest błąd**, tylko normalna reklasyfikacja. O to właśnie w całym projekcie chodzi.

Dlatego wpisz:

- **TAK** — gdy klasyfikacja jest w tej samej rodzinie:
  - nasze `B (lagodny)` ↔ na stronie `Benign` **albo** `Likely benign` **albo** `Benign/Likely benign`
  - nasze `P (chorobotworczy)` ↔ `Pathogenic` **albo** `Likely pathogenic` **albo** `Pathogenic/Likely pathogenic`
- **TAK + wpis w `uwagi`** — gdy klasa zmieniła rodzinę (np. u nas `B`, na stronie `Pathogenic`)
  albo stała się `Conflicting` / `Uncertain significance`. Napisz: „reklasyfikacja 2023→2026:
  B → Pathogenic”. To **ciekawy wynik**, nie błąd — zbierzemy te przypadki osobno.
- **NIE** — tylko gdy strona pokazuje coś, co w 2023 nie mogłoby dać naszej klasy, np. gen
  zupełnie inny, albo wariant somatyczny (nie dziedziczny).

### Pułapka 2: GRCh38, nie GRCh37

ClinVar pokazuje pozycję w **dwóch** wersjach genomu. My używamy **GRCh38**. Pozycje w GRCh37
są inne o tysiące — jeśli porównasz ze złym wierszem, wyjdzie fałszywe „NIE”.
Szukaj wiersza opisanego `GRCh38`.

---

## 4. Jak to wygląda w praktyce (przykład)

Wiersz z pliku:

```
103355, 16, 3563450, C, T, NLRC3, B (lagodny), 1, https://.../variation/103355/
```

Na stronie ClinVar sprawdzasz:

- gen `NLRC3` → `gen_zgodny` = **TAK**
- Molecular consequence: `missense variant` → `missense_zgodny` = **TAK**
- Germline classification: `Likely benign` → rodzina B zgodna → `klasyfikacja_zgodna` = **TAK**
- Location, GRCh38: `Chr16: 3563450 (C>T)` → `ref_zgodny` = **TAK**
- `sprawdzil` = **Zofia**

Jeden wariant to około pół minuty. Całość na osobę: ~20 minut.

---

## 5. Gdy skończycie

1. Zapiszcie plik **jako CSV** pod tą samą nazwą (`manual_check_100.csv`) — Excel potrafi
   zmienić format, pilnujcie, żeby nie wyszedł `.xlsx`.
2. Policzcie, ile razy wyszło **NIE** w którejkolwiek z czterech kolumn.
3. Wpiszcie do `docs/dziennik.md`: datę, kto sprawdzał które wiersze, wynik (np. „100/100
   zgodnych, 3 reklasyfikacje 2023→2026 odnotowane”).
4. **Warunek K1: 100/100 zgodnych.** Jeśli tak — nadajcie tag:

   ```bash
   git add results/qc/manual_check_100.csv docs/dziennik.md
   git commit -m "Reczna kontrola 100 wariantow - wynik K1"
   git tag data-v1
   ```

   Od tego momentu **dane są zamrożone**: każda zmiana = nowy tag + wpis w dzienniku.

5. Jeśli wyszło choć jedno **NIE** (poza reklasyfikacjami) — **nie nadawajcie taga**.
   Zgłoście to z treścią kolumny `uwagi`; trzeba znaleźć przyczynę w kodzie filtrów,
   poprawić i przeliczyć zbiory od nowa.

---

## 6. Dlaczego akurat te cztery rzeczy

Każda sprawdza inny możliwy błąd naszego kodu:

| Kolumna | Jaki błąd by wyłapała |
|---|---|
| `gen_zgodny` | zły sposób czytania pola `GENEINFO` (np. wzięcie drugiego genu zamiast pierwszego) |
| `missense_zgodny` | zła reguła filtru F4 — wpuszczenie mutacji, które nie są missense |
| `klasyfikacja_zgodna` | błąd w tabeli normalizacji `CLNSIG` (§6.3) — np. wpisanie „groźny” jako „łagodny” |
| `ref_zgodny` | przesunięcie o jeden (VCF liczy od 1, tablice od 0) — najgroźniejszy cichy błąd w projekcie |

Ostatni punkt kod sprawdza już automatycznie dla wszystkich 44 196 wariantów i wyszło 100%,
ale robi to **tym samym kodem**, który wycinał okna. Ręczna kontrola jest niezależna —
porównuje nasze liczby ze źródłem, a nie sama z sobą.
