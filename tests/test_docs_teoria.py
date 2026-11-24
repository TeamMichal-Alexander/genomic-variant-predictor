"""Testy strony z teorią `docs/teoria.html` (OpenSpec `docs-teoria`, spec `theory-guide`).

Strona jest pisana ręcznie, więc test pilnuje tego, co łatwo zepsuć: kompletu i kolejności rozdziałów,
rytmu „intuicja → … → Jak to jest u nas”, samodzielności pliku (offline) i — najważniejsze — zgodności
każdej liczby z wynikami w repozytorium (atrybut `data-src`).
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from html.parser import HTMLParser
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PAGE = ROOT / "docs" / "teoria.html"

CHAPTERS = ["dna", "klinika", "prawdopodobienstwo", "ml", "metryki", "model-jezykowy", "metoda",
            "statystyka", "uczciwosc", "wyniki", "dalsze", "test-czasowy", "slowniczek", "pytania"]
CONTENT_CHAPTERS = CHAPTERS[:12]
# Wyniki testu czasowego są dozwolone od 2026-11-24 (OpenSpec e11-docs-release, design D2: po tagu
# `predictions-sealed` i odsłonięciu etykiet). Zabronione pozostają liczby z PRÓBY ewaluacji na S_main —
# to nie jest wynik testu czasowego.
FORBIDDEN_SOURCE = "results/timetest/rehearsal_eval/"
MAX_PAGE_BYTES = 1_200_000
VOID = {"area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "source", "track", "wbr"}


# --- mini-DOM na html.parser (bez nowych zależności) ------------------------------------------------


@dataclass
class Node:
    tag: str
    attrs: dict[str, str] = field(default_factory=dict)
    children: list["Node | str"] = field(default_factory=list)

    @property
    def classes(self) -> set[str]:
        return set(self.attrs.get("class", "").split())

    def elements(self) -> list["Node"]:
        return [c for c in self.children if isinstance(c, Node)]

    def text(self) -> str:
        return "".join(c if isinstance(c, str) else c.text() for c in self.children)

    def iter(self):
        yield self
        for c in self.elements():
            yield from c.iter()

    def find_all(self, pred) -> list["Node"]:
        return [n for n in self.iter() if pred(n)]


class _TreeBuilder(HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.root = Node("#root")
        self.stack = [self.root]

    def handle_starttag(self, tag, attrs):
        node = Node(tag, {k: (v or "") for k, v in attrs})
        self.stack[-1].children.append(node)
        if tag not in VOID:
            self.stack.append(node)

    def handle_startendtag(self, tag, attrs):
        self.stack[-1].children.append(Node(tag, {k: (v or "") for k, v in attrs}))

    def handle_endtag(self, tag):
        if tag in VOID:
            return
        for i in range(len(self.stack) - 1, 0, -1):  # tolerancja na brakujące zamknięcia (<p>, <li>)
            if self.stack[i].tag == tag:
                del self.stack[i:]
                return

    def handle_data(self, data):
        self.stack[-1].children.append(data)


def parse_html(text: str) -> Node:
    """Drzewo dokumentu z tekstu HTML."""
    b = _TreeBuilder()
    b.feed(text)
    b.close()
    return b.root


# --- źródła liczb ---------------------------------------------------------------------------------------


def resolve_source(src: str, root: Path = ROOT):
    """Wartość wskazana przez `data-src`.

    `plik.json#a.b.0.c` → wartość pod kluczami (liczby całkowite indeksują listy);
    `plik.csv#kolumna?k1=v1&k2=v2` → komórka z jedynego wiersza spełniającego filtry;
    inny plik (np. `.md`) → cały tekst pliku (liczba ma w nim wystąpić dosłownie).
    """
    path, _, key = src.partition("#")
    f = root / path
    if not f.is_file():
        raise AssertionError(f"źródło {src!r}: brak pliku {path}")
    if f.suffix == ".json":
        obj = json.loads(f.read_text(encoding="utf-8"))
        for part in key.split(".") if key else []:
            try:
                obj = obj[int(part)] if isinstance(obj, list) else obj[part]
            except (KeyError, IndexError, ValueError) as e:
                raise AssertionError(f"źródło {src!r}: brak klucza {part!r}") from e
        return obj
    if f.suffix == ".csv":
        column, _, query = key.partition("?")
        filters = dict(p.split("=", 1) for p in query.split("&") if p)
        with f.open(encoding="utf-8", newline="") as fh:
            rows = [r for r in csv.DictReader(fh) if all(r.get(k) == v for k, v in filters.items())]
        if len(rows) != 1:
            raise AssertionError(f"źródło {src!r}: {len(rows)} pasujących wierszy (potrzebny 1)")
        if column not in rows[0]:
            raise AssertionError(f"źródło {src!r}: brak kolumny {column!r}")
        return rows[0][column]
    return f.read_text(encoding="utf-8")


def normalize_number(shown: str) -> str:
    """Tekst liczby ze strony → zapis z kropką („0,558” → „0.558”, „−0,025” → „-0.025”)."""
    s = shown.strip().replace("−", "-").replace(" ", "").replace(" ", "").replace(" ", "")
    s = s.rstrip("%").lstrip("+")
    return s.replace(",", ".")


def check_number(shown: str, src: str, digits: int | None = None, scale: float = 1.0, root: Path = ROOT) -> None:
    """AssertionError, jeśli liczba `shown` nie zgadza się ze źródłem `src` (z nazwą liczby i źródła)."""
    if src.startswith(FORBIDDEN_SOURCE):
        raise AssertionError(f"liczba {shown!r}: źródło {src!r} z próby ewaluacji na S_main jest zabronione")
    value = resolve_source(src, root)
    path = src.partition("#")[0]
    if not path.endswith((".json", ".csv")):
        variants = {shown.strip(), shown.strip().replace("−", "-")}
        if not any(v in value for v in variants):
            raise AssertionError(f"liczba {shown!r} nie występuje w {path}")
        return
    norm = normalize_number(shown)
    try:
        shown_val = float(norm)
    except ValueError as e:
        raise AssertionError(f"liczba {shown!r} (źródło {src!r}) nie jest liczbą") from e
    d = digits if digits is not None else (len(norm.split(".")[1]) if "." in norm else 0)
    true_val = float(value) * scale
    if abs(true_val - shown_val) > 0.5 * 10 ** (-d) + 1e-9:
        raise AssertionError(f"liczba {shown!r} ≠ {true_val:.{d + 2}f} w {src!r}")


# --- testy pomocników (dane syntetyczne) --------------------------------------------------------------------


@pytest.fixture
def fake_repo(tmp_path):
    (tmp_path / "results" / "probe").mkdir(parents=True)
    (tmp_path / "results" / "timetest").mkdir(parents=True)
    (tmp_path / "results" / "probe" / "h.json").write_text(
        json.dumps({"pre": {"mean_auc": 0.5582}, "ci": [0.51, 0.62]}), encoding="utf-8")
    (tmp_path / "results" / "probe" / "s.csv").write_text(
        "features,pool,layer,auc\npre_s0,down,2,0.5571\npre_s0,site,2,0.54\nbaseline_trinuc,,,0.5822\n",
        encoding="utf-8")
    (tmp_path / "results" / "timetest" / "m.json").write_text('{"auc": 0.6}', encoding="utf-8")
    (tmp_path / "README.md").write_text("val **1,1531** po 16 000 krokach", encoding="utf-8")
    return tmp_path


def test_check_number_json_ok_and_rounding(fake_repo):
    check_number("0,558", "results/probe/h.json#pre.mean_auc", root=fake_repo)
    check_number("0,56", "results/probe/h.json#pre.mean_auc", root=fake_repo)
    check_number("0,62", "results/probe/h.json#ci.1", root=fake_repo)
    check_number("55,8%", "results/probe/h.json#pre.mean_auc", scale=100, root=fake_repo)


def test_check_number_mismatch_names_source(fake_repo):
    with pytest.raises(AssertionError, match=r"h\.json#pre\.mean_auc"):
        check_number("0,560", "results/probe/h.json#pre.mean_auc", root=fake_repo)


def test_check_number_csv_filter(fake_repo):
    check_number("0,557", "results/probe/s.csv#auc?features=pre_s0&pool=down&layer=2", root=fake_repo)
    check_number("0,582", "results/probe/s.csv#auc?features=baseline_trinuc&pool=", root=fake_repo)
    with pytest.raises(AssertionError, match="pasujących wierszy"):
        check_number("0,557", "results/probe/s.csv#auc?features=pre_s0", root=fake_repo)


def test_check_number_text_source(fake_repo):
    check_number("1,1531", "README.md", root=fake_repo)
    with pytest.raises(AssertionError, match="nie występuje"):
        check_number("1,1532", "README.md", root=fake_repo)


def test_check_number_timetest_forbidden(fake_repo):
    with pytest.raises(AssertionError, match="zabronione"):
        check_number("0,6", "results/timetest/rehearsal_eval/m.json#auc", root=fake_repo)
    check_number("0,6", "results/timetest/m.json#auc", root=fake_repo)   # wynik właściwy jest dozwolony


def test_check_number_missing_key(fake_repo):
    with pytest.raises(AssertionError, match="brak klucza"):
        check_number("0,5", "results/probe/h.json#pre.auc", root=fake_repo)


def test_parse_html_nesting():
    root = parse_html('<section id="a"><h2>T</h2><div class="intuicja">i<br>j</div><div class="u-nas">u</div>'
                      '</section><img src="z">')
    sec = root.find_all(lambda n: n.attrs.get("id") == "a")[0]
    assert [e.tag for e in sec.elements()] == ["h2", "div", "div"]
    assert "intuicja" in sec.elements()[1].classes and sec.elements()[1].text() == "ij"
    assert root.find_all(lambda n: n.tag == "img")[0].attrs["src"] == "z"


# --- testy strony ---------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def page() -> Node:
    assert PAGE.is_file(), "brak docs/teoria.html"
    return parse_html(PAGE.read_text(encoding="utf-8"))


def chapter(page: Node, cid: str) -> Node:
    found = page.find_all(lambda n: n.tag == "section" and n.attrs.get("id") == cid)
    assert len(found) == 1, f"rozdział #{cid}: {len(found)} wystąpień"
    return found[0]


def test_chapters_order_and_toc(page):
    ids = [n.attrs["id"] for n in page.find_all(lambda n: n.tag == "section" and "rozdzial" in n.classes)]
    assert ids == CHAPTERS
    nav = page.find_all(lambda n: n.tag == "nav" and n.attrs.get("id") == "spis")
    assert len(nav) == 1
    hrefs = [a.attrs.get("href") for a in nav[0].find_all(lambda n: n.tag == "a")]
    assert [h for h in hrefs if h and h[1:] in CHAPTERS] == [f"#{c}" for c in CHAPTERS]


@pytest.mark.parametrize("cid", CONTENT_CHAPTERS)
def test_chapter_starts_with_intuition_ends_with_project(page, cid):
    blocks = [e for e in chapter(page, cid).elements() if e.tag not in {"h2", "header"}]
    assert blocks, f"#{cid} jest pusty"
    assert "intuicja" in blocks[0].classes, f"#{cid}: pierwszy blok to nie intuicja"
    assert "u-nas" in blocks[-1].classes, f"#{cid}: ostatni blok to nie „Jak to jest u nas”"
    assert re.search(r"TECHNICAL|src/|results/", blocks[-1].text()), f"#{cid}: „u nas” bez odwołania"


def test_no_external_resources(page):
    ext = re.compile(r"^\s*(https?:)?//", re.I)
    bad = []
    for n in page.iter():
        if n.tag == "script" and ext.match(n.attrs.get("src", "x")):
            bad.append(("script", n.attrs["src"]))
        if n.tag == "link" and "stylesheet" in n.attrs.get("rel", "") and ext.match(n.attrs.get("href", "x")):
            bad.append(("link", n.attrs["href"]))
        if n.tag in {"img", "iframe", "audio", "video", "source"} and ext.match(n.attrs.get("src", "x")):
            bad.append((n.tag, n.attrs["src"]))
        if n.tag == "style" and re.search(r"url\(\s*['\"]?(https?:)?//|@import", n.text(), re.I):
            bad.append(("style", "url/@import"))
        if re.search(r"url\(\s*['\"]?(https?:)?//", n.attrs.get("style", ""), re.I):
            bad.append((n.tag, "style url"))
    assert not bad, bad


def test_numbers_match_sources(page):
    nodes = page.find_all(lambda n: "data-src" in n.attrs)
    assert len(nodes) >= 20, "za mało liczb oznaczonych źródłem"
    errors = []
    for n in nodes:
        digits = n.attrs.get("data-digits")
        try:
            check_number(n.text(), n.attrs["data-src"], int(digits) if digits else None,
                         float(n.attrs.get("data-scale", 1)))
        except AssertionError as e:
            errors.append(str(e))
    assert not errors, "\n".join(errors)


def test_no_rehearsal_sources(page):
    srcs = [n.attrs["data-src"] for n in page.find_all(lambda n: "data-src" in n.attrs)]
    assert not [s for s in srcs if s.startswith(FORBIDDEN_SOURCE)]


def check_hypotheses(page: Node, root: Path = ROOT) -> None:
    """Każda hipoteza z prerejestracji ma na stronie wiersz `data-hyp` z werdyktem równym wynikowi ewaluacji."""
    prereg = json.loads((root / "results" / "prereg.json").read_text(encoding="utf-8"))
    metrics = json.loads((root / "results" / "timetest" / "metrics.json").read_text(encoding="utf-8"))
    verdict = {h["id"]: h["verdict"] for h in metrics["hypotheses"]}
    for h in prereg["hypotheses"]:
        rows = page.find_all(lambda n, i=h["id"]: n.attrs.get("data-hyp") == i)
        if len(rows) != 1:
            raise AssertionError(f"hipoteza {h['id']}: {len(rows)} wierszy na stronie (potrzebny 1)")
        shown = [n.text().strip() for n in rows[0].find_all(lambda n: "werdykt" in n.classes)]
        if shown != [verdict[h["id"]]]:
            raise AssertionError(f"hipoteza {h['id']}: werdykt na stronie {shown} ≠ {verdict[h['id']]!r} w metrics.json")


def test_check_hypotheses_helper(tmp_path):
    (tmp_path / "results" / "timetest").mkdir(parents=True)
    (tmp_path / "results" / "prereg.json").write_text('{"hypotheses": [{"id": "H3"}, {"id": "W1"}]}', encoding="utf-8")
    (tmp_path / "results" / "timetest" / "metrics.json").write_text(
        '{"hypotheses": [{"id": "H3", "verdict": "potwierdzona"}, {"id": "W1", "verdict": "niepotwierdzona"}]}',
        encoding="utf-8")
    row = '<table><tr data-hyp="{i}"><td><span class="werdykt">{v}</span></td></tr></table>'
    ok = row.format(i="H3", v="potwierdzona") + row.format(i="W1", v="niepotwierdzona")
    check_hypotheses(parse_html(ok), tmp_path)
    with pytest.raises(AssertionError, match="W1"):                       # werdykt upiększony
        check_hypotheses(parse_html(row.format(i="H3", v="potwierdzona") + row.format(i="W1", v="potwierdzona")), tmp_path)
    with pytest.raises(AssertionError, match="W1"):                       # hipoteza pominięta
        check_hypotheses(parse_html(row.format(i="H3", v="potwierdzona")), tmp_path)


def test_all_hypotheses_with_verdicts(page):
    check_hypotheses(page)


def test_timetest_numbers_have_sources(page):
    """W rozdziale o teście czasowym liczby wyników pochodzą z plików wyników (nie z próby, nie z ręki)."""
    srcs = [n.attrs["data-src"] for n in chapter(page, "test-czasowy").find_all(lambda n: "data-src" in n.attrs)]
    assert len([s for s in srcs if s.startswith("results/timetest/metrics.json")]) >= 40
    assert any(s.startswith("results/mutagenesis/summary.json") for s in srcs)


def test_tags_on_page_exist(page):
    import subprocess

    tags = set(subprocess.run(["git", "tag"], cwd=ROOT, capture_output=True, text=True).stdout.split())
    shown = {n.text().strip() for n in page.find_all(lambda n: n.tag == "code" and "tag" in n.classes)}
    assert {"prereg", "prereg-a1", "predictions-sealed"} <= shown
    assert shown <= tags, f"tagi na stronie, których nie ma w repozytorium: {shown - tags}"


def test_no_variant_labels_and_size():
    text = PAGE.read_text(encoding="utf-8")
    assert "label_2026" not in text and "T_labels" not in text
    assert len(text.encode("utf-8")) <= MAX_PAGE_BYTES


def test_exploratory_status_marked(page):
    """Rozdział o dalszych eksperymentach: każdy podrozdział z wynikiem ma plakietkę statusu."""
    ch = chapter(page, "dalsze")
    marks = [n.text() for n in ch.find_all(lambda n: "etyk" in n.classes)]
    assert sum("eksploracyjne" in m for m in marks) >= 4
    assert "potwierdzon" in ch.text() and "na T" in ch.text()


def test_demos_have_static_description(page):
    demos = page.find_all(lambda n: "demo" in n.classes)
    assert len(demos) >= 3
    for d in demos:
        opis = d.find_all(lambda n: "demo-opis" in n.classes)
        assert opis and len(opis[0].text().strip()) > 80, f"demonstracja {d.attrs.get('id')} bez opisu"


def technical_glossary_terms() -> list[str]:
    text = (ROOT / "TECHNICAL.md").read_text(encoding="utf-8")
    sec = text.split("## 19. Słowniczek", 1)[1].split("\n## ", 1)[0]
    rows = [r for r in sec.splitlines() if r.startswith("|") and not r.startswith("|---")]
    return [r.split("|")[1].strip() for r in rows[1:]]


def test_glossary_covers_technical(page):
    terms = technical_glossary_terms()
    assert len(terms) >= 25
    dts = " ¦ ".join(n.text().lower() for n in chapter(page, "slowniczek").find_all(lambda n: n.tag == "dt"))
    missing = [t for t in terms if t.lower() not in dts]
    assert not missing, f"brak w słowniczku: {missing}"


def test_glossary_links_to_chapters(page):
    for dd in chapter(page, "slowniczek").find_all(lambda n: n.tag == "dd"):
        links = [a.attrs.get("href", "") for a in dd.find_all(lambda n: n.tag == "a")]
        assert any(h[1:] in CHAPTERS for h in links), f"definicja bez odnośnika: {dd.text()[:60]}"


def test_jury_questions(page):
    qs = chapter(page, "pytania").find_all(lambda n: n.tag == "details" and "pytanie" in n.classes)
    assert len(qs) >= 15
    for q in qs:
        links = [a.attrs.get("href", "") for a in q.find_all(lambda n: n.tag == "a")]
        assert any(h[1:] in CHAPTERS for h in links), f"pytanie bez odnośnika: {q.text()[:60]}"
