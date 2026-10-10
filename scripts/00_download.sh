#!/usr/bin/env bash
# Pobranie / sprawdzenie danych źródłowych (TECHNICAL §4) i wpis do data/MANIFEST.json.
#
# Skrypt jest idempotentny: pliki, które już leżą w data/raw/, pomija i tylko
# sprawdza ich kompletność, liczy SHA-256 i odczytuje datę wydania. Jeśli ktoś
# pobrał dane ręcznie z przeglądarki, wystarczy wrzucić je do data/raw/
# i uruchomić ten skrypt — uzupełni manifest.
#
# Do manifestu trafiają TYLKO pliki, które przeszły kontrolę kompletności.
# Ucięty plik to najgroźniejszy błąd w tym projekcie: nic się nie wysypie,
# a wyniki byłyby policzone na ułamku danych.
#
# Archiwalnego ClinVar ze stycznia 2023 skrypt NIE pobiera sam: katalog archiwum
# trzeba otworzyć w przeglądarce i wybrać pierwsze wydanie ze stycznia (nazwa
# clinvar_2023MMDD.vcf.gz). To decyzja do zapisania w dzienniku.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW_DIR="$REPO_ROOT/data/raw"
MANIFEST="$REPO_ROOT/data/MANIFEST.json"
CONFIG="${CONFIG:-$REPO_ROOT/configs/default.yaml}"

GENOME_URL="https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
GENOME_FILE="Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
CLINVAR_NEW_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
CLINVAR_ARCHIVE_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2023/"

mkdir -p "$RAW_DIR"
cd "$REPO_ROOT"

# Interpreter: najpierw projektowy .venv (wtedy skrypt działa bez `activate`),
# potem python3, na końcu python. Na macOS samo `python` często nie istnieje.
if [[ -x "$REPO_ROOT/.venv/bin/python" ]]; then
  PYTHON="$REPO_ROOT/.venv/bin/python"
elif command -v python3 >/dev/null 2>&1; then
  PYTHON="python3"
elif command -v python >/dev/null 2>&1; then
  PYTHON="python"
else
  echo "BŁĄD: nie znalazłem Pythona. Utwórz środowisko: python3.11 -m venv .venv" >&2
  exit 1
fi
export PYTHONPATH="$REPO_ROOT/src"

# --- pomocniki ---------------------------------------------------------------

# Pierwszy istniejący plik pasujący do wzorca (także wersja rozpakowana).
find_local() {  # find_local <wzorzec>...
  local pat
  for pat in "$@"; do
    local hit
    hit="$(ls -1 $pat 2>/dev/null | head -n 1 || true)"
    [[ -n "$hit" ]] && { echo "$hit"; return 0; }
  done
  return 1
}

# Który plik ClinVar jest archiwalny, a który bieżący — rozstrzyga funkcja
# w Pythonie (pokryta testami), na podstawie roku z configu. W skrypcie nie ma
# wpisanego żadnego roku, więc nie przestanie działać w kolejnym roku.
clinvar_path() {  # clinvar_path archive|current
  "$PYTHON" -c "
import sys
from wyrocznia.utils import find_clinvar_files, load_config
cfg = load_config(sys.argv[1])
archive, current = find_clinvar_files(sys.argv[2], cfg['data']['clinvar_archive_year'])
print((archive if sys.argv[3] == 'archive' else current) or '')
" "$CONFIG" "$RAW_DIR" "$1"
}

# Wpis do manifestu robimy w Pythonie — ta sama funkcja, którą pokrywają testy.
record() {  # record <klucz> <plik>
  "$PYTHON" -c "
import sys
from wyrocznia.utils import record_download
e = record_download(sys.argv[1], sys.argv[2], sys.argv[3])
print(f\"  manifest[{sys.argv[2]}]: {e['file']} sha256={e['sha256'][:12]}... fileDate={e.get('fileDate')}\")
" "$MANIFEST" "$1" "$2"
}

# Czy archiwum jest kompletne i zgodne z sumą md5 z NCBI.
check_archive() {  # check_archive <plik>
  local f="$1"
  if [[ "$f" != *.gz ]]; then
    echo "  UWAGA: $(basename "$f") jest rozpakowany — nie da się sprawdzić ani md5," >&2
    echo "         ani sumy kontrolnej gzipa. Trzymaj pliki źródłowe w .gz." >&2
    return 0
  fi
  if gzip -t "$f" 2>/dev/null; then
    echo "  gzip -t: OK (archiwum kompletne)"
  else
    echo "  BŁĄD: $(basename "$f") jest uszkodzony albo ucięty — pobierz ponownie." >&2
    return 1
  fi
  if [[ -f "$f.md5" ]]; then
    # Plik .md5 z NCBI ma w sobie ścieżkę z ich serwera — bierzemy samą sumę.
    local want have
    want="$(awk '{print $1}' "$f.md5")"
    have="$(md5 -q "$f" 2>/dev/null || md5sum "$f" | awk '{print $1}')"
    if [[ "$want" == "$have" ]]; then
      echo "  md5: OK"
    else
      echo "  BŁĄD: md5 się nie zgadza (oczekiwano $want, jest $have)." >&2
      return 1
    fi
  fi
}

# VCF bez ani jednego wiersza danych = pobrany sam nagłówek.
check_vcf() {  # check_vcf <plik>
  local rows
  rows="$("$PYTHON" -c "
import gzip, sys
p = sys.argv[1]
op = gzip.open if p.endswith('.gz') else open
n = 0
with op(p, 'rt', errors='replace') as fh:
    for line in fh:
        if not line.startswith('#'):
            n += 1
print(n)
" "$1")"
  if [[ "$rows" -lt 100000 ]]; then
    echo "  BŁĄD: $(basename "$1") ma tylko $rows wierszy danych." >&2
    echo "        Wydanie ClinVar dla GRCh38 ma ich grubo ponad milion — plik jest ucięty." >&2
    return 1
  fi
  echo "  wiersze danych: $rows"
}

# FASTA musi zawierać wszystkie chromosomy z configu (1–22, X).
check_fasta() {  # check_fasta <plik>
  local names
  if [[ "$1" == *.gz ]]; then
    names="$(gunzip -c "$1" | grep '^>' | awk '{print substr($1,2)}')"
  else
    names="$(grep '^>' "$1" | awk '{print substr($1,2)}')"
  fi
  "$PYTHON" -c "
import sys, yaml
cfg = yaml.safe_load(open(sys.argv[1]))
have = {n.removeprefix('chr') for n in sys.stdin.read().split()}
want = set(cfg['data']['chroms'])
missing = sorted(want - have, key=lambda c: (len(c), c))
print(f'  rekordy w FASTA: {len(have)}')
if missing:
    print(f'  BŁĄD: brakuje chromosomów: {\", \".join(missing)}', file=sys.stderr)
    print('        To nie jest kompletny primary assembly — pobierz plik ponownie.', file=sys.stderr)
    sys.exit(1)
print('  wszystkie chromosomy 1-22 i X obecne')
" "$CONFIG" <<<"$names"
}

# --- 1. genom ----------------------------------------------------------------

echo "[1/3] Genom GRCh38 (Ensembl, ~0,9 GB spakowany)"
if GENOME_LOCAL="$(find_local "$RAW_DIR/*.dna.primary_assembly.fa.gz" "$RAW_DIR/*.dna.primary_assembly.fa")"; then
  echo "  jest już na dysku: $(basename "$GENOME_LOCAL")"
else
  GENOME_LOCAL="$RAW_DIR/$GENOME_FILE"
  echo "  pobieram: $GENOME_FILE"
  curl -L --fail --retry 3 -C - -o "$GENOME_LOCAL" "$GENOME_URL"
fi
check_archive "$GENOME_LOCAL"
check_fasta "$GENOME_LOCAL"
record genome "$GENOME_LOCAL"

# --- 2. ClinVar archiwalny (wydanie z roku `clinvar_archive_year`) -----------
# Rozstrzygamy je PRZED wydaniem bieżącym: bieżącym jest każdy plik ClinVar,
# który nie jest archiwalnym. Inaczej archiwum mogłoby wylądować w manifeście
# jako wydanie bieżące.

ARCHIVE_YEAR="$("$PYTHON" -c "
import sys
from wyrocznia.utils import load_config
print(load_config(sys.argv[1])['data']['clinvar_archive_year'])
" "$CONFIG")"

echo "[2/3] ClinVar — wydanie archiwalne z $ARCHIVE_YEAR (wybierane ręcznie)"
OLD_LOCAL="$(clinvar_path archive)"
if [[ -z "$OLD_LOCAL" ]]; then
  cat >&2 <<EOF
  BRAK pliku clinvar_${ARCHIVE_YEAR}MMDD.vcf.gz w data/raw/.
  1. Otwórz ${CLINVAR_ARCHIVE_URL}
  2. Pobierz PIERWSZE wydanie ze stycznia $ARCHIVE_YEAR (clinvar_${ARCHIVE_YEAR}MMDD.vcf.gz) wraz z .md5.
  3. Zapisz je w data/raw/ (NIE rozpakowuj) i uruchom ten skrypt ponownie.
  4. Dokładną nazwę wpisz do docs/dziennik.md.
EOF
  exit 1
fi
echo "  jest już na dysku: $(basename "$OLD_LOCAL")"
check_archive "$OLD_LOCAL"
check_vcf "$OLD_LOCAL"
record clinvar_old "$OLD_LOCAL"

# --- 3. ClinVar bieżący ------------------------------------------------------

echo "[3/3] ClinVar — wydanie bieżące"
NEW_LOCAL="$(clinvar_path current)"
if [[ -z "$NEW_LOCAL" ]]; then
  TMP_NEW="$RAW_DIR/clinvar_current.vcf.gz"
  echo "  pobieram: clinvar.vcf.gz"
  curl -L --fail --retry 3 -C - -o "$TMP_NEW" "$CLINVAR_NEW_URL"
  curl -sL --fail "$CLINVAR_NEW_URL.md5" -o "$TMP_NEW.md5" || echo "  (brak .md5 — pomijam kontrolę md5)"
  # Nazwę bierzemy z nagłówka ##fileDate: plik na serwerze NCBI nazywa się
  # zawsze clinvar.vcf.gz i zmienia się co tydzień.
  NEW_DATE="$("$PYTHON" -c "
import sys
from wyrocznia.utils import read_vcf_file_date
print((read_vcf_file_date(sys.argv[1]) or 'unknown').replace('-', ''))
" "$TMP_NEW")"
  NEW_LOCAL="$RAW_DIR/clinvar_${NEW_DATE}.vcf.gz"
  mv "$TMP_NEW" "$NEW_LOCAL"
  [[ -f "$TMP_NEW.md5" ]] && mv "$TMP_NEW.md5" "$NEW_LOCAL.md5"
else
  echo "  jest już na dysku: $(basename "$NEW_LOCAL")"
fi
check_archive "$NEW_LOCAL"
check_vcf "$NEW_LOCAL"
record clinvar_new "$NEW_LOCAL"

echo
echo "Gotowe. Zacommituj data/MANIFEST.json (same dane są w .gitignore)."
echo "Następny krok: python scripts/01_prepare_genome.py --config configs/default.yaml"
