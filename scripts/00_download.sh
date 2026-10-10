#!/usr/bin/env bash
# Pobranie danych źródłowych (TECHNICAL §4) i wpis do data/MANIFEST.json.
#
# Skrypt jest idempotentny: pliki, które już leżą w data/raw/, pomija i tylko
# liczy im SHA-256 + datę wydania. Jeśli ktoś pobrał dane ręcznie z przeglądarki,
# wystarczy wrzucić je do data/raw/ i uruchomić ten skrypt — uzupełni manifest.
#
# Archiwalnego ClinVar ze stycznia 2023 skrypt NIE pobiera sam: katalog archiwum
# trzeba otworzyć w przeglądarce i wybrać pierwsze wydanie ze stycznia (nazwa
# clinvar_2023MMDD.vcf.gz). To decyzja do zapisania w dzienniku.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW_DIR="$REPO_ROOT/data/raw"
MANIFEST="$REPO_ROOT/data/MANIFEST.json"

GENOME_URL="https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
GENOME_FILE="Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
CLINVAR_NEW_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
CLINVAR_ARCHIVE_URL="https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/2023/"

mkdir -p "$RAW_DIR"
cd "$REPO_ROOT"

# Wpis do manifestu robimy w Pythonie — ta sama funkcja, którą pokrywają testy.
record() {  # record <klucz> <plik>
  PYTHONPATH="$REPO_ROOT/src" python -c "
import sys
from wyrocznia.utils import record_download
e = record_download(sys.argv[1], sys.argv[2], sys.argv[3])
print(f\"  manifest[{sys.argv[2]}]: {e['file']} sha256={e['sha256'][:12]}... fileDate={e.get('fileDate')}\")
" "$MANIFEST" "$1" "$2"
}

download() {  # download <url> <plik docelowy>
  if [[ -f "$2" ]]; then
    echo "  jest już na dysku: $(basename "$2")"
  else
    echo "  pobieram: $(basename "$2")"
    curl -L --fail --retry 3 -C - -o "$2" "$1"
  fi
  gzip -t "$2"  # kontrola, czy archiwum nie jest ucięte
}

echo "[1/3] Genom GRCh38 (Ensembl, ~0,9 GB)"
download "$GENOME_URL" "$RAW_DIR/$GENOME_FILE"
record genome "$RAW_DIR/$GENOME_FILE"

echo "[2/3] ClinVar — wydanie bieżące (2026)"
TMP_NEW="$RAW_DIR/clinvar_current.vcf.gz"
download "$CLINVAR_NEW_URL" "$TMP_NEW"
curl -sL --fail "$CLINVAR_NEW_URL.md5" -o "$TMP_NEW.md5" || echo "  (brak pliku .md5 — pomijam kontrolę md5)"
# Nazwę docelową bierzemy z nagłówka ##fileDate, żeby z nazwy pliku było widać wydanie.
NEW_DATE="$(PYTHONPATH="$REPO_ROOT/src" python -c "
import sys
from wyrocznia.utils import read_vcf_file_date
print((read_vcf_file_date(sys.argv[1]) or 'unknown').replace('-', ''))
" "$TMP_NEW")"
CLINVAR_NEW_FILE="$RAW_DIR/clinvar_${NEW_DATE}.vcf.gz"
if [[ "$TMP_NEW" != "$CLINVAR_NEW_FILE" ]]; then
  mv -n "$TMP_NEW" "$CLINVAR_NEW_FILE"
  rm -f "$TMP_NEW" "$TMP_NEW.md5"
fi
record clinvar_new "$CLINVAR_NEW_FILE"

echo "[3/3] ClinVar — wydanie archiwalne ze stycznia 2023 (ręcznie)"
OLD_FILE="$(ls "$RAW_DIR"/clinvar_2023*.vcf.gz 2>/dev/null | head -n 1 || true)"
if [[ -z "$OLD_FILE" ]]; then
  cat <<EOF
  BRAK pliku clinvar_2023MMDD.vcf.gz w data/raw/.
  1. Otwórz $CLINVAR_ARCHIVE_URL
  2. Pobierz PIERWSZE wydanie ze stycznia 2023 (clinvar_2023MMDD.vcf.gz).
  3. Zapisz je w data/raw/ i uruchom ten skrypt ponownie.
  4. Dokładną nazwę wpisz do docs/dziennik.md.
EOF
  exit 1
fi
gzip -t "$OLD_FILE"
record clinvar_old "$OLD_FILE"

echo
echo "Gotowe. Zacommituj data/MANIFEST.json (same dane są w .gitignore)."
