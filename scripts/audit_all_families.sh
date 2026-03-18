#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "$0")/.." && pwd)"
cd "$BASE_DIR"

echo "======================================="
echo "Gene Family Pipeline QC Audit"
echo "Project: ubq_gene_family_pipeline"
echo "Date: $(date)"
echo "======================================="
echo

PROTEOME="inputs/proteome.fa"

if [ ! -f "$PROTEOME" ]; then
  echo "[FATAL] proteome not found: $PROTEOME"
  exit 1
fi

echo "Building proteome ID index..."

TMP_IDS=$(mktemp)

grep "^>" "$PROTEOME" \
  | sed 's/^>//' \
  | cut -d' ' -f1 \
  | sort -u > "$TMP_IDS"

echo "Proteome IDs: $(wc -l < "$TMP_IDS")"
echo

echo "Detecting families from config/ ..."

mapfile -t FAMS < <(
  find config -maxdepth 1 -type f -name '*.yml' \
  | sed 's#config/##' \
  | sed 's#\.yml$##' \
  | grep -v '^global$' \
  | LC_ALL=C sort
)

echo "Families detected: ${#FAMS[@]}"
echo

printf "%-28s %-6s %-6s %-6s %-6s %-6s  %s\n" \
"FAMILY" "HIGH" "RES" "NOHIT" "EXCL" "STAT" "MESSAGE"
printf "%-28s %-6s %-6s %-6s %-6s %-6s  %s\n" \
"------" "----" "---" "-----" "----" "----" "-------"

for F in "${FAMS[@]}"; do

  DIR="results/$F"

  HIGH="$DIR/${F}_high_conf.id"
  RES="$DIR/${F}_rescue.id"
  NOHIT="$DIR/${F}_nohit.id"
  EXCL="$DIR/${F}_excluded.tsv"
  QC="$DIR/${F}_qc.txt"

  STATUS="OK"
  MSG=""

  for f in "$HIGH" "$RES" "$NOHIT" "$EXCL" "$QC"; do
    if [ ! -f "$f" ]; then
      STATUS="ERROR"
      MSG="missing $(basename "$f")"
      break
    fi
  done

  HIGH_N=0
  RES_N=0
  NOHIT_N=0
  EXCL_N=0

  if [ "$STATUS" = "OK" ]; then

    HIGH_N=$(wc -l < "$HIGH")
    RES_N=$(wc -l < "$RES")
    NOHIT_N=$(wc -l < "$NOHIT")
    EXCL_N=$(tail -n +2 "$EXCL" | wc -l || true)

    OVERLAP=$(comm -12 \
      <(sort "$HIGH") \
      <(sort "$RES") | wc -l)

    if [ "$OVERLAP" -gt 0 ]; then
      STATUS="ERROR"
      MSG="high_conf ∩ rescue = $OVERLAP"
    fi

  fi

  printf "%-28s %-6s %-6s %-6s %-6s %-6s  %s\n" \
  "$F" "$HIGH_N" "$RES_N" "$NOHIT_N" "$EXCL_N" "$STATUS" "$MSG"

done

echo
echo "QC audit finished."

rm -f "$TMP_IDS"
