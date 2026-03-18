#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="ACT"
CFG="config/ACT.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "${D}" "${EVD}"

PF_RE="$(yget "$CFG" pfam.pf_re '^PF00022([.][0-9]+)?$')"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"

HIGH_MIN="$(yget "$CFG" length.high_min 300)"
HIGH_MAX="$(yget "$CFG" length.high_max 450)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 250)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 500)"

BLAST_TASK="$(yget "$CFG" blast.task blastp)"
BLAST_EVALUE="$(yget "$CFG" blast.evalue 1e-10)"

log "[1/8] Pfam candidates: PF00022"
pfam_pick_ids "$PFAM" "$PF_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
cp "${D}/${F}_candidates.id" "${D}/${F}_candidates.raw.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/8] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/8] Prepare InterPro-safe FASTA (strip * only for InterPro input)"
python3 - <<'PY'
from pathlib import Path

inp = Path("results/ACT/ACT_candidates.fa")
out = Path("results/ACT/ACT_candidates.interpro.fa")

with inp.open() as fi, out.open("w") as fo:
    for line in fi:
        if line.startswith(">"):
            fo.write(line)
        else:
            fo.write(line.replace("*", ""))
PY

log "[4/8] InterProScan on candidate FASTA"
if [ -s "${EVD}/${F}_interpro.tsv" ]; then
  log "Existing InterPro result found: ${EVD}/${F}_interpro.tsv"
else
  [ -f "$INTERPROSCAN_SH" ] || { echo "[ERROR] interproscan.sh not found: $INTERPROSCAN_SH"; exit 1; }
  "$INTERPROSCAN_SH" \
    -i "${D}/${F}_candidates.interpro.fa" \
    -f tsv \
    -dp \
    -cpu "$CPU" \
    -appl Pfam,ProSiteProfiles,ProSitePatterns,SMART,SUPERFAMILY,PANTHER,Gene3D,FunFam \
    -o "${EVD}/${F}_interpro.tsv"
fi

log "[5/8] Length table + QC bins"
fa_len_tsv "${D}/${F}_candidates.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len_all.id"

log "[6/8] BLASTp candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[7/8] BLAST classification"
: > "${D}/${F}_keep_by_blast.id"
: > "${D}/${F}_remove_by_blast.id"
: > "${D}/${F}_ambiguous_by_blast.id"

awk -F'\t' '
BEGIN{IGNORECASE=1}
{
  q=$1
  t=$7

  is_keep=0
  is_remove=0

  if (t ~ /(^|[^A-Za-z])(actin|actin-[0-9]+)([^A-Za-z]|$)/) is_keep=1
  if (t ~ /actin 1/) is_keep=1
  if (t ~ /actin 2/) is_keep=1
  if (t ~ /actin 3/) is_keep=1
  if (t ~ /actin-1/) is_keep=1
  if (t ~ /actin-2/) is_keep=1
  if (t ~ /actin-3/) is_keep=1

  if (t ~ /actin-related/) is_remove=1
  if (t ~ /arp[0-9]/) is_remove=1
  if (t ~ /arp2/) is_remove=1
  if (t ~ /arp3/) is_remove=1
  if (t ~ /arp4/) is_remove=1
  if (t ~ /arp5/) is_remove=1
  if (t ~ /arp6/) is_remove=1
  if (t ~ /arp7/) is_remove=1
  if (t ~ /arp8/) is_remove=1
  if (t ~ /arp9/) is_remove=1
  if (t ~ /hbp/) is_remove=1
  if (t ~ /bzip/) is_remove=1
  if (t ~ /transcription factor/) is_remove=1
  if (t ~ /capping protein/) is_remove=1
  if (t ~ /gelsolin/) is_remove=1
  if (t ~ /cofilin/) is_remove=1

  if (is_remove==1) {
    print q >> "'"${D}/${F}_remove_by_blast.id"'"
    next
  }
  if (is_keep==1) {
    print q >> "'"${D}/${F}_keep_by_blast.id"'"
    next
  }
  print q >> "'"${D}/${F}_ambiguous_by_blast.id"'"
}' "${EVD}/${F}_blast_top1.tsv"

log "[8/8] Prepare sorted IDs"
comm -23 \
  <(LC_ALL=C sort -u "${D}/${F}_candidates.id") \
  <(LC_ALL=C sort -u "${D}/${F}_top1.id") \
  > "${D}/${F}_nohit.id"

LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_top1.id" > "${D}/${F}_top1.sorted.id"
LC_ALL=C sort -u "${D}/${F}_keep_by_blast.id" > "${D}/${F}_keep_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_remove_by_blast.id" > "${D}/${F}_remove_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ambiguous_by_blast.id" > "${D}/${F}_ambiguous_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

cp "${D}/${F}_keep_by_blast.sorted.id" "${D}/${F}_high_conf.id"
: > "${D}/${F}_rescue.id"

{
  echo "ACT QC (run stage; NAC-like InterPro order)"
  echo "Candidates: $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "InterPro TSV lines: $(wc -l < "${EVD}/${F}_interpro.tsv")"
  echo "High_len (${HIGH_MIN}-${HIGH_MAX}): $(wc -l < "${D}/${F}_high_len.id")"
  echo "Rescue_len (${RESCUE_MIN}-${RESCUE_MAX}): $(wc -l < "${D}/${F}_rescue_len_all.id")"
  echo "BLAST keep: $(wc -l < "${D}/${F}_keep_by_blast.id")"
  echo "BLAST remove: $(wc -l < "${D}/${F}_remove_by_blast.id")"
  echo "BLAST ambiguous: $(wc -l < "${D}/${F}_ambiguous_by_blast.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
} > "${D}/${F}_qc.txt"

echo "[DONE] run outputs in ${D}"
