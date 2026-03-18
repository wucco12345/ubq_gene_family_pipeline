#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="EF1A"
CFG="config/${F}.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF_RE="$(yget "$CFG" pfam.pf_re '^PF00009([.][0-9]+)?$')"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"

HIGH_MIN="$(yget "$CFG" length.high_min 420)"
HIGH_MAX="$(yget "$CFG" length.high_max 480)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 400)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 520)"

BLAST_TASK="$(yget "$CFG" blast.task blastp)"
BLAST_EVALUE="$(yget "$CFG" blast.evalue 1e-10)"

INTERPRO_ENABLED="$(yget "$CFG" interpro.enabled true)"
INTERPRO_APPL="$(yget "$CFG" interpro.applications 'Pfam,SMART,CDD,ProSiteProfiles,ProSitePatterns,SUPERFAMILY,PANTHER,Gene3D,FunFam')"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"

MIN_PIDENT="$(yget "$CFG" quality.min_pident 40)"
MIN_QCOV="$(yget "$CFG" quality.min_qcov 0.60)"

log "[1/8] Pfam candidates: PF00009"
pfam_pick_ids "$PFAM" "$PF_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/8] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/8] Prepare InterPro-safe FASTA (strip * only for InterPro input)"
python3 - <<'PY'
from pathlib import Path

inp = Path("results/EF1A/EF1A_candidates.fa")
out = Path("results/EF1A/EF1A_candidates.interpro.fa")

with inp.open() as fi, out.open("w") as fo:
    for line in fi:
        if line.startswith(">"):
            fo.write(line)
        else:
            fo.write(line.replace("*", ""))
PY

log "[4/8] InterProScan on candidate FASTA"
if [ "$INTERPRO_ENABLED" = "true" ]; then
  if [ -s "${EVD}/${F}_interpro.tsv" ]; then
    log "Existing InterPro result found: ${EVD}/${F}_interpro.tsv"
  else
    [ -f "$INTERPROSCAN_SH" ] || { echo "[ERROR] interproscan.sh not found: $INTERPROSCAN_SH"; exit 1; }
    "$INTERPROSCAN_SH" \
      -i "${D}/${F}_candidates.interpro.fa" \
      -f tsv \
      -dp \
      -cpu "$CPU" \
      -appl "$INTERPRO_APPL" \
      -o "${EVD}/${F}_interpro.tsv"
  fi
else
  : > "${EVD}/${F}_interpro.tsv"
fi

log "[5/8] Length table + length bins (QC only)"
fa_len_tsv "${D}/${F}_candidates.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[6/8] BLASTp ALL candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[7/8] nohit = candidates - top1.id"
comm -23 \
  <(LC_ALL=C sort -u "${D}/${F}_candidates.id") \
  <(LC_ALL=C sort -u "${D}/${F}_top1.id") \
  > "${D}/${F}_nohit.id"

log "[8/8] Classify by BLAST top1 + minimum quality + length sanity"
: > "${D}/${F}_keep_by_blast.id"
: > "${D}/${F}_remove_by_blast.id"
: > "${D}/${F}_ambiguous_by_blast.id"

awk -F'\t' \
  -v KEEP_RE="$KEEP_RE" \
  -v REMOVE_RE="$REMOVE_RE" \
  -v LEN_TSV="${EVD}/${F}_len.tsv" \
  -v MIN_PID="$MIN_PIDENT" \
  -v MIN_QCOV="$MIN_QCOV" \
  -v HIGH_MIN="$HIGH_MIN" \
  -v HIGH_MAX="$HIGH_MAX" \
  -v RESCUE_MIN="$RESCUE_MIN" \
  -v RESCUE_MAX="$RESCUE_MAX" '
BEGIN{
  IGNORECASE=1
  OFS="\t"
  while((getline < LEN_TSV) > 0){
    qlen[$1]=$2+0
  }
  close(LEN_TSV)
}
{
  q=$1
  pid=$3+0
  alen=$4+0
  title=$7
  ql=(q in qlen ? qlen[q] : 0)
  qcov=(ql>0 ? alen/ql : 0)

  # explicit hard remove first
  if(title ~ REMOVE_RE){
    print q >> "'"${D}/${F}_remove_by_blast.id"'"
    next
  }

  # EF1A-like top1: classify by quality + length
  if(title ~ KEEP_RE){
    if(pid >= MIN_PID && qcov >= MIN_QCOV && ql >= HIGH_MIN && ql <= HIGH_MAX){
      print q >> "'"${D}/${F}_keep_by_blast.id"'"
    } else if(pid >= MIN_PID && qcov >= MIN_QCOV && ql >= RESCUE_MIN && ql <= RESCUE_MAX){
      print q >> "'"${D}/${F}_ambiguous_by_blast.id"'"
    } else {
      print q >> "'"${D}/${F}_remove_by_blast.id"'"
    }
    next
  }

  # non-EF1A top1 default to rejected, not ambiguous
  print q >> "'"${D}/${F}_remove_by_blast.id"'"
}' "${EVD}/${F}_blast_top1.tsv"

LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_top1.id" > "${D}/${F}_top1.sorted.id"
LC_ALL=C sort -u "${D}/${F}_keep_by_blast.id" > "${D}/${F}_keep_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_remove_by_blast.id" > "${D}/${F}_remove_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ambiguous_by_blast.id" > "${D}/${F}_ambiguous_by_blast.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

cp "${D}/${F}_keep_by_blast.sorted.id" "${D}/${F}_high_conf.id"
: > "${D}/${F}_rescue.id"

{
  echo "EF1A QC (run stage; InterPro prefetched, BLAST-driven decision)"
  echo "Candidates (PF00009): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "InterPro TSV lines: $(wc -l < "${EVD}/${F}_interpro.tsv")"
  echo "High_len (${HIGH_MIN}-${HIGH_MAX}): $(wc -l < "${D}/${F}_high_len.id")"
  echo "Rescue_len (${RESCUE_MIN}-${RESCUE_MAX}): $(wc -l < "${D}/${F}_rescue_len.id")"
  echo "Keep_by_blast: $(wc -l < "${D}/${F}_keep_by_blast.id")"
  echo "Remove_by_blast: $(wc -l < "${D}/${F}_remove_by_blast.id")"
  echo "Ambiguous_by_blast: $(wc -l < "${D}/${F}_ambiguous_by_blast.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
} > "${D}/${F}_qc.txt"

echo "[DONE] outputs in ${D}"
