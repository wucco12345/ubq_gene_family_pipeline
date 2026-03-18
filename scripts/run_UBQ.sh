#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="UBQ"
CFG="config/${F}.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF_RE="$(yget "$CFG" pfam.pf_re '^PF00240([.][0-9]+)?$')"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

BLAST_TASK="$(yget "$CFG" blast.task blastp)"
BLAST_TASK_SHORT="$(yget "$CFG" blast.task_short blastp-short)"
BLAST_EVALUE="$(yget "$CFG" blast.evalue 1e-10)"

INTERPRO_ENABLED="$(yget "$CFG" interpro.enabled true)"
INTERPRO_APPL="$(yget "$CFG" interpro.applications 'Pfam,SMART,CDD,ProSiteProfiles,ProSitePatterns,SUPERFAMILY,PANTHER,Gene3D,FunFam')"

POS_RE="$(yget "$CFG" rules.pos_re)"
NEG_RE="$(yget "$CFG" rules.neg_re)"

KEEP_MIN_POS="$(yget "$CFG" top5_consensus.keep_min_pos_hits 3)"
RESCUE_MIN_POS="$(yget "$CFG" top5_consensus.rescue_min_pos_hits 4)"
HARD_NEG_MIN_HITS="$(yget "$CFG" top5_consensus.hard_neg_min_hits 2)"

log "[1/8] Pfam candidates: PF00240"
pfam_pick_ids "$PFAM" "$PF_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
cp "${D}/${F}_candidates.id" "${D}/${F}_candidates.raw.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/8] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/8] Prepare InterPro-safe FASTA (strip * only for InterPro input)"
python3 - <<'PY'
from pathlib import Path

inp = Path("results/UBQ/UBQ_candidates.fa")
out = Path("results/UBQ/UBQ_candidates.interpro.fa")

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

log "[5/8] Save PFam hit intervals + merged repeat counts"
awk -F'\t' -v re="$PF_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" -v AF="$ALI_FROM_COL" -v AT="$ALI_TO_COL" '
BEGIN{OFS="\t"}
{
  gsub(/\r/,"",$0)
}
($2 ~ re) {
  ie=$(IEC)+0
  if(ie<=1e-5){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    a=$(AF)+0
    b=$(AT)+0
    if(a>b){tmp=a; a=b; b=tmp}
    print id, a, b, ie, $2
  }
}' "$PFAM" | LC_ALL=C sort -k1,1 -k2,2n > "${EVD}/${F}_pfam_hits.tsv"

awk '
BEGIN{OFS="\t"}
{
  id=$1; s=$2+0; e=$3+0
  if(id!=cur && cur!=""){
    print cur, seg
  }
  if(id!=cur){
    cur=id; seg=1; me=e
  } else {
    if(s <= me+1){
      if(e>me) me=e
    } else {
      seg++
      me=e
    }
  }
}
END{
  if(cur!="") print cur, seg
}
' "${EVD}/${F}_pfam_hits.tsv" > "${D}/${F}_repeat_merged_counts.tsv"

awk '$2>=2{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_poly_merged.id"
awk '$2==1{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat1.id"

log "poly_merged (repeat>=2): $(wc -l < "${D}/${F}_poly_merged.id")"
log "repeat1 (repeat==1): $(wc -l < "${D}/${F}_repeat1.id")"

log "[6/8] BLAST repeat1 vs Swiss-Prot (top5 -> top1)"
extract_fa_by_id "${D}/${F}_repeat1.id" "$PROTEOME" "${D}/${F}_repeat1.fa"
log "repeat1 FASTA seqs: $(grep -c '^>' "${D}/${F}_repeat1.fa")"

blast_top5 "${D}/${F}_repeat1.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK_SHORT" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

comm -23 \
  <(LC_ALL=C sort -u "${D}/${F}_repeat1.id") \
  <(LC_ALL=C sort -u "${D}/${F}_top1.id") \
  > "${D}/${F}_nohit.id"

log "[7/8] Classify repeat1 by top5 consensus"
: > "${D}/${F}_repeat1_keep_polyubq.id"
: > "${D}/${F}_repeat1_remove_nonubq.id"
: > "${D}/${F}_repeat1_ambiguous.id"
: > "${D}/${F}_remove_by_blast.id"

awk -F'\t' -v POS_RE="$POS_RE" -v NEG_RE="$NEG_RE" 'BEGIN{IGNORECASE=1; OFS="\t"}
{
  q=$1
  t=$7

  if (t ~ /polyubiquitin/) pos[q]++
  if (t ~ /(^|[^-])ubiquitin([^a-z]|$)/ && t !~ /ubiquitin-like/) pos[q]++

  if (t ~ NEG_RE) neg[q]++
  if (t ~ /(ubiquitin-ribosomal protein|ribosomal protein eL40|ribosomal protein eS31|RPL40|RPS27A)/) neg[q]++

  n[q]++
}
END{
  for(q in n){
    if(!(q in pos)) pos[q]=0
    if(!(q in neg)) neg[q]=0
    print q, pos[q], neg[q], n[q]
  }
}' "${EVD}/${F}_vs_sprot.tsv" \
| LC_ALL=C sort -k1,1 > "${D}/${F}_repeat1_top5_keywords.tsv"

cut -f1,7 "${EVD}/${F}_blast_top1.tsv" | LC_ALL=C sort -k1,1 > "${D}/${F}_repeat1_top1_title.tsv"

join -t $'\t' -a 1 -e 'NA' -o '0,1.2,2.2,2.3,2.4' \
  "${D}/${F}_repeat1_top1_title.tsv" \
  "${D}/${F}_repeat1_top5_keywords.tsv" \
  > "${D}/${F}_repeat1_classify.tsv"

awk -F'\t' \
  -v KEEP_MIN_POS="$KEEP_MIN_POS" \
  -v RESCUE_MIN_POS="$RESCUE_MIN_POS" \
  -v HARD_NEG_MIN_HITS="$HARD_NEG_MIN_HITS" '
BEGIN{OFS="\t"; IGNORECASE=1}
{
  q=$1
  title=$2
  pos=$3+0
  neg=$4+0
  topN=$5+0

  top1_pos = (title ~ /polyubiquitin/) || ((title ~ /(^|[^-])ubiquitin([^a-z]|$)/) && title !~ /ubiquitin-like/)
  top1_neg = (title ~ /(RUB1|RUB2|NEDD8|SUMO|ubiquitin-like domain-containing|phosphatidylinositol 4-kinase|PI4K|ubiquitin-ribosomal protein|ribosomal protein eL40|ribosomal protein eS31|RPL40|RPS27A|BAG family|RAD23|DSK2|DDI1|UBL5|splicing factor|SF3A1|TAF1|transcription initiation factor|PIRL8|IRL8|LRR protein)/)
  if (top1_neg || neg >= HARD_NEG_MIN_HITS) {
    print q > "'"${D}/${F}_repeat1_remove_nonubq.id"'"
    next
  }

  if (top1_pos && pos >= KEEP_MIN_POS && neg == 0) {
    print q > "'"${D}/${F}_repeat1_keep_polyubq.id"'"
    next
  }

  if (pos >= RESCUE_MIN_POS && neg == 0) {
    print q > "'"${D}/${F}_repeat1_keep_polyubq.id"'"
    next
  }

  print q > "'"${D}/${F}_repeat1_ambiguous.id"'"
}' "${D}/${F}_repeat1_classify.tsv"

LC_ALL=C sort -u "${D}/${F}_repeat1_keep_polyubq.id" > "${D}/${F}_repeat1_keep_polyubq.sorted.id"
LC_ALL=C sort -u "${D}/${F}_repeat1_remove_nonubq.id" > "${D}/${F}_repeat1_remove_nonubq.sorted.id"
LC_ALL=C sort -u "${D}/${F}_repeat1_ambiguous.id" > "${D}/${F}_repeat1_ambiguous.sorted.id"

cp "${D}/${F}_repeat1_remove_nonubq.sorted.id" "${D}/${F}_remove_by_blast.id"

log "[8/8] Run-level QC"
{
  echo "UBQ QC (run stage; structure-first + repeat1 top5 consensus)"
  echo "Candidates (PF00240): $(wc -l < "${D}/${F}_candidates.id")"
  echo "poly_merged (repeat>=2): $(wc -l < "${D}/${F}_poly_merged.id")"
  echo "repeat1: $(wc -l < "${D}/${F}_repeat1.id")"
  echo "repeat1_keep_polyubq: $(wc -l < "${D}/${F}_repeat1_keep_polyubq.id")"
  echo "repeat1_remove_nonubq: $(wc -l < "${D}/${F}_repeat1_remove_nonubq.id")"
  echo "repeat1_ambiguous: $(wc -l < "${D}/${F}_repeat1_ambiguous.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
  echo "InterPro TSV lines: $(wc -l < "${EVD}/${F}_interpro.tsv")"
} > "${D}/${F}_qc.txt"

echo "[DONE] outputs in ${D}"
