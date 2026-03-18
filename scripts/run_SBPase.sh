#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="SBPase"
CFG="config/SBPase.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF00316_RE="$(yget "$CFG" pfam.pf00316_re)"
PF18913_RE="$(yget "$CFG" pfam.pf18913_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"

HIGH_MIN="$(yget "$CFG" length.high_min 320)"
HIGH_MAX="$(yget "$CFG" length.high_max 500)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 280)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 550)"

BLAST_TASK="$(yget "$CFG" blast.task "$BLAST_TASK_DEFAULT")"
BLAST_EVALUE="$(yget "$CFG" blast.evalue "$BLAST_EVALUE_DEFAULT")"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
RESCUE_RE="$(yget "$CFG" rules.rescue_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"

log "[1/9] Pfam candidates: PF00316"
pfam_pick_ids "$PFAM" "$PF00316_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
log "Candidates (PF00316): $(wc -l < "${D}/${F}_candidates.id")"

log "[2/9] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/9] InterProScan on candidate FASTA (targeted appl only)"
if [ -s "${EVD}/${F}_interpro.tsv" ]; then
  log "Existing InterPro result found: ${EVD}/${F}_interpro.tsv"
else
  [ -f "$INTERPROSCAN_SH" ] || { echo "[ERROR] interproscan.sh not found: $INTERPROSCAN_SH"; exit 1; }
  "$INTERPROSCAN_SH" \
    -i "${D}/${F}_candidates.fa" \
    -f tsv \
    -dp \
    -cpu "$CPU" \
    -appl Pfam,SMART,ProSiteProfiles,ProSitePatterns,SUPERFAMILY,PANTHER,Gene3D,FunFam \
    -o "${EVD}/${F}_interpro.tsv"
fi

log "[4/9] Domain status table (PF00316 / PF18913)"
awk -F'\t' -v re1="$PF00316_RE" -v re2="$PF18913_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" '
BEGIN{OFS="\t"}
{
  gsub(/\r/,"",$0)
  ie=$(IEC)+0
  if(ie<=1e-5){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    if($2 ~ re1) pf00316[id]=1
    if($2 ~ re2) pf18913[id]=1
  }
}
END{
  for(id in pf00316){
    has1=(id in pf00316 ? 1 : 0)
    has2=(id in pf18913 ? 1 : 0)
    cls=(has1 && has2 ? "dual_domain" : "pf00316_only")
    print id, has1, has2, cls
  }
}' "$PFAM" | LC_ALL=C sort -k1,1 > "${D}/${F}_domain_status.tsv"

awk -F'\t' '$4=="dual_domain"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_dual_domain.id"
awk -F'\t' '$4=="pf00316_only"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_pf00316_only.id"

log "dual_domain: $(wc -l < "${D}/${F}_dual_domain.id")"
log "pf00316_only: $(wc -l < "${D}/${F}_pf00316_only.id")"

log "[5/9] InterPro classification"
: > "${D}/${F}_ipr_strict.id"
: > "${D}/${F}_ipr_support.id"
: > "${D}/${F}_ipr_other.id"

python3 - <<PY
from pathlib import Path

ipr = Path("${EVD}/${F}_interpro.tsv")
cand = Path("${D}/${F}_candidates.id")
strict_out = Path("${D}/${F}_ipr_strict.id")
support_out = Path("${D}/${F}_ipr_support.id")
other_out = Path("${D}/${F}_ipr_other.id")

target_ids = {x.strip() for x in cand.read_text().splitlines() if x.strip()}

strict_db = {"SMART", "ProSiteProfiles", "ProSitePatterns"}
support_db = {"Pfam", "SUPERFAMILY", "PANTHER", "Gene3D", "FunFam"}

strict_terms = [
    "sedoheptulose",
    "sedoheptulose-1,7-bisphosphatase",
    "sedoheptulose 1,7-bisphosphatase",
    "sbpase"
]

support_terms = [
    "bisphosphatase",
    "fructose-bisphosphatase",
    "fructose bisphosphatase",
    "sbpase",
    "sedoheptulose"
]

strict_ids = set()
support_ids = set()

if ipr.exists() and ipr.stat().st_size > 0:
    with ipr.open() as fh:
        for line in fh:
            line = line.rstrip("\\n")
            if not line or line.startswith("#"):
                continue
            c = line.split("\\t")
            if len(c) < 13:
                continue

            pid = c[0].strip()
            if pid not in target_ids:
                continue

            db = c[3].strip()
            sig_desc = c[5].strip().lower() if len(c) > 5 else ""
            ipr_desc = c[12].strip().lower() if len(c) > 12 else ""
            text = sig_desc + " || " + ipr_desc

            if db in strict_db and any(x in text for x in strict_terms):
                strict_ids.add(pid)
                continue

            if db in support_db and any(x in text for x in support_terms):
                support_ids.add(pid)

with strict_out.open("w") as fs, support_out.open("w") as fp, other_out.open("w") as fo:
    for pid in sorted(target_ids):
        if pid in strict_ids:
            fs.write(pid + "\\n")
        elif pid in support_ids:
            fp.write(pid + "\\n")
        else:
            fo.write(pid + "\\n")
PY

log "InterPro strict: $(wc -l < "${D}/${F}_ipr_strict.id")"
log "InterPro support: $(wc -l < "${D}/${F}_ipr_support.id")"
log "InterPro other: $(wc -l < "${D}/${F}_ipr_other.id")"

log "[6/9] Length table + QC bins"
fa_len_tsv "${D}/${F}_candidates.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[7/9] BLASTp ALL candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

comm -23 <(LC_ALL=C sort -u "${D}/${F}_candidates.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

log "[8/9] BLAST classification"
: > "${D}/${F}_blast_keep.id"
: > "${D}/${F}_blast_rescue.id"
: > "${D}/${F}_blast_reject.id"
: > "${D}/${F}_blast_other.id"

awk -F'\t' -v KEEP_RE="$KEEP_RE" -v RESCUE_RE="$RESCUE_RE" -v REMOVE_RE="$REMOVE_RE" 'BEGIN{IGNORECASE=1}
{
  q=$1; t=$7
  if(REMOVE_RE != "" && t ~ REMOVE_RE){print q >> "'"${D}/${F}_blast_reject.id"'"; next}
  if(KEEP_RE   != "" && t ~ KEEP_RE  ){print q >> "'"${D}/${F}_blast_keep.id"'"; next}
  if(RESCUE_RE != "" && t ~ RESCUE_RE){print q >> "'"${D}/${F}_blast_rescue.id"'"; next}
  print q >> "'"${D}/${F}_blast_other.id"'"
}' "${EVD}/${F}_blast_top1.tsv"

LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_dual_domain.id" > "${D}/${F}_dual_domain.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_support.id" > "${D}/${F}_ipr_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_rescue.id" > "${D}/${F}_blast_rescue.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

log "[9/9] Final 3-class decision"

# high_conf:
#   BLAST keep
#   AND high length
# InterPro / PF18913 保留作支持证据与QC统计，不再作为 high_conf 硬门槛
comm -12 "${D}/${F}_blast_keep.sorted.id" "${D}/${F}_high_len.sorted.id" > "${D}/${F}_high_conf.id"

LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"

# rejected:
#   BLAST explicit FBPase / non-target
cp "${D}/${F}_blast_reject.sorted.id" "${D}/${F}_rejected.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

# ambiguous:
#   candidates - high_conf - rejected
comm -23 "${D}/${F}_candidates.sorted.id" "${D}/${F}_high_conf.sorted.id" \
  | comm -23 - "${D}/${F}_rejected.sorted.id" \
  > "${D}/${F}_ambiguous.id"

log "[final] QC"
{
  echo "SBPase QC (final 3-class framework; targeted InterPro + functional purity; dual-domain used as support only)"  
  echo "Candidates (PF00316): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "dual_domain (PF00316+PF18913): $(wc -l < "${D}/${F}_dual_domain.id")"
  echo "pf00316_only: $(wc -l < "${D}/${F}_pf00316_only.id")"
  echo "InterPro strict: $(wc -l < "${D}/${F}_ipr_strict.id")"
  echo "InterPro support: $(wc -l < "${D}/${F}_ipr_support.id")"
  echo "InterPro other: $(wc -l < "${D}/${F}_ipr_other.id")"
  echo "High_len (${HIGH_MIN}-${HIGH_MAX}): $(wc -l < "${D}/${F}_high_len.id")"
  echo "Rescue_len (${RESCUE_MIN}-${RESCUE_MAX}): $(wc -l < "${D}/${F}_rescue_len.id")"
  echo "BLAST keep: $(wc -l < "${D}/${F}_blast_keep.id")"
  echo "BLAST rescue: $(wc -l < "${D}/${F}_blast_rescue.id")"
  echo "BLAST reject: $(wc -l < "${D}/${F}_blast_reject.id")"
  echo "BLAST other: $(wc -l < "${D}/${F}_blast_other.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
  echo "High_conf: $(wc -l < "${D}/${F}_high_conf.id")"
  echo "Ambiguous: $(wc -l < "${D}/${F}_ambiguous.id")"
  echo "Rejected: $(wc -l < "${D}/${F}_rejected.id")"
} | tee "${D}/${F}_qc.txt"

extract_fa_by_id "${D}/${F}_high_conf.id" "$PROTEOME" "${D}/${F}_high_conf.fa"
extract_fa_by_id "${D}/${F}_ambiguous.id" "$PROTEOME" "${D}/${F}_ambiguous.fa"
extract_fa_by_id "${D}/${F}_rejected.id" "$PROTEOME" "${D}/${F}_rejected.fa"

log "[done] Outputs:"
log "  ${D}/${F}_high_conf.id/.fa"
log "  ${D}/${F}_ambiguous.id/.fa"
log "  ${D}/${F}_rejected.id/.fa"
log "  ${D}/${F}_qc.txt"
