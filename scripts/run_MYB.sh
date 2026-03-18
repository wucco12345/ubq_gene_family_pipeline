#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="MYB"
CFG="config/MYB.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF_RE="$(yget "$CFG" pfam.pf_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

HIGH_MIN="$(yget "$CFG" length.high_min 250)"
HIGH_MAX="$(yget "$CFG" length.high_max 450)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 200)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 600)"

BLAST_TASK="$(yget "$CFG" blast.task blastp)"
BLAST_EVALUE="$(yget "$CFG" blast.evalue 1e-10)"

MIN_REPEAT_LEN="$(yget "$CFG" motif.min_repeat_len 40)"
MAX_REPEAT_GAP="$(yget "$CFG" motif.max_repeat_gap 25)"
R2_MIN_W_COUNT="$(yget "$CFG" motif.r2_min_w_count 2)"
R3_MIN_W_COUNT="$(yget "$CFG" motif.r3_min_w_count 1)"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
RESCUE_RE="$(yget "$CFG" rules.rescue_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.hard_remove_top1_re)"

log "[1/12] Pfam candidates: PF00249 (iE<=1e-5)"
pfam_pick_ids "$PFAM" "$PF_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
cp "${D}/${F}_candidates.id" "${D}/${F}_candidates.raw.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/12] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/12] InterProScan on candidate FASTA (Pfam + ProSiteProfiles + ProSitePatterns + SMART only)"
if [ -s "${EVD}/${F}_interpro.tsv" ]; then
  log "Existing InterPro result found: ${EVD}/${F}_interpro.tsv"
else
  [ -f "$INTERPROSCAN_SH" ] || { echo "[ERROR] interproscan.sh not found: $INTERPROSCAN_SH"; exit 1; }
  "$INTERPROSCAN_SH" \
    -i "${D}/${F}_candidates.fa" \
    -f tsv \
    -dp \
    -cpu "$CPU" \
    -appl Pfam,ProSiteProfiles,ProSitePatterns,SMART \
    -o "${EVD}/${F}_interpro.tsv"
fi

log "[4/12] Save Pfam hit intervals"
awk -F'\t' -v re="$PF_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" -v AF="$ALI_FROM_COL" -v AT="$ALI_TO_COL" '
BEGIN{OFS="\t"}
{
  gsub(/\r/,"",$0)
  ie=$(IEC)+0
  if(ie<=1e-5 && $2 ~ re){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    s=$(AF)+0; e=$(AT)+0
    if(s>e){t=s;s=e;e=t}
    print id, s, e, ie, $2
  }
}' "$PFAM" | LC_ALL=C sort -k1,1 -k2,2n -k3,3n > "${EVD}/${F}_pfam_hits.tsv"

log "[5/12] Merge intervals and count repeats"
awk '
BEGIN{OFS="\t"}
{
  id=$1; s=$2+0; e=$3+0
  if(id!=cur && cur!=""){
    print cur, seg, min_from, max_to
  }
  if(id!=cur){
    cur=id
    seg=1
    ms=s; me=e
    min_from=s
    max_to=e
  } else {
    if(s <= me+1){
      if(e>me) me=e
    } else {
      seg++
      ms=s; me=e
    }
    if(s<min_from) min_from=s
    if(e>max_to) max_to=e
  }
}
END{
  if(cur!="") print cur, seg, min_from, max_to
}' "${EVD}/${F}_pfam_hits.tsv" > "${D}/${F}_repeat_merged_counts.tsv"

awk '$2==2{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat2.id"
awk '$2==1{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat1.id"
awk '$2>=3{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat3plus.id"

log "repeat=2: $(wc -l < "${D}/${F}_repeat2.id")"
log "repeat=1: $(wc -l < "${D}/${F}_repeat1.id")"
log "repeat>=3: $(wc -l < "${D}/${F}_repeat3plus.id")"

log "[6/12] InterPro classification on repeat=2 set"
: > "${D}/${F}_ipr_strict.id"
: > "${D}/${F}_ipr_support.id"
: > "${D}/${F}_ipr_other.id"

python3 - <<PY
from pathlib import Path

ipr = Path("${EVD}/${F}_interpro.tsv")
repeat2 = Path("${D}/${F}_repeat2.id")
strict_out = Path("${D}/${F}_ipr_strict.id")
support_out = Path("${D}/${F}_ipr_support.id")
other_out = Path("${D}/${F}_ipr_other.id")

target_ids = {x.strip() for x in repeat2.read_text().splitlines() if x.strip()}

strict_db = {"ProSiteProfiles", "ProSitePatterns", "SMART"}
support_db = {"Pfam"}

strict_terms = [
    "myb",
    "r2r3",
    "myb dna-binding",
    "myb-like dna-binding",
    "myb-type hth dna-binding"
]

support_terms = [
    "myb",
    "myb-like dna-binding"
]

strict_ids = set()
support_ids = set()

if ipr.exists() and ipr.stat().st_size > 0:
    with ipr.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 13:
                continue

            pid = cols[0].strip()
            if pid not in target_ids:
                continue

            db = cols[3].strip()
            sig_desc = cols[5].strip().lower() if len(cols) > 5 else ""
            ipr_desc = cols[12].strip().lower() if len(cols) > 12 else ""
            text = sig_desc + " || " + ipr_desc

            if db in strict_db and any(term in text for term in strict_terms):
                strict_ids.add(pid)
                continue

            if db in support_db and any(term in text for term in support_terms):
                support_ids.add(pid)

with strict_out.open("w") as fs, support_out.open("w") as fp, other_out.open("w") as fo:
    for pid in sorted(target_ids):
        if pid in strict_ids:
            fs.write(pid + "\n")
        elif pid in support_ids:
            fp.write(pid + "\n")
        else:
            fo.write(pid + "\n")
PY

log "InterPro strict: $(wc -l < "${D}/${F}_ipr_strict.id")"
log "InterPro support: $(wc -l < "${D}/${F}_ipr_support.id")"
log "InterPro other: $(wc -l < "${D}/${F}_ipr_other.id")"

log "[7/12] Length table + QC bins for repeat=2"
extract_fa_by_id "${D}/${F}_repeat2.id" "$PROTEOME" "${D}/${F}_repeat2.fa"
fa_len_tsv "${D}/${F}_repeat2.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[8/12] BLASTp repeat=2 candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_repeat2.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[9/12] BLAST classification"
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

comm -23 <(LC_ALL=C sort -u "${D}/${F}_repeat2.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_rescue.id" > "${D}/${F}_blast_rescue.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_support.id" > "${D}/${F}_ipr_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_repeat2.id" > "${D}/${F}_repeat2.sorted.id"
LC_ALL=C sort -u "${D}/${F}_repeat1.id" > "${D}/${F}_repeat1.sorted.id"
LC_ALL=C sort -u "${D}/${F}_repeat3plus.id" > "${D}/${F}_repeat3plus.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

log "[10/12] MYB motif/structure gate on repeat=2 set"
python3 - <<PY
from pathlib import Path

proteome_fa = Path("${PROTEOME}")
pfam_hits_tsv = Path("${EVD}/${F}_pfam_hits.tsv")
repeat2_ids = {x.strip() for x in Path("${D}/${F}_repeat2.id").read_text().splitlines() if x.strip()}

min_repeat_len = int("${MIN_REPEAT_LEN}")
max_repeat_gap = int("${MAX_REPEAT_GAP}")
r2_min_w = int("${R2_MIN_W_COUNT}")
r3_min_w = int("${R3_MIN_W_COUNT}")

motif_high_out = Path("${D}/${F}_motif_high_pass.id")
motif_amb_out = Path("${D}/${F}_motif_amb_pass.id")
motif_fail_out = Path("${D}/${F}_motif_fail.id")
motif_detail_out = Path("${D}/${F}_motif_detail.tsv")

def read_fasta(path):
    seqs = {}
    sid = None
    buf = []
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\\n")
            if not line:
                continue
            if line.startswith(">"):
                if sid is not None:
                    seqs[sid] = "".join(buf)
                sid = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if sid is not None:
            seqs[sid] = "".join(buf)
    return seqs

seqs = read_fasta(proteome_fa)

hits = {}
with pfam_hits_tsv.open() as fh:
    for line in fh:
        pid, s, e, ie, acc = line.rstrip("\\n").split("\\t")
        if pid not in repeat2_ids:
            continue
        hits.setdefault(pid, []).append((int(s), int(e), float(ie), acc))

motif_high = set()
motif_amb = set()
motif_fail = set()
rows = []

for pid in sorted(repeat2_ids):
    arr = sorted(hits.get(pid, []), key=lambda x: (x[0], x[1]))
    seq = seqs.get(pid, "")

    if len(arr) != 2 or not seq:
        motif_fail.add(pid)
        rows.append([pid, "NA", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "motif_fail"])
        continue

    (r2s, r2e, _, _), (r3s, r3e, _, _) = arr
    r2 = seq[r2s-1:r2e]
    r3 = seq[r3s-1:r3e]

    r2_len = len(r2)
    r3_len = len(r3)
    gap = r3s - r2e - 1

    r2_w = r2.upper().count("W")
    r3_w = r3.upper().count("W")

    len_ok = (r2_len >= min_repeat_len and r3_len >= min_repeat_len)
    gap_ok = (gap <= max_repeat_gap)
    w_ok = (r2_w >= r2_min_w and r3_w >= r3_min_w)

    # high: classical compact R2R3-MYB with canonical W-rich repeats
    if len_ok and gap_ok and w_ok:
        motif_high.add(pid)
        cls = "motif_high"
    # ambiguous: repeat=2 but repeat compactness / W-pattern is weaker
    elif (
        (r2_len >= min_repeat_len and r3_len >= min_repeat_len and gap <= max_repeat_gap + 20) or
        (r2_w >= max(1, r2_min_w - 1) and r3_w >= r3_min_w)
    ):
        motif_amb.add(pid)
        cls = "motif_amb"
    else:
        motif_fail.add(pid)
        cls = "motif_fail"

    rows.append([
        pid,
        f"{r2s}-{r2e}",
        f"{r3s}-{r3e}",
        str(r2_len),
        str(r3_len),
        str(gap),
        str(r2_w),
        str(r3_w),
        "1" if (len_ok and gap_ok and w_ok) else "0",
        cls
    ])

with motif_high_out.open("w") as fh:
    for x in sorted(motif_high):
        fh.write(x + "\\n")

with motif_amb_out.open("w") as fh:
    for x in sorted(motif_amb):
        fh.write(x + "\\n")

with motif_fail_out.open("w") as fh:
    for x in sorted(motif_fail):
        fh.write(x + "\\n")

with motif_detail_out.open("w") as fh:
    fh.write("protein_id\\tr2_range\\tr3_range\\tr2_len\\tr3_len\\tgap\\tr2_w_count\\tr3_w_count\\tcanonical_high\\tmotif_class\\n")
    for row in rows:
        fh.write("\\t".join(row) + "\\n")
PY

LC_ALL=C sort -u "${D}/${F}_motif_high_pass.id" > "${D}/${F}_motif_high_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_motif_amb_pass.id" > "${D}/${F}_motif_amb_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_motif_fail.id" > "${D}/${F}_motif_fail.sorted.id"

log "motif_high_pass: $(wc -l < "${D}/${F}_motif_high_pass.id")"
log "motif_amb_pass: $(wc -l < "${D}/${F}_motif_amb_pass.id")"
log "motif_fail: $(wc -l < "${D}/${F}_motif_fail.id")"

log "[11/12] Final 3-class decision"

# 高置信：
# repeat=2
# AND InterPro strict
# AND BLAST keep
# AND high_len
# AND motif_high_pass
comm -12 "${D}/${F}_ipr_strict.sorted.id" "${D}/${F}_blast_keep.sorted.id" \
  | comm -12 - "${D}/${F}_high_len.sorted.id" \
  | comm -12 - "${D}/${F}_motif_high_pass.sorted.id" \
  > "${D}/${F}_high_conf.id"

LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"

# 淘汰：
# 1) repeat=1
# 2) repeat>=3
# 3) BLAST 明确特殊/非经典/非MYB
cat "${D}/${F}_repeat1.sorted.id" \
    "${D}/${F}_repeat3plus.sorted.id" \
    "${D}/${F}_blast_reject.sorted.id" \
    "${D}/${F}_blast_rescue.sorted.id" 2>/dev/null \
  | LC_ALL=C sort -u > "${D}/${F}_rejected.id"

LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

# 模糊：
# all candidates - high_conf - rejected
LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
comm -23 "${D}/${F}_candidates.sorted.id" "${D}/${F}_high_conf.sorted.id" \
  | comm -23 - "${D}/${F}_rejected.sorted.id" \
  > "${D}/${F}_ambiguous.id"

log "[12/12] QC"
{
  echo "MYB QC (final 3-class framework; classic R2R3-MYB only + motif gate)"
  echo "Candidates (PF00249): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "repeat=2: $(wc -l < "${D}/${F}_repeat2.id")"
  echo "repeat=1: $(wc -l < "${D}/${F}_repeat1.id")"
  echo "repeat>=3: $(wc -l < "${D}/${F}_repeat3plus.id")"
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
  echo "motif_high_pass: $(wc -l < "${D}/${F}_motif_high_pass.id")"
  echo "motif_amb_pass: $(wc -l < "${D}/${F}_motif_amb_pass.id")"
  echo "motif_fail: $(wc -l < "${D}/${F}_motif_fail.id")"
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
log "  ${D}/${F}_motif_detail.tsv"
