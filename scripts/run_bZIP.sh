#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="bZIP"
CFG="config/bZIP.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF00170_RE="$(yget "$CFG" pfam.pf00170_re)"
PF07716_RE="$(yget "$CFG" pfam.pf07716_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

HIGH_MIN="$(yget "$CFG" length.high_min 120)"
HIGH_MAX="$(yget "$CFG" length.high_max 700)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 80)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 900)"

BLAST_TASK="$(yget "$CFG" blast.task $BLAST_TASK_DEFAULT)"
BLAST_EVALUE="$(yget "$CFG" blast.evalue $BLAST_EVALUE_DEFAULT)"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"
NON_HIGHCONF_RE="$(yget "$CFG" rules.non_highconf_top1_re)"

MOTIF_FLANK_LEFT="$(yget "$CFG" motif.flank_left 15)"
MOTIF_FLANK_RIGHT="$(yget "$CFG" motif.flank_right 25)"

log "[1/10] Pfam candidates: PF00170 OR PF07716"
awk -F'\t' -v re1="$PF00170_RE" -v re2="$PF07716_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" '
{
  gsub(/\r/,"",$0)
  ie=$(IEC)+0
  if(ie<=1e-5 && ($2 ~ re1 || $2 ~ re2)){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    print id
  }
}' "$PFAM" | LC_ALL=C sort -u > "${D}/${F}_candidates.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/10] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/10] InterProScan on candidate FASTA (selected appl only)"
if [ -s "${EVD}/${F}_interpro.tsv" ]; then
  log "Existing InterPro result found: ${EVD}/${F}_interpro.tsv"
else
  [ -f "$INTERPROSCAN_SH" ] || { echo "[ERROR] interproscan.sh not found: $INTERPROSCAN_SH"; exit 1; }
  "$INTERPROSCAN_SH" \
    -i "${D}/${F}_candidates.fa" \
    -f tsv \
    -dp \
    -cpu "$CPU" \
    -appl CDD,ProSiteProfiles,ProSitePatterns,SMART,PANTHER \
    -o "${EVD}/${F}_interpro.tsv"
fi

log "[4/10] InterPro classification (strict / support / other)"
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

cand_ids = {x.strip() for x in cand.read_text().splitlines() if x.strip()}

strict_db = {"CDD", "ProSiteProfiles", "ProSitePatterns"}
support_db = {"SMART", "PANTHER"}

strict_terms = [
    "bzip",
    "basic-leucine zipper",
    "basic leucine zipper",
    "g-box binding factor",
    "g-box-binding factor",
    "rf2-like transcription factor"
]

support_terms = [
    "bzip",
    "basic-leucine zipper",
    "basic leucine zipper",
    "g-box binding factor",
    "g-box-binding factor",
    "hy5",
    "abi5",
    "vip1",
    "tga",
    "gbf",
    "abf"
]

strict_ids = set()
support_ids = set()

if ipr.exists() and ipr.stat().st_size > 0:
    with ipr.open() as fh:
        for line in fh:
            line = line.rstrip("\\n")
            if not line or line.startswith("#"):
                continue
            cols = line.split("\\t")
            if len(cols) < 13:
                continue

            pid = cols[0].strip()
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
    for pid in sorted(cand_ids):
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

log "[5/10] Domain status table (QC + motif window source)"
awk -F'\t' \
  -v re1="$PF00170_RE" \
  -v re2="$PF07716_RE" \
  -v IEC="$IE_COL" \
  -v PC="$PROT_COL" \
  -v AFC="$ALI_FROM_COL" \
  -v ATC="$ALI_TO_COL" '
BEGIN{OFS="\t"}
{
  gsub(/\r/,"",$0)
  ie=$(IEC)+0
  if(ie<=1e-5){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)

    s=$(AFC)+0
    e=$(ATC)+0
    if(s>e){ tmp=s; s=e; e=tmp }

    if($2 ~ re1){
      pf00170[id]=1
      if(!(id in min_from) || s<min_from[id]) min_from[id]=s
      if(!(id in max_to) || e>max_to[id]) max_to[id]=e
    }
    if($2 ~ re2){
      pf07716[id]=1
      if(!(id in min_from) || s<min_from[id]) min_from[id]=s
      if(!(id in max_to) || e>max_to[id]) max_to[id]=e
    }
  }
}
END{
  for(id in min_from){
    has1=(id in pf00170 ? 1 : 0)
    has2=(id in pf07716 ? 1 : 0)
    cls="other"
    if(has1 && has2) cls="both"
    else if(has1) cls="pf00170_only"
    else if(has2) cls="pf07716_only"
    print id, has1, has2, cls, min_from[id], max_to[id]
  }
}' "$PFAM" | LC_ALL=C sort -k1,1 > "${D}/${F}_domain_status.tsv"

awk -F'\t' '$4=="both"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_both.id"
awk -F'\t' '$4=="pf00170_only"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_pf00170_only.id"
awk -F'\t' '$4=="pf07716_only"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_pf07716_only.id"

log "both: $(wc -l < "${D}/${F}_both.id")"
log "pf00170_only: $(wc -l < "${D}/${F}_pf00170_only.id")"
log "pf07716_only: $(wc -l < "${D}/${F}_pf07716_only.id")"

log "[6/10] Length table + QC bins"
fa_len_tsv "${D}/${F}_candidates.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[7/10] BLASTp ALL candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[8/10] BLAST classification"
: > "${D}/${F}_blast_keep.id"
: > "${D}/${F}_blast_reject.id"
: > "${D}/${F}_blast_other.id"
: > "${D}/${F}_blast_non_highconf.id"

awk -F'\t' -v KEEP_RE="$KEEP_RE" -v REMOVE_RE="$REMOVE_RE" 'BEGIN{IGNORECASE=1}
{
  q=$1; t=$7
  if(t ~ REMOVE_RE){print q >> "'"${D}/${F}_blast_reject.id"'"; next}
  if(t ~ KEEP_RE){print q >> "'"${D}/${F}_blast_keep.id"'"; next}
  print q >> "'"${D}/${F}_blast_other.id"'"
}' "${EVD}/${F}_blast_top1.tsv"

awk -F'\t' -v NON_HIGHCONF_RE="$NON_HIGHCONF_RE" 'BEGIN{IGNORECASE=1}
{
  q=$1; t=$7
  if(t ~ NON_HIGHCONF_RE) print q
}' "${EVD}/${F}_blast_top1.tsv" | LC_ALL=C sort -u > "${D}/${F}_blast_non_highconf.id"

comm -23 <(LC_ALL=C sort -u "${D}/${F}_candidates.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_non_highconf.id" > "${D}/${F}_blast_non_highconf.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_support.id" > "${D}/${F}_ipr_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_other.id" > "${D}/${F}_ipr_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

log "[9/10] Motif gate on Pfam-defined local domain window"
python3 - <<PY
from pathlib import Path

proteome_fa = Path("${PROTEOME}")
domain_tsv = Path("${D}/${F}_domain_status.tsv")
cand_ids = {x.strip() for x in Path("${D}/${F}_candidates.id").read_text().splitlines() if x.strip()}

flank_left = int("${MOTIF_FLANK_LEFT}")
flank_right = int("${MOTIF_FLANK_RIGHT}")

basic_min_out = Path("${D}/${F}_basic_min_pass.id")
basic_canonical_out = Path("${D}/${F}_basic_canonical_pass.id")
zipper_strict_out = Path("${D}/${F}_zipper_strict_pass.id")
zipper_hydro_out = Path("${D}/${F}_zipper_hydro_pass.id")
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

def has_n_x7_rk(seq):
    seq = seq.upper()
    for i in range(len(seq) - 8):
        if seq[i] == "N" and seq[i+8] in {"R", "K"}:
            return True
    return False

def has_canonical_basic(seq):
    seq = seq.upper()
    for i in range(len(seq) - 15):
        if (
            seq[i] == "R" and
            seq[i+4] == "N" and
            seq[i+12] in {"R", "K"} and
            seq[i+15] == "K"
        ):
            return True
    return False

def has_lx6_lx6_l(seq):
    seq = seq.upper()
    for i in range(len(seq) - 14):
        if seq[i] == "L" and seq[i+7] == "L" and seq[i+14] == "L":
            return True
    return False

def has_hydrophobic_heptad3(seq):
    seq = seq.upper()
    hydro = set("LIVM")
    for i in range(len(seq) - 14):
        if seq[i] in hydro and seq[i+7] in hydro and seq[i+14] in hydro:
            return True
    return False

seqs = read_fasta(proteome_fa)

domain_info = {}
with domain_tsv.open() as fh:
    for line in fh:
        pid, has1, has2, cls, start, end = line.rstrip("\\n").split("\\t")
        s = int(start)
        e = int(end)
        if s > e:
            s, e = e, s
        domain_info[pid] = (cls, s, e)

basic_min = set()
basic_can = set()
zip_strict = set()
zip_hydro = set()
motif_high = set()
motif_amb = set()
motif_fail = set()
rows = []

for pid in sorted(cand_ids):
    seq = seqs.get(pid, "")
    if not seq or pid not in domain_info:
        motif_fail.add(pid)
        rows.append([pid, "NA", "NA", "NA", "NA", "0", "0", "0", "0", "missing_seq_or_domain"])
        continue

    cls, s, e = domain_info[pid]
    l = max(1, s - flank_left)
    r = min(len(seq), e + flank_right)
    win = seq[l-1:r]

    bmin = has_n_x7_rk(win)
    bcan = has_canonical_basic(win)
    zstr = has_lx6_lx6_l(win)
    zhyd = has_hydrophobic_heptad3(win)

    if bmin:
        basic_min.add(pid)
    if bcan:
        basic_can.add(pid)
    if zstr:
        zip_strict.add(pid)
    if zhyd:
        zip_hydro.add(pid)

    # high: stricter canonical bZIP domain
    # require canonical basic region + strict leucine zipper
    if bcan and zstr:
        motif_high.add(pid)
        label = "motif_high"
    # ambiguous:
    #   1) basic_min + strict zipper  -> zipper looks good but basic region not fully canonical
    #   2) basic_min + hydrophobic zipper -> weaker zipper support
    #   3) canonical basic + hydrophobic zipper -> basic strong but zipper weaker
    elif (bmin and zstr) or (bmin and zhyd) or (bcan and zhyd):
        motif_amb.add(pid)
        label = "motif_amb"
    else:
        motif_fail.add(pid)
        label = "motif_fail"

    rows.append([
        pid, cls, str(s), str(e), f"{l}-{r}",
        "1" if bmin else "0",
        "1" if bcan else "0",
        "1" if zstr else "0",
        "1" if zhyd else "0",
        label
    ])

def write_ids(path, s):
    with path.open("w") as fh:
        for x in sorted(s):
            fh.write(x + "\\n")

write_ids(basic_min_out, basic_min)
write_ids(basic_canonical_out, basic_can)
write_ids(zipper_strict_out, zip_strict)
write_ids(zipper_hydro_out, zip_hydro)
write_ids(motif_high_out, motif_high)
write_ids(motif_amb_out, motif_amb)
write_ids(motif_fail_out, motif_fail)

with motif_detail_out.open("w") as fh:
    fh.write("protein_id\\tdomain_class\\tdomain_start\\tdomain_end\\twindow\\tbasic_min_pass\\tbasic_canonical_pass\\tzipper_strict_pass\\tzipper_hydro_pass\\tmotif_class\\n")
    for row in rows:
        fh.write("\\t".join(row) + "\\n")
PY

LC_ALL=C sort -u "${D}/${F}_basic_min_pass.id" > "${D}/${F}_basic_min_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_basic_canonical_pass.id" > "${D}/${F}_basic_canonical_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_zipper_strict_pass.id" > "${D}/${F}_zipper_strict_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_zipper_hydro_pass.id" > "${D}/${F}_zipper_hydro_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_motif_high_pass.id" > "${D}/${F}_motif_high_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_motif_amb_pass.id" > "${D}/${F}_motif_amb_pass.sorted.id"
LC_ALL=C sort -u "${D}/${F}_motif_fail.id" > "${D}/${F}_motif_fail.sorted.id"

log "basic_min_pass (N-x7-[RK]): $(wc -l < "${D}/${F}_basic_min_pass.id")"
log "basic_canonical_pass (R-x3-N-x7-[RK]-x2-K): $(wc -l < "${D}/${F}_basic_canonical_pass.id")"
log "zipper_strict_pass (L-x6-L-x6-L): $(wc -l < "${D}/${F}_zipper_strict_pass.id")"
log "zipper_hydro_pass ([LIVM]-x6-[LIVM]-x6-[LIVM]): $(wc -l < "${D}/${F}_zipper_hydro_pass.id")"
log "motif_high_pass: $(wc -l < "${D}/${F}_motif_high_pass.id")"
log "motif_amb_pass: $(wc -l < "${D}/${F}_motif_amb_pass.id")"
log "motif_fail: $(wc -l < "${D}/${F}_motif_fail.id")"

log "[10/10] Final 3-class decision"

# high_conf:
#   must be in Pfam candidates
#   AND InterPro strict
#   AND BLAST keep
#   AND high_len
#   AND not fragment/partial
#   AND motif_high_pass (basic N-x7-[RK] + strict L-x6-L-x6-L zipper)
comm -12 "${D}/${F}_ipr_strict.sorted.id" "${D}/${F}_blast_keep.sorted.id" \
  | comm -12 - "${D}/${F}_high_len.sorted.id" \
  | comm -23 - "${D}/${F}_blast_non_highconf.sorted.id" \
  | comm -12 - "${D}/${F}_motif_high_pass.sorted.id" \
  > "${D}/${F}_high_conf.id"

LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"

# rejected:
#   BLAST explicit reject
cp "${D}/${F}_blast_reject.sorted.id" "${D}/${F}_rejected.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

# ambiguous:
#   candidates - high_conf - rejected
comm -23 "${D}/${F}_candidates.sorted.id" "${D}/${F}_high_conf.sorted.id" \
  | comm -23 - "${D}/${F}_rejected.sorted.id" \
  > "${D}/${F}_ambiguous.id"

log "[final] QC"
{
  echo "bZIP QC (final 3-class framework + motif gate)"
  echo "Candidates (PF00170 or PF07716): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "InterPro strict: $(wc -l < "${D}/${F}_ipr_strict.id")"
  echo "InterPro support: $(wc -l < "${D}/${F}_ipr_support.id")"
  echo "InterPro other: $(wc -l < "${D}/${F}_ipr_other.id")"
  echo "both: $(wc -l < "${D}/${F}_both.id")"
  echo "pf00170_only: $(wc -l < "${D}/${F}_pf00170_only.id")"
  echo "pf07716_only: $(wc -l < "${D}/${F}_pf07716_only.id")"
  echo "High_len (${HIGH_MIN}-${HIGH_MAX}): $(wc -l < "${D}/${F}_high_len.id")"
  echo "Rescue_len (${RESCUE_MIN}-${RESCUE_MAX}): $(wc -l < "${D}/${F}_rescue_len.id")"
  echo "BLAST keep: $(wc -l < "${D}/${F}_blast_keep.id")"
  echo "BLAST reject: $(wc -l < "${D}/${F}_blast_reject.id")"
  echo "BLAST other: $(wc -l < "${D}/${F}_blast_other.id")"
  echo "BLAST non_highconf(fragment/partial): $(wc -l < "${D}/${F}_blast_non_highconf.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
  echo "basic_min_pass (N-x7-[RK]): $(wc -l < "${D}/${F}_basic_min_pass.id")"
  echo "basic_canonical_pass (R-x3-N-x7-[RK]-x2-K): $(wc -l < "${D}/${F}_basic_canonical_pass.id")"
  echo "zipper_strict_pass (L-x6-L-x6-L): $(wc -l < "${D}/${F}_zipper_strict_pass.id")"
  echo "zipper_hydro_pass ([LIVM]-x6-[LIVM]-x6-[LIVM]): $(wc -l < "${D}/${F}_zipper_hydro_pass.id")"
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
