#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="PRR"
CFG="config/PRR.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

PF00072_RE="$(yget "$CFG" pfam.pf00072_re)"
PF06203_RE="$(yget "$CFG" pfam.pf06203_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

HIGH_MIN="$(yget "$CFG" length.high_min 500)"
HIGH_MAX="$(yget "$CFG" length.high_max 850)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 350)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 1000)"

CCT_TAIL_MAX="$(yget "$CFG" structure.cct_tail_max 120)"
RR_MAX_START="$(yget "$CFG" structure.rr_max_start 120)"
ALLOW_SINGLE_DOMAIN_AMBIGUOUS="$(yget "$CFG" structure.allow_single_domain_ambiguous 1)"

BLAST_TASK="$(yget "$CFG" blast.task "$BLAST_TASK_DEFAULT")"
BLAST_EVALUE="$(yget "$CFG" blast.evalue "$BLAST_EVALUE_DEFAULT")"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
RESCUE_RE="$(yget "$CFG" rules.rescue_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"

log "[1/10] Pfam candidates: PF00072 OR PF06203"
awk -F'\t' \
  -v re1="$PF00072_RE" \
  -v re2="$PF06203_RE" \
  -v IEC="$IE_COL" \
  -v PC="$PROT_COL" '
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
log "Candidates (PF00072 or PF06203): $(wc -l < "${D}/${F}_candidates.id")"

log "[2/10] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/10] InterProScan on candidate FASTA (targeted appl only)"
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

log "[4/10] Domain status table (Pfam + structure order)"
python3 - <<PY
from pathlib import Path
import re

pfam = Path("${PFAM}")
fa = Path("${D}/${F}_candidates.fa")
out = Path("${D}/${F}_domain_status.tsv")

pf00072_re = re.compile(r"""${PF00072_RE}""")
pf06203_re = re.compile(r"""${PF06203_RE}""")

ie_col = int("${IE_COL}") - 1
prot_col = int("${PROT_COL}") - 1
ali_from_col = int("${ALI_FROM_COL}") - 1
ali_to_col = int("${ALI_TO_COL}") - 1

cct_tail_max = int("${CCT_TAIL_MAX}")
rr_max_start = int("${RR_MAX_START}")

def read_fasta_lens(path):
    lens = {}
    sid = None
    buf = []
    with path.open() as fh:
        for line in fh:
            line = line.rstrip("\\n")
            if not line:
                continue
            if line.startswith(">"):
                if sid is not None:
                    lens[sid] = len("".join(buf))
                sid = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if sid is not None:
            lens[sid] = len("".join(buf))
    return lens

hits_rr = {}
hits_cct = {}

with pfam.open() as fh:
    for line in fh:
        line = line.rstrip("\\n")
        if not line:
            continue
        c = line.split("\\t")
        need = max(ie_col, prot_col, ali_from_col, ali_to_col)
        if len(c) <= need:
            continue
        try:
            ie = float(c[ie_col])
        except Exception:
            continue
        if ie > 1e-5:
            continue

        pid = c[prot_col].strip()
        acc = c[1].strip()

        try:
            s = int(float(c[ali_from_col]))
            e = int(float(c[ali_to_col]))
        except Exception:
            continue
        if s > e:
            s, e = e, s

        if pf00072_re.search(acc):
            hits_rr.setdefault(pid, []).append((s, e, ie))
        if pf06203_re.search(acc):
            hits_cct.setdefault(pid, []).append((s, e, ie))

lens = read_fasta_lens(fa)

with out.open("w") as w:
    w.write("protein_id\\tprot_len\\thas_rr\\thas_cct\\tclass\\trr_start\\trr_end\\tcct_start\\tcct_end\\trr_before_cct\\tcct_tail_dist\\trr_nterm_ok\\tdual_strict_ok\\n")
    for pid in sorted(lens):
        L = lens[pid]
        rr = sorted(hits_rr.get(pid, []), key=lambda x: (x[0], x[1]))
        cct = sorted(hits_cct.get(pid, []), key=lambda x: (x[0], x[1]))

        has_rr = 1 if rr else 0
        has_cct = 1 if cct else 0

        if has_rr and has_cct:
            cls = "dual_domain"
        elif has_rr:
            cls = "pf00072_only"
        elif has_cct:
            cls = "pf06203_only"
        else:
            cls = "other"

        rr_start = rr[0][0] if rr else 0
        rr_end = rr[0][1] if rr else 0
        cct_start = cct[-1][0] if cct else 0
        cct_end = cct[-1][1] if cct else 0

        rr_before_cct = 1 if (has_rr and has_cct and rr_start < cct_start) else 0
        cct_tail_dist = (L - cct_end) if has_cct else 999999
        rr_nterm_ok = 1 if (has_rr and rr_start <= rr_max_start) else 0

        dual_strict_ok = 1 if (
            has_rr and has_cct and
            rr_before_cct == 1 and
            rr_nterm_ok == 1 and
            cct_tail_dist <= cct_tail_max
        ) else 0

        w.write(
            f"{pid}\\t{L}\\t{has_rr}\\t{has_cct}\\t{cls}\\t{rr_start}\\t{rr_end}\\t{cct_start}\\t{cct_end}\\t{rr_before_cct}\\t{cct_tail_dist}\\t{rr_nterm_ok}\\t{dual_strict_ok}\\n"
        )
PY

awk -F'\t' 'NR>1 && $5=="dual_domain"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_dual_domain.id"
awk -F'\t' 'NR>1 && $5=="pf00072_only"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_pf00072_only.id"
awk -F'\t' 'NR>1 && $5=="pf06203_only"{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_pf06203_only.id"
awk -F'\t' 'NR>1 && $13==1{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_dual_strict.id"

log "Dual_domain: $(wc -l < "${D}/${F}_dual_domain.id")"
log "PF00072_only: $(wc -l < "${D}/${F}_pf00072_only.id")"
log "PF06203_only: $(wc -l < "${D}/${F}_pf06203_only.id")"
log "Dual_strict: $(wc -l < "${D}/${F}_dual_strict.id")"

log "[5/10] InterPro classification"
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

rr_terms = [
    "response regulator",
    "receiver domain",
    "chey-like receiver"
]
cct_terms = [
    "cct",
    "cct motif",
    "constans, constans-like, toc1"
]
prr_terms = [
    "pseudo-response regulator",
    "pseudo response regulator",
    "toc1"
]

rr_ids = set()
cct_ids = set()
prr_like_ids = set()
rr_support_ids = set()
cct_support_ids = set()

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

            if db in strict_db:
                if any(x in text for x in rr_terms):
                    rr_ids.add(pid)
                if any(x in text for x in cct_terms):
                    cct_ids.add(pid)
                if any(x in text for x in prr_terms):
                    prr_like_ids.add(pid)

            if db in support_db:
                if any(x in text for x in rr_terms):
                    rr_support_ids.add(pid)
                if any(x in text for x in cct_terms):
                    cct_support_ids.add(pid)

strict_ids = set()
support_ids = set()

for pid in target_ids:
    if (pid in rr_ids and pid in cct_ids) or (pid in prr_like_ids and pid in cct_ids):
        strict_ids.add(pid)
    elif (pid in rr_support_ids and pid in cct_support_ids) or (pid in rr_ids) or (pid in cct_ids):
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

log "[6/10] Length table + QC bins"
fa_len_tsv "${D}/${F}_candidates.fa" "${EVD}/${F}_len.tsv"
len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[7/10] BLASTp ALL candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK" "$BLAST_EVALUE"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

comm -23 <(LC_ALL=C sort -u "${D}/${F}_candidates.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

log "[8/10] BLAST classification"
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
LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_rescue.id" > "${D}/${F}_blast_rescue.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_support.id" > "${D}/${F}_ipr_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_dual_strict.id" > "${D}/${F}_dual_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_dual_domain.id" > "${D}/${F}_dual_domain.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

log "[9/10] Final 3-class decision"

# high_conf:
#   dual strict structure
#   AND InterPro strict
#   AND BLAST keep
#   AND high length
comm -12 "${D}/${F}_dual_strict.sorted.id" "${D}/${F}_ipr_strict.sorted.id" \
  | comm -12 - "${D}/${F}_blast_keep.sorted.id" \
  | comm -12 - "${D}/${F}_high_len.sorted.id" \
  > "${D}/${F}_high_conf.id"

LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"

# rejected:
#   BLAST explicit non-PRR
cp "${D}/${F}_blast_reject.sorted.id" "${D}/${F}_rejected.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

# ambiguous:
#   everything else retained
comm -23 "${D}/${F}_candidates.sorted.id" "${D}/${F}_high_conf.sorted.id" \
  | comm -23 - "${D}/${F}_rejected.sorted.id" \
  > "${D}/${F}_ambiguous.id"

log "[10/10] QC"
{
  echo "PRR QC (final 3-class framework; targeted InterPro + dual-domain structure)"
  echo "Candidates (PF00072 or PF06203): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "Dual_domain: $(wc -l < "${D}/${F}_dual_domain.id")"
  echo "PF00072_only: $(wc -l < "${D}/${F}_pf00072_only.id")"
  echo "PF06203_only: $(wc -l < "${D}/${F}_pf06203_only.id")"
  echo "Dual_strict: $(wc -l < "${D}/${F}_dual_strict.id")"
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
