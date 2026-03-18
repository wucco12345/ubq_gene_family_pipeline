#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="NAC"
CFG="config/NAC.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
INTERPROSCAN_SH="${INTERPROSCAN_SH:-/home/wuchongyang/apps/interproscan-5.77-108.0/interproscan.sh}"
CPU="${CPU:-8}"

mkdir -p "$D" "$EVD"

DOMAIN_RE="$(yget "$CFG" pfam.domain_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

HIGH_MIN="$(yget "$CFG" length.high_min 180)"
HIGH_MAX="$(yget "$CFG" length.high_max 450)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 140)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 600)"

BLAST_TASK="$(yget "$CFG" blast.task "$BLAST_TASK_DEFAULT")"
BLAST_EVALUE="$(yget "$CFG" blast.evalue "$BLAST_EVALUE_DEFAULT")"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
RESCUE_RE="$(yget "$CFG" rules.rescue_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"

STRICT_MAX_START="$(yget "$CFG" domain.strict_max_start 80)"
STRICT_MAX_END="$(yget "$CFG" domain.strict_max_end 200)"
STRICT_MIN_SPAN="$(yget "$CFG" domain.strict_min_span 100)"

RELAXED_MAX_START="$(yget "$CFG" domain.relaxed_max_start 150)"
RELAXED_MAX_END="$(yget "$CFG" domain.relaxed_max_end 250)"
RELAXED_MIN_SPAN="$(yget "$CFG" domain.relaxed_min_span 80)"

MAX_HIT_N="$(yget "$CFG" domain.max_hit_n 1)"
ALLOW_RELAXED_HIT_N="$(yget "$CFG" domain.allow_relaxed_hit_n 1)"

log "[1/10] Pfam candidates: PF02365"
awk -F'\t' -v re="$DOMAIN_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" '
{
  gsub(/\r/,"",$0)
  ie=$(IEC)+0
  if (ie<=1e-5 && $2 ~ re) {
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    print id
  }
}' "$PFAM" | LC_ALL=C sort -u > "${D}/${F}_candidates.id"
log "Candidates (PF02365): $(wc -l < "${D}/${F}_candidates.id")"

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
    -appl Pfam,ProSiteProfiles,ProSitePatterns,SMART,SUPERFAMILY,PANTHER,Gene3D,FunFam \
    -o "${EVD}/${F}_interpro.tsv"
fi

log "[4/10] Domain status table"
python3 - <<PY
from pathlib import Path
import re

pfam = Path("${PFAM}")
fa = Path("${D}/${F}_candidates.fa")
out = Path("${D}/${F}_domain_status.tsv")

domain_re = r"""${DOMAIN_RE}"""
ie_col = int("${IE_COL}") - 1
prot_col = int("${PROT_COL}") - 1
ali_from_col = int("${ALI_FROM_COL}") - 1
ali_to_col = int("${ALI_TO_COL}") - 1

strict_max_start = int("${STRICT_MAX_START}")
strict_max_end = int("${STRICT_MAX_END}")
strict_min_span = int("${STRICT_MIN_SPAN}")

relaxed_max_start = int("${RELAXED_MAX_START}")
relaxed_max_end = int("${RELAXED_MAX_END}")
relaxed_min_span = int("${RELAXED_MIN_SPAN}")

max_hit_n = int("${MAX_HIT_N}")
allow_relaxed_hit_n = int("${ALLOW_RELAXED_HIT_N}")

domain_pat = re.compile(domain_re)

hits = {}
with pfam.open() as fh:
    for line in fh:
        line = line.rstrip("\\n")
        if not line:
            continue
        parts = line.split("\\t")
        need = max(1, ie_col, prot_col, ali_from_col, ali_to_col)
        if len(parts) <= need:
            continue

        hmm = parts[1].strip()
        if not domain_pat.search(hmm):
            continue

        try:
            ie = float(parts[ie_col])
        except Exception:
            continue
        if ie > 1e-5:
            continue

        pid = parts[prot_col].strip()
        try:
            a = int(float(parts[ali_from_col]))
            b = int(float(parts[ali_to_col]))
        except Exception:
            continue

        ali_from = min(a, b)
        ali_to = max(a, b)
        hits.setdefault(pid, []).append((ali_from, ali_to))

lens = {}
seq_id = None
seq = []
with fa.open() as fh:
    for line in fh:
        line = line.rstrip("\\n")
        if line.startswith(">"):
            if seq_id is not None:
                lens[seq_id] = len("".join(seq))
            seq_id = line[1:].split()[0]
            seq = []
        else:
            seq.append(line.strip())
    if seq_id is not None:
        lens[seq_id] = len("".join(seq))

with out.open("w") as w:
    w.write("protein_id\\tprot_len\\thit_n\\tmin_from\\tfirst_to\\tmax_to\\tfirst_span\\tstrict_pass\\trelaxed_pass\\n")

    for pid in sorted(lens):
        arr = sorted(hits.get(pid, []), key=lambda x: (x[0], x[1]))
        L = lens.get(pid, 0)

        if not arr:
            w.write(f"{pid}\\t{L}\\t0\\t0\\t0\\t0\\t0\\t0\\t0\\n")
            continue

        hit_n = len(arr)
        min_from = min(x[0] for x in arr)
        first_from, first_to = arr[0]
        max_to = max(x[1] for x in arr)
        first_span = first_to - first_from + 1

        strict_pass = 0
        relaxed_pass = 0

        if (
            hit_n <= max_hit_n
            and min_from <= strict_max_start
            and first_to <= strict_max_end
            and first_span >= strict_min_span
        ):
            strict_pass = 1

        if (
            hit_n <= allow_relaxed_hit_n
            and min_from <= relaxed_max_start
            and first_to <= relaxed_max_end
            and first_span >= relaxed_min_span
        ):
            relaxed_pass = 1

        w.write(
            f"{pid}\\t{L}\\t{hit_n}\\t{min_from}\\t{first_to}\\t{max_to}\\t{first_span}\\t{strict_pass}\\t{relaxed_pass}\\n"
        )
PY

awk -F'\t' 'NR>1 && $8==1{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_domain_strict.id"
awk -F'\t' 'NR>1 && $9==1{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_domain_relaxed.id"

log "Domain_strict: $(wc -l < "${D}/${F}_domain_strict.id")"
log "Domain_relaxed: $(wc -l < "${D}/${F}_domain_relaxed.id")"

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

strict_db = {"ProSiteProfiles", "ProSitePatterns", "SMART"}
support_db = {"Pfam", "SUPERFAMILY", "PANTHER", "FunFam", "Gene3D"}

strict_terms = ["nac", "nam", "nac domain", "nam domain"]
support_terms = ["nac", "nam"]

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
awk -F'\t' -v min="$HIGH_MIN" -v max="$HIGH_MAX" 'NR>1 && $2>=min && $2<=max{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_high_len.id"
awk -F'\t' -v min="$RESCUE_MIN" -v max="$RESCUE_MAX" 'NR>1 && $2>=min && $2<=max{print $1}' "${D}/${F}_domain_status.tsv" | LC_ALL=C sort -u > "${D}/${F}_rescue_len.id"

log "[7/10] BLASTp ALL candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_candidates.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" "$BLAST_TASK"
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[8/10] BLAST classification"
: > "${D}/${F}_blast_keep.id"
: > "${D}/${F}_blast_rescue.id"
: > "${D}/${F}_blast_reject.id"
: > "${D}/${F}_blast_other.id"

awk -F'\t' \
  -v KEEP_RE="$KEEP_RE" \
  -v RESCUE_RE="$RESCUE_RE" \
  -v REMOVE_RE="$REMOVE_RE" \
  -v KEEP_OUT="${D}/${F}_blast_keep.id" \
  -v RESCUE_OUT="${D}/${F}_blast_rescue.id" \
  -v REJECT_OUT="${D}/${F}_blast_reject.id" \
  -v OTHER_OUT="${D}/${F}_blast_other.id" \
'BEGIN{IGNORECASE=1}
{
  q=$1
  t=$7

  if (REMOVE_RE != "" && t ~ REMOVE_RE) { print q >> REJECT_OUT; next }
  if (RESCUE_RE != "" && t ~ RESCUE_RE) { print q >> RESCUE_OUT; next }
  if (KEEP_RE   != "" && t ~ KEEP_RE)   { print q >> KEEP_OUT;   next }

  print q >> OTHER_OUT
}' "${EVD}/${F}_blast_top1.tsv"

comm -23 <(LC_ALL=C sort -u "${D}/${F}_candidates.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_top1.id" > "${D}/${F}_top1.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_rescue.id" > "${D}/${F}_blast_rescue.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_domain_strict.id" > "${D}/${F}_domain_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_domain_relaxed.id" > "${D}/${F}_domain_relaxed.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

log "[9/10] Final 3-class decision"

comm -12 "${D}/${F}_ipr_strict.sorted.id" "${D}/${F}_blast_keep.sorted.id" \
  | comm -12 - "${D}/${F}_domain_strict.sorted.id" \
  | comm -12 - "${D}/${F}_high_len.sorted.id" \
  > "${D}/${F}_high_conf_strict_path.id"

LC_ALL=C sort -u "${D}/${F}_high_conf_strict_path.id" > "${D}/${F}_high_conf_strict_path.sorted.id"

cat "${D}/${F}_blast_keep.sorted.id" "${D}/${F}_blast_rescue.sorted.id" \
  | LC_ALL=C sort -u > "${D}/${F}_blast_keep_or_rescue.sorted.id"

comm -12 "${D}/${F}_ipr_strict.sorted.id" "${D}/${F}_blast_keep_or_rescue.sorted.id" \
  | comm -12 - "${D}/${F}_domain_relaxed.sorted.id" \
  | comm -12 - "${D}/${F}_rescue_len.sorted.id" \
  > "${D}/${F}_high_conf_relaxed_path.id"

LC_ALL=C sort -u "${D}/${F}_high_conf_relaxed_path.id" > "${D}/${F}_high_conf_relaxed_path.sorted.id"

cp "${D}/${F}_high_conf_strict_path.sorted.id" "${D}/${F}_high_conf.id"
LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"

cp "${D}/${F}_blast_reject.sorted.id" "${D}/${F}_rejected.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

comm -23 "${D}/${F}_candidates.sorted.id" "${D}/${F}_high_conf.sorted.id" \
  | comm -23 - "${D}/${F}_rejected.sorted.id" \
  > "${D}/${F}_ambiguous.id"

log "[10/10] QC"
{
  echo "NAC QC (final 3-class framework; targeted InterPro + NAC structural rules)"
  echo "Candidates (PF02365): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "Domain_strict: $(wc -l < "${D}/${F}_domain_strict.id")"
  echo "Domain_relaxed: $(wc -l < "${D}/${F}_domain_relaxed.id")"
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
  echo "High_conf.strict_path: $(wc -l < "${D}/${F}_high_conf_strict_path.id")"
  echo "High_conf.relaxed_path: $(wc -l < "${D}/${F}_high_conf_relaxed_path.id")"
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
