#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh
source scripts/lib/yaml.sh

F="MYB_like_circadian_core"
CFG="config/${F}.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
PFAM="results/pfam.tsv"
DB="db/uniprot/sprot"
SEEDS="$(yget "$CFG" seeds.fasta)"

mkdir -p "$D" "$EVD"

PF_RE="$(yget "$CFG" pfam.pf_re)"
IE_COL="$(yget "$CFG" pfam.ie_col 9)"
PROT_COL="$(yget "$CFG" pfam.protein_col 3)"
ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"

HIGH_MIN="$(yget "$CFG" length.high_min 180)"
HIGH_MAX="$(yget "$CFG" length.high_max 800)"
RESCUE_MIN="$(yget "$CFG" length.rescue_min 120)"
RESCUE_MAX="$(yget "$CFG" length.rescue_max 1000)"

BLAST_EVALUE="$(yget "$CFG" blast.evalue 1e-10)"
IDENTITY_MIN="$(yget "$CFG" blast.identity_min 30)"
COVERAGE_MIN="$(yget "$CFG" blast.coverage_min 0.50)"

CORE_RE="$(yget "$CFG" seeds.core_re)"
LHY_LIKE_RE="$(yget "$CFG" subgroups.lhy_like_re '(CCA1|LHY)')"
RVE_LIKE_RE="$(yget "$CFG" subgroups.rve_like_re '(RVE[1-8]|REVEILLE|PCL1|LCL)')"

LHY_HIGH_MIN="$(yget "$CFG" subgroups.lhy_high_min 550)"
LHY_HIGH_MAX="$(yget "$CFG" subgroups.lhy_high_max 900)"
RVE_HIGH_MIN="$(yget "$CFG" subgroups.rve_high_min 200)"
RVE_HIGH_MAX="$(yget "$CFG" subgroups.rve_high_max 550)"

KEEP_RE="$(yget "$CFG" rules.keep_top1_re)"
RESCUE_RE="$(yget "$CFG" rules.rescue_top1_re)"
REMOVE_RE="$(yget "$CFG" rules.remove_top1_re)"

test -s "$SEEDS" || { echo "[ERROR] missing seeds fasta: $SEEDS"; exit 1; }

log "[1/11] Pfam candidates: PF00249 (iE<=1e-5)"
pfam_pick_ids "$PFAM" "$PF_RE" "$IE_COL" "$PROT_COL" "${D}/${F}_candidates.id"
cp "${D}/${F}_candidates.id" "${D}/${F}_candidates.raw.id"
log "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

log "[2/11] Extract candidate FASTA"
extract_fa_by_id "${D}/${F}_candidates.id" "$PROTEOME" "${D}/${F}_candidates.fa"
log "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

log "[3/11] Save PFam hit intervals"
awk -F'\t' -v re="$PF_RE" -v IEC="$IE_COL" -v PC="$PROT_COL" -v AF="$ALI_FROM_COL" -v AT="$ALI_TO_COL" '
BEGIN{OFS="\t"}
{
  gsub(/\r/,"",$0)
}
($2 ~ re){
  ie=$(IEC)+0
  if(ie<=1e-5){
    id=$(PC)
    gsub(/\r/,"",id)
    sub(/[ \t]+$/,"",id)
    s=$(AF)+0
    e=$(AT)+0
    if(s>e){tmp=s;s=e;e=tmp}
    print id, s, e, ie, $2
  }
}' "$PFAM" | LC_ALL=C sort -k1,1 -k2,2n > "${EVD}/${F}_pfam_hits.tsv"

log "[4/11] Merge intervals and count repeats"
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

awk '$2==1{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat1.id"
awk '$2==2{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat2.id"
awk '$2>=3{print $1}' "${D}/${F}_repeat_merged_counts.tsv" | LC_ALL=C sort -u > "${D}/${F}_repeat3plus.id"

log "repeat=1: $(wc -l < "${D}/${F}_repeat1.id")"
log "repeat=2: $(wc -l < "${D}/${F}_repeat2.id")"
log "repeat>=3: $(wc -l < "${D}/${F}_repeat3plus.id")"

log "[5/11] Keep only repeat=1 for circadian-core MYB-like"
extract_fa_by_id "${D}/${F}_repeat1.id" "$PROTEOME" "${D}/${F}_repeat1.fa"
fa_len_tsv "${D}/${F}_repeat1.fa" "${EVD}/${F}_len.tsv"

len_filter_ids "${EVD}/${F}_len.tsv" "$HIGH_MIN" "$HIGH_MAX" "${D}/${F}_high_len.id"
len_filter_ids "${EVD}/${F}_len.tsv" "$RESCUE_MIN" "$RESCUE_MAX" "${D}/${F}_rescue_len.id"

log "[6/11] InterPro classification on repeat=1 pool"
python3 - <<PY
from pathlib import Path
import re

F = "${F}"
D = Path("${D}")
EVD = Path("${EVD}")
repeat1 = D / f"{F}_repeat1.id"

strict_out = D / f"{F}_ipr_strict.id"
support_out = D / f"{F}_ipr_support.id"
other_out = D / f"{F}_ipr_other.id"

target_ids = {x.strip() for x in repeat1.read_text().splitlines() if x.strip()}

strict_terms = ["circadian", "cca1", "lhy", "reveille", "rve", "clock", "lcl", "late elongated hypocotyl"]
support_terms = ["myb", "myb-like", "myb-related", "shaqkyf", "cca1-like"]
strict_db = {"ProSiteProfiles", "ProSitePatterns", "SMART"}
support_db = {"Pfam", "SUPERFAMILY", "PANTHER", "Gene3D", "FunFam"}

ipr = EVD / f"{F}_interpro.tsv"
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

            if (db in strict_db and any(t in text for t in strict_terms)) or any(t in text for t in strict_terms):
                strict_ids.add(pid)
                continue
            if (db in support_db and any(t in text for t in support_terms)) or any(t in text for t in support_terms):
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

log "[7/11] BLASTp repeat=1 candidates vs Swiss-Prot (top5 -> top1)"
blast_top5 "${D}/${F}_repeat1.fa" "$DB" "${EVD}/${F}_vs_sprot.tsv" "$THREADS_DEFAULT" blastp
blast_top1_from_top5 "${EVD}/${F}_vs_sprot.tsv" "${EVD}/${F}_blast_top1.tsv" "${D}/${F}_top1.id"

log "[8/11] BLAST classification"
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
  if (KEEP_RE   != "" && t ~ KEEP_RE)   { print q >> KEEP_OUT;   next }
  if (RESCUE_RE != "" && t ~ RESCUE_RE) { print q >> RESCUE_OUT; next }

  print q >> OTHER_OUT
}' "${EVD}/${F}_blast_top1.tsv"

comm -23 <(LC_ALL=C sort -u "${D}/${F}_repeat1.id") <(LC_ALL=C sort -u "${D}/${F}_top1.id") > "${D}/${F}_nohit.id"

log "BLAST keep: $(wc -l < "${D}/${F}_blast_keep.id")"
log "BLAST rescue: $(wc -l < "${D}/${F}_blast_rescue.id")"
log "BLAST reject: $(wc -l < "${D}/${F}_blast_reject.id")"
log "BLAST other: $(wc -l < "${D}/${F}_blast_other.id")"
log "NoHit: $(wc -l < "${D}/${F}_nohit.id")"

log "[9/11] Directed BLAST: seeds vs repeat=1 subset"
blastp \
  -query "$SEEDS" \
  -subject "${D}/${F}_repeat1.fa" \
  -evalue "$BLAST_EVALUE" \
  -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen' \
  > "${EVD}/${F}_seed_vs_repeat1.tsv"

log "[10/11] Best-hit per subject + subgroup-aware decision"
python3 - <<PY
from pathlib import Path
from collections import defaultdict
import re

F = "${F}"
D = Path("${D}")
EVD = Path("${EVD}")

inp = EVD / f"{F}_seed_vs_repeat1.tsv"
out = D / f"{F}_best_hits.tsv"

IDENTITY_MIN = float("${IDENTITY_MIN}")
COVERAGE_MIN = float("${COVERAGE_MIN}")

CORE_RE = re.compile(r"""${CORE_RE}""", re.I)
LHY_RE = re.compile(r"""${LHY_LIKE_RE}""", re.I)
RVE_RE = re.compile(r"""${RVE_LIKE_RE}""", re.I)

LHY_HIGH_MIN = int("${LHY_HIGH_MIN}")
LHY_HIGH_MAX = int("${LHY_HIGH_MAX}")
RVE_HIGH_MIN = int("${RVE_HIGH_MIN}")
RVE_HIGH_MAX = int("${RVE_HIGH_MAX}")

def merge_intervals(intervals):
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for s, e in intervals[1:]:
        if s <= merged[-1][1] + 1:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged

def merged_len(intervals):
    return sum(e - s + 1 for s, e in merge_intervals(intervals))

groups = defaultdict(lambda: {
    "q_intervals": [],
    "s_intervals": [],
    "best_evalue": None,
    "best_bitscore": None,
    "best_pident": None,
    "qlen": None,
    "slen": None,
})

if inp.exists() and inp.stat().st_size > 0:
    with inp.open() as fh:
        for line in fh:
            line = line.rstrip("\\n")
            if not line:
                continue
            qseqid, sseqid, pident, length, mismatch, gapopen, qstart, qend, sstart, send, evalue, bitscore, qlen, slen = line.split("\\t")
            pident = float(pident)
            qstart, qend = sorted((int(qstart), int(qend)))
            sstart, send = sorted((int(sstart), int(send)))
            evalue = float(evalue)
            bitscore = float(bitscore)
            qlen = int(qlen)
            slen = int(slen)

            g = groups[(sseqid, qseqid)]
            g["q_intervals"].append((qstart, qend))
            g["s_intervals"].append((sstart, send))
            g["qlen"] = qlen
            g["slen"] = slen

            if g["best_evalue"] is None or evalue < g["best_evalue"] or (evalue == g["best_evalue"] and bitscore > g["best_bitscore"]):
                g["best_evalue"] = evalue
                g["best_bitscore"] = bitscore
                g["best_pident"] = pident

rows = []
for (subject_id, seed_id), g in groups.items():
    qcov = merged_len(g["q_intervals"]) / g["qlen"] if g["qlen"] else 0.0
    scov = merged_len(g["s_intervals"]) / g["slen"] if g["slen"] else 0.0
    rows.append({
        "subject_id": subject_id,
        "best_seed": seed_id,
        "pident": g["best_pident"],
        "align_len_merged_query": merged_len(g["q_intervals"]),
        "align_len_merged_subject": merged_len(g["s_intervals"]),
        "query_coverage": qcov,
        "subject_coverage": scov,
        "evalue": g["best_evalue"],
        "bitscore": g["best_bitscore"],
        "qlen": g["qlen"],
        "slen": g["slen"],
    })

best_by_subject = {}
for r in rows:
    sid = r["subject_id"]
    cur = best_by_subject.get(sid)
    if cur is None:
        best_by_subject[sid] = r
    else:
        better = (
            (r["bitscore"] > cur["bitscore"]) or
            (r["bitscore"] == cur["bitscore"] and r["evalue"] < cur["evalue"]) or
            (r["bitscore"] == cur["bitscore"] and r["evalue"] == cur["evalue"] and r["query_coverage"] > cur["query_coverage"])
        )
        if better:
            best_by_subject[sid] = r

with out.open("w") as fo:
    fo.write("\t".join([
        "subject_id","best_seed","pident",
        "align_len_merged_query","align_len_merged_subject",
        "query_coverage","subject_coverage",
        "evalue","bitscore","qlen","slen","seed_class"
    ]) + "\n")

    for sid in sorted(best_by_subject):
        r = best_by_subject[sid]
        ident = r["pident"]
        qcov = r["query_coverage"]
        scov = r["subject_coverage"]
        slen = r["slen"]
        seed = r["best_seed"]

        if not CORE_RE.search(seed):
            seed_class = "other"
        elif ident < IDENTITY_MIN or qcov < COVERAGE_MIN or scov < COVERAGE_MIN:
            seed_class = "other"
        elif LHY_RE.search(seed):
            if LHY_HIGH_MIN <= slen <= LHY_HIGH_MAX:
                seed_class = "strict"
            else:
                seed_class = "support"
        elif RVE_RE.search(seed):
            if RVE_HIGH_MIN <= slen <= RVE_HIGH_MAX:
                seed_class = "strict"
            else:
                seed_class = "support"
        else:
            seed_class = "support"

        fo.write(
            f"{r['subject_id']}\t{r['best_seed']}\t{r['pident']:.3f}\t"
            f"{r['align_len_merged_query']}\t{r['align_len_merged_subject']}\t"
            f"{r['query_coverage']:.3f}\t{r['subject_coverage']:.3f}\t"
            f"{r['evalue']:.3e}\t{r['bitscore']:.1f}\t{r['qlen']}\t{r['slen']}\t{seed_class}\n"
        )
PY

awk -F'\t' 'NR>1 && $12=="strict"{print $1}'  "${D}/${F}_best_hits.tsv" | LC_ALL=C sort -u > "${D}/${F}_seed_strict.id"
awk -F'\t' 'NR>1 && $12=="support"{print $1}' "${D}/${F}_best_hits.tsv" | LC_ALL=C sort -u > "${D}/${F}_seed_support.id"

log "Seed strict: $(wc -l < "${D}/${F}_seed_strict.id")"
log "Seed support: $(wc -l < "${D}/${F}_seed_support.id")"

log "[11/11] Final 3-class decision"
LC_ALL=C sort -u "${D}/${F}_repeat1.id" > "${D}/${F}_repeat1.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_strict.id" > "${D}/${F}_ipr_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ipr_support.id" > "${D}/${F}_ipr_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_len.id" > "${D}/${F}_high_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rescue_len.id" > "${D}/${F}_rescue_len.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_keep.id" > "${D}/${F}_blast_keep.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_rescue.id" > "${D}/${F}_blast_rescue.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_reject.id" > "${D}/${F}_blast_reject.sorted.id"
LC_ALL=C sort -u "${D}/${F}_blast_other.id" > "${D}/${F}_blast_other.sorted.id"
LC_ALL=C sort -u "${D}/${F}_seed_strict.id" > "${D}/${F}_seed_strict.sorted.id"
LC_ALL=C sort -u "${D}/${F}_seed_support.id" > "${D}/${F}_seed_support.sorted.id"
LC_ALL=C sort -u "${D}/${F}_nohit.id" > "${D}/${F}_nohit.sorted.id"

# High_conf = repeat1 ∩ blast_keep ∩ seed_strict
comm -12 "${D}/${F}_repeat1.sorted.id" "${D}/${F}_blast_keep.sorted.id" \
  | comm -12 - "${D}/${F}_seed_strict.sorted.id" \
  > "${D}/${F}_high_conf.id"

# Rejected = blast_reject + repeat!=1 + nohit
cat "${D}/${F}_blast_reject.sorted.id" "${D}/${F}_nohit.sorted.id" "${D}/${F}_repeat2.id" "${D}/${F}_repeat3plus.id" \
  | LC_ALL=C sort -u > "${D}/${F}_rejected.id"

# Ambiguous = all candidates - high_conf - rejected
cat "${D}/${F}_high_conf.id" "${D}/${F}_rejected.id" | LC_ALL=C sort -u > "${D}/${F}_known.id"
comm -23 <(LC_ALL=C sort -u "${D}/${F}_candidates.id") "${D}/${F}_known.id" > "${D}/${F}_ambiguous.id"

extract_fa_by_id "${D}/${F}_high_conf.id" "$PROTEOME" "${D}/${F}_high_conf.fa" || true
extract_fa_by_id "${D}/${F}_ambiguous.id" "$PROTEOME" "${D}/${F}_ambiguous.fa" || true
extract_fa_by_id "${D}/${F}_rejected.id" "$PROTEOME" "${D}/${F}_rejected.fa" || true

{
  echo "MYB_like_circadian_core QC (final 3-class framework; CCA1/LHY/RVE target clade)"
  echo "Candidates (PF00249): $(wc -l < "${D}/${F}_candidates.id")"
  echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"
  echo "repeat=1: $(wc -l < "${D}/${F}_repeat1.id")"
  echo "repeat=2: $(wc -l < "${D}/${F}_repeat2.id")"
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
  echo "Seed strict: $(wc -l < "${D}/${F}_seed_strict.id")"
  echo "Seed support: $(wc -l < "${D}/${F}_seed_support.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.id")"
  echo "High_conf: $(wc -l < "${D}/${F}_high_conf.id")"
  echo "Ambiguous: $(wc -l < "${D}/${F}_ambiguous.id")"
  echo "Rejected: $(wc -l < "${D}/${F}_rejected.id")"
} > "${D}/${F}_qc.txt"

echo "[DONE] outputs in ${D}"
