#!/usr/bin/env bash
set -euo pipefail

source scripts/lib/yaml.sh

F="bHLH"
CFG="config/${F}.yml"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.clean.fa"
PFAM="results/pfam.tsv"

mkdir -p "$D" "$EVD"

PF_ACC="$(yget "$CFG" pfam.pf_acc PF00010)"
PF_EVALUE_MAX="$(yget "$CFG" pfam.evalue_max 1e-5)"
PF_PROTEIN_COL="$(yget "$CFG" pfam.protein_col 3)"
PF_ACC_COL="$(yget "$CFG" pfam.acc_col 2)"
PF_ALI_FROM_COL="$(yget "$CFG" pfam.ali_from_col 12)"
PF_ALI_TO_COL="$(yget "$CFG" pfam.ali_to_col 13)"
PF_IE_COL="$(yget "$CFG" pfam.ie_col 9)"

INTERPRO_ENABLED="$(yget "$CFG" interpro.enabled true)"
INTERPRO_APPL="$(yget "$CFG" interpro.applications "Pfam,SMART,CDD,ProSiteProfiles")"
INTERPRO_CPU="$(yget "$CFG" interpro.cpu 8)"

EXTREME_MIN_DOM_SPAN="$(yget "$CFG" thresholds.extreme_min_dom_span 30)"
EXTREME_MIN_PROT_LEN="$(yget "$CFG" thresholds.extreme_min_prot_len 90)"

AMB_MIN_DOM_SPAN="$(yget "$CFG" thresholds.amb_min_dom_span 40)"
AMB_MIN_RK="$(yget "$CFG" thresholds.amb_min_rk 4)"
AMB_MIN_HYDRO_RATIO="$(yget "$CFG" thresholds.amb_min_hydro_ratio 0.30)"

HIGH_MIN_DOM_SPAN="$(yget "$CFG" thresholds.high_min_dom_span 45)"
HIGH_MIN_RK="$(yget "$CFG" thresholds.high_min_rk 5)"
HIGH_MIN_PROT_LEN="$(yget "$CFG" thresholds.high_min_prot_len 100)"
HIGH_MAX_PROT_LEN="$(yget "$CFG" thresholds.high_max_prot_len 900)"
HIGH_MIN_HYDRO_RATIO="$(yget "$CFG" thresholds.high_min_hydro_ratio 0.34)"

REQUIRE_INTERPRO_FOR_HIGH_CONF="$(yget "$CFG" rules.require_interpro_for_high_conf true)"
ALLOW_RESCUE_WITHOUT_INTERPRO="$(yget "$CFG" rules.allow_rescue_without_interpro false)"

echo "[1/6] pick ${PF_ACC} candidates from pfam.tsv"
awk -F'\t' -v acc="$PF_ACC" -v ev="$PF_EVALUE_MAX" -v acc_col="$PF_ACC_COL" -v prot_col="$PF_PROTEIN_COL" -v ie_col="$PF_IE_COL" '
BEGIN{OFS="\t"}
!/^#/ {
  pf = $acc_col
  ie = $(ie_col) + 0
  if (pf ~ ("^" acc) && ie <= ev) {
    print $prot_col
  }
}
' "$PFAM" | LC_ALL=C sort -u > "${D}/${F}_candidates.id"

cp "${D}/${F}_candidates.id" "${D}/${F}_candidates.sorted.id"

echo "Candidates: $(wc -l < "${D}/${F}_candidates.id")"

echo "[2/6] extract candidate fasta"
python3 - <<'PY'
from pathlib import Path

ids = {x.strip() for x in Path("results/bHLH/bHLH_candidates.id").read_text().splitlines() if x.strip()}
out = open("results/bHLH/bHLH_candidates.fa", "w")
keep = False

with open("inputs/proteome.clean.fa") as fh:
    for line in fh:
        if line.startswith(">"):
            sid = line[1:].split()[0]
            keep = sid in ids
        if keep:
            out.write(line)

out.close()
PY

echo "Candidate FASTA seqs: $(grep -c '^>' "${D}/${F}_candidates.fa")"

echo "[3/6] protein length evidence"
python3 - <<'PY'
cand = {x.strip() for x in open("results/bHLH/bHLH_candidates.id") if x.strip()}
out = open("results/bHLH/evidence/bHLH_len.tsv", "w")
sid = None
buf = []
keep = False

with open("inputs/proteome.clean.fa") as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        if line.startswith(">"):
            if sid is not None and keep:
                out.write(f"{sid}\t{len(''.join(buf))}\n")
            sid = line[1:].split()[0]
            keep = sid in cand
            buf = []
        else:
            if keep:
                buf.append(line.strip())

    if sid is not None and keep:
        out.write(f"{sid}\t{len(''.join(buf))}\n")

out.close()
PY

echo "[4/6] run InterProScan on candidate fasta"
if [ "$INTERPRO_ENABLED" = "true" ] || [ "$INTERPRO_ENABLED" = "True" ]; then
  if command -v interproscan.sh >/dev/null 2>&1; then
    interproscan.sh \
      -i "${D}/${F}_candidates.fa" \
      -f tsv \
      -dp \
      -appl "$INTERPRO_APPL" \
      -cpu "$INTERPRO_CPU" \
      -o "${EVD}/${F}_interpro.tsv"
  else
    echo "[WARN] interproscan.sh not found in PATH"
    : > "${EVD}/${F}_interpro.tsv"
  fi
else
  echo "[INFO] InterProScan disabled in ${CFG}"
  : > "${EVD}/${F}_interpro.tsv"
fi

echo "[5/6] build master evidence and classify"
python3 scripts/lib/bhlh_domain_qc.py \
  --proteome "$PROTEOME" \
  --pfam "$PFAM" \
  --interpro "${EVD}/${F}_interpro.tsv" \
  --out "${D}/${F}_master_evidence.tsv" \
  --pf_acc "$PF_ACC" \
  --evalue_max "$PF_EVALUE_MAX" \
  --protein_col "$PF_PROTEIN_COL" \
  --acc_col "$PF_ACC_COL" \
  --ali_from_col "$PF_ALI_FROM_COL" \
  --ali_to_col "$PF_ALI_TO_COL" \
  --ie_col "$PF_IE_COL" \
  --extreme_min_dom_span "$EXTREME_MIN_DOM_SPAN" \
  --extreme_min_prot_len "$EXTREME_MIN_PROT_LEN" \
  --amb_min_dom_span "$AMB_MIN_DOM_SPAN" \
  --amb_min_rk "$AMB_MIN_RK" \
  --amb_min_hydro_ratio "$AMB_MIN_HYDRO_RATIO" \
  --high_min_dom_span "$HIGH_MIN_DOM_SPAN" \
  --high_min_rk "$HIGH_MIN_RK" \
  --high_min_prot_len "$HIGH_MIN_PROT_LEN" \
  --high_max_prot_len "$HIGH_MAX_PROT_LEN" \
  --high_min_hydro_ratio "$HIGH_MIN_HYDRO_RATIO" \
  --require_interpro_for_high_conf "$REQUIRE_INTERPRO_FOR_HIGH_CONF" \
  --allow_rescue_without_interpro "$ALLOW_RESCUE_WITHOUT_INTERPRO"

echo "[6/6] split IDs by final class"
awk -F'\t' 'NR>1 && $15=="high_conf"{print $1}' "${D}/${F}_master_evidence.tsv" \
  | LC_ALL=C sort -u > "${D}/${F}_high_conf.id"

awk -F'\t' 'NR>1 && $15=="ambiguous"{print $1}' "${D}/${F}_master_evidence.tsv" \
  | LC_ALL=C sort -u > "${D}/${F}_ambiguous.id"

awk -F'\t' 'NR>1 && $15=="rejected"{print $1}' "${D}/${F}_master_evidence.tsv" \
  | LC_ALL=C sort -u > "${D}/${F}_rejected.id"

: > "${D}/${F}_nohit.id"

echo "[DONE] raw bHLH classification completed"
