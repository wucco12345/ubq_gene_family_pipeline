#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh

F="MYB_like_circadian_core"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"

CAND_ID="${D}/${F}_candidates.id"
HIGH_ID="${D}/${F}_high_conf.id"
AMB_ID="${D}/${F}_ambiguous.id"
REJ_ID="${D}/${F}_rejected.id"
TOP1="${EVD}/${F}_blast_top1.tsv"

IPR_STRICT_ID="${D}/${F}_ipr_strict.id"
IPR_SUPPORT_ID="${D}/${F}_ipr_support.id"
IPR_OTHER_ID="${D}/${F}_ipr_other.id"

SEED_STRICT_ID="${D}/${F}_seed_strict.id"
SEED_SUPPORT_ID="${D}/${F}_seed_support.id"
SEED_OTHER_ID="${D}/${F}_seed_other.id"

HIGH_LEN_ID="${D}/${F}_high_len.id"
RESCUE_LEN_ID="${D}/${F}_rescue_len.id"

REPEAT1_ID="${D}/${F}_repeat1.id"
REPEAT2_ID="${D}/${F}_repeat2.id"
REPEAT3PLUS_ID="${D}/${F}_repeat3plus.id"

for f in \
  "$PROTEOME" \
  "$CAND_ID" \
  "$HIGH_ID" \
  "$AMB_ID" \
  "$REJ_ID" \
  "$TOP1" \
  "$IPR_STRICT_ID" \
  "$IPR_SUPPORT_ID" \
  "$IPR_OTHER_ID" \
  "$SEED_STRICT_ID" \
  "$SEED_SUPPORT_ID" \
  "$SEED_OTHER_ID" \
  "$HIGH_LEN_ID" \
  "$RESCUE_LEN_ID" \
  "$REPEAT1_ID" \
  "$REPEAT2_ID" \
  "$REPEAT3PLUS_ID"
do
  test -f "$f" || { echo "[ERROR] missing file: $f"; exit 1; }
done

LC_ALL=C sort -u "$CAND_ID" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "$HIGH_ID" > "${D}/${F}_high_conf.sorted.id"
LC_ALL=C sort -u "$AMB_ID" > "${D}/${F}_ambiguous.sorted.id"
LC_ALL=C sort -u "$REJ_ID" > "${D}/${F}_rejected.sorted.id"

cp "${D}/${F}_high_conf.sorted.id" "${D}/${F}_high_conf.id"
cp "${D}/${F}_ambiguous.sorted.id" "${D}/${F}_ambiguous.id"
cp "${D}/${F}_rejected.sorted.id" "${D}/${F}_rejected.id"

awk -v IDS="${D}/${F}_high_conf.sorted.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_high_conf.fa"
awk -v IDS="${D}/${F}_ambiguous.sorted.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_ambiguous.fa"
awk -v IDS="${D}/${F}_rejected.sorted.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_rejected.fa"

grep -Ff "${D}/${F}_high_conf.sorted.id" "$TOP1" > "${D}/${F}_high_conf.top1.tsv" || true
grep -Ff "${D}/${F}_ambiguous.sorted.id" "$TOP1" > "${D}/${F}_ambiguous.top1.tsv" || true
grep -Ff "${D}/${F}_rejected.sorted.id" "$TOP1" > "${D}/${F}_rejected.top1.tsv" || true

python3 - <<'PY'
from pathlib import Path
import csv

F = "MYB_like_circadian_core"
D = Path("results") / F
EVD = D / "evidence"

def read_idset(path: Path):
    if not path.exists():
        return set()
    return {x.strip() for x in path.read_text().splitlines() if x.strip()}

def clean_text(x):
    if x is None:
        return "NA"
    x = str(x)
    x = x.replace("\t", " ")
    x = x.replace("\r", " ")
    x = x.replace("\n", " ")
    x = " ".join(x.split())
    return x if x else "NA"

cand_ids = [x.strip() for x in (D / f"{F}_candidates.sorted.id").read_text().splitlines() if x.strip()]
high = read_idset(D / f"{F}_high_conf.sorted.id")
amb  = read_idset(D / f"{F}_ambiguous.sorted.id")
rej  = read_idset(D / f"{F}_rejected.sorted.id")

ipr_strict  = read_idset(D / f"{F}_ipr_strict.id")
ipr_support = read_idset(D / f"{F}_ipr_support.id")
ipr_other   = read_idset(D / f"{F}_ipr_other.id")

seed_strict  = read_idset(D / f"{F}_seed_strict.id")
seed_support = read_idset(D / f"{F}_seed_support.id")
seed_other   = read_idset(D / f"{F}_seed_other.id")

high_len   = read_idset(D / f"{F}_high_len.id")
rescue_len = read_idset(D / f"{F}_rescue_len.id")

repeat1 = read_idset(D / f"{F}_repeat1.id")
repeat2 = read_idset(D / f"{F}_repeat2.id")
repeat3plus = read_idset(D / f"{F}_repeat3plus.id")

top1_map = {}
top1_tsv = EVD / f"{F}_blast_top1.tsv"
with top1_tsv.open() as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 7:
            pid = parts[0].strip()
            top1_map[pid] = clean_text(parts[6])

out = D / f"{F}_master_evidence.tsv"
with out.open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow([
        "protein_id",
        "family",
        "repeat_class",
        "top1_stitle",
        "interpro_class",
        "seed_class",
        "high_len",
        "rescue_len",
        "final_class",
        "class_reason",
    ])

    for pid in cand_ids:
        if pid in repeat1:
            repeat_class = "R1"
        elif pid in repeat2:
            repeat_class = "R2"
        elif pid in repeat3plus:
            repeat_class = "R3plus"
        else:
            repeat_class = "other"

        if pid in ipr_strict:
            ipr_class = "strict"
        elif pid in ipr_support:
            ipr_class = "support"
        elif pid in ipr_other:
            ipr_class = "other"
        else:
            ipr_class = "other"

        if pid in seed_strict:
            seed_class = "strict"
        elif pid in seed_support:
            seed_class = "support"
        elif pid in seed_other:
            seed_class = "other"
        else:
            seed_class = "other"

        if pid in high:
            final_class = "high_conf"
            class_reason = "final_high_conf"
        elif pid in amb:
            final_class = "ambiguous"
            class_reason = "final_ambiguous"
        elif pid in rej:
            final_class = "rejected"
            class_reason = "final_rejected"
        else:
            final_class = "unclassified"
            class_reason = "not_in_final_sets"

        w.writerow([
            clean_text(pid),
            F,
            repeat_class,
            clean_text(top1_map.get(pid, "NA")),
            ipr_class,
            seed_class,
            "1" if pid in high_len else "0",
            "1" if pid in rescue_len else "0",
            final_class,
            class_reason,
        ])
PY

{
  echo "MYB_like_circadian_core QC (standardized v2 + master evidence)"
  echo "Candidates: $(wc -l < "${D}/${F}_candidates.sorted.id")"
  echo "High_conf: $(wc -l < "${D}/${F}_high_conf.sorted.id")"
  echo "Ambiguous: $(wc -l < "${D}/${F}_ambiguous.sorted.id")"
  echo "Rejected: $(wc -l < "${D}/${F}_rejected.sorted.id")"
  echo "Master_evidence: $(wc -l < "${D}/${F}_master_evidence.tsv")"
} > "${D}/${F}_qc.txt"

echo "[DONE] standardized outputs in ${D}"
