#!/usr/bin/env bash
set -euo pipefail

F="bHLH"
D="results/${F}"
PROTEOME="inputs/proteome.clean.fa"

for x in \
  "${D}/${F}_candidates.id" \
  "${D}/${F}_high_conf.id" \
  "${D}/${F}_ambiguous.id" \
  "${D}/${F}_rejected.id" \
  "${D}/${F}_master_evidence.tsv"
do
  test -f "$x" || { echo "[ERROR] missing $x"; exit 1; }
done

LC_ALL=C sort -u "${D}/${F}_candidates.id" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ambiguous.id" > "${D}/${F}_ambiguous.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

cat "${D}/${F}_high_conf.sorted.id" "${D}/${F}_ambiguous.sorted.id" \
  | LC_ALL=C sort -u > "${D}/${F}_final_union.id"

python3 - <<'PY'
from pathlib import Path

def extract(ids_path, fa_path, out_path):
    ids = {x.strip() for x in Path(ids_path).read_text().splitlines() if x.strip()}
    with open(out_path, "w") as out, open(fa_path) as fh:
        keep = False
        for line in fh:
            if line.startswith(">"):
                sid = line[1:].split()[0]
                keep = sid in ids
            if keep:
                out.write(line)

extract("results/bHLH/bHLH_high_conf.id", "inputs/proteome.clean.fa", "results/bHLH/bHLH_high_conf.fa")
extract("results/bHLH/bHLH_ambiguous.id", "inputs/proteome.clean.fa", "results/bHLH/bHLH_ambiguous.fa")
extract("results/bHLH/bHLH_rejected.id", "inputs/proteome.clean.fa", "results/bHLH/bHLH_rejected.fa")
PY

awk -F'\t' 'NR==1 || $15=="rejected"' "${D}/${F}_master_evidence.tsv" > "${D}/${F}_rejected.tsv"

{
  echo "bHLH QC (final 3-class framework; PF00010 + InterPro + structural rules)"
  echo "Candidates (${F}): $(wc -l < "${D}/${F}_candidates.sorted.id")"
  echo "High_conf: $(wc -l < "${D}/${F}_high_conf.sorted.id")"
  echo "Ambiguous: $(wc -l < "${D}/${F}_ambiguous.sorted.id")"
  echo "Rejected: $(wc -l < "${D}/${F}_rejected.sorted.id")"
  echo "Final_total (high_conf + ambiguous): $(wc -l < "${D}/${F}_final_union.id")"
  echo "NoHit: 0"
} > "${D}/${F}_qc.txt"

echo "[DONE] standardized outputs in ${D}"
