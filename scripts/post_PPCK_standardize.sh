#!/usr/bin/env bash
set -euo pipefail
source scripts/lib/common.sh

F="PPCK"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
TOP1="${EVD}/${F}_blast_top1.tsv"
IPR="${EVD}/${F}_interpro.tsv"
LEN="${EVD}/${F}_len.tsv"
DOMAIN="${D}/${F}_domain_status.tsv"

CAND_RAW="${D}/${F}_candidates.id"
HIGH_RAW="${D}/${F}_high_conf.id"
RESC_RAW="${D}/${F}_rescue.id"
REM_RAW="${D}/${F}_remove_by_blast.id"
AMB_RAW="${D}/${F}_ambiguous_by_blast.id"
NOHIT_RAW="${D}/${F}_nohit.id"

for f in "$PROTEOME" "$CAND_RAW" "$HIGH_RAW" "$RESC_RAW" "$DOMAIN"; do
  test -f "$f" || { echo "[ERROR] missing file: $f"; exit 1; }
done

test -f "$REM_RAW" || : > "$REM_RAW"
test -f "$AMB_RAW" || : > "$AMB_RAW"
test -f "$NOHIT_RAW" || : > "$NOHIT_RAW"
test -f "$TOP1" || : > "$TOP1"
test -f "$IPR" || : > "$IPR"
test -f "$LEN" || : > "$LEN"

LC_ALL=C sort -u "$CAND_RAW" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "$HIGH_RAW" > "${D}/${F}_high_conf.sorted.id"
LC_ALL=C sort -u "$RESC_RAW" > "${D}/${F}_rescue.sorted.id"
LC_ALL=C sort -u "$REM_RAW" > "${D}/${F}_remove_by_blast.sorted.id"
LC_ALL=C sort -u "$AMB_RAW" > "${D}/${F}_ambiguous_by_blast.sorted.id"
LC_ALL=C sort -u "$NOHIT_RAW" > "${D}/${F}_nohit.sorted.id"

python3 - <<'PY'
from pathlib import Path
import csv

F = "PPCK"
D = Path("results") / F
EVD = D / "evidence"

def read_idset(path):
    if not path.exists():
        return set()
    return {x.strip() for x in path.read_text().splitlines() if x.strip()}

cand = read_idset(D / f"{F}_candidates.sorted.id")
high0 = read_idset(D / f"{F}_high_conf.sorted.id")
resc0 = read_idset(D / f"{F}_rescue.sorted.id")
rem = read_idset(D / f"{F}_remove_by_blast.sorted.id")
amb0 = read_idset(D / f"{F}_ambiguous_by_blast.sorted.id")
nohit = read_idset(D / f"{F}_nohit.sorted.id")

len_map = {}
with (EVD / f"{F}_len.tsv").open() as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 2:
            len_map[parts[0]] = parts[1]

top1_map = {}
pid_map = {}
with (EVD / f"{F}_blast_top1.tsv").open() as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 7:
            top1_map[parts[0]] = parts[6]
            pid_map[parts[0]] = parts[2] if len(parts) >= 3 else "NA"

domain_map = {}
with (D / f"{F}_domain_status.tsv").open() as fh:
    next(fh, None)
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 4:
            domain_map[parts[0]] = {
                "kinase_domain": parts[1],
                "efhand_domain": parts[2],
                "pfam_list": parts[3],
            }

ipr_note = {}
ipr_tsv = EVD / f"{F}_interpro.tsv"
if ipr_tsv.exists() and ipr_tsv.stat().st_size > 0:
    with ipr_tsv.open() as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 13:
                continue
            pid = parts[0].strip()
            db = parts[3].strip() if len(parts) > 3 else ""
            sig = parts[5].strip() if len(parts) > 5 else ""
            ipr = parts[12].strip() if len(parts) > 12 else ""
            note = " | ".join([x for x in [db, sig, ipr] if x])
            ipr_note.setdefault(pid, []).append(note)

high = set()
amb = set()
rej = set()
reason = {}

for pid in sorted(cand):
    title = top1_map.get(pid, "").upper()

    if pid in nohit:
        rej.add(pid)
        reason[pid] = "blast_nohit"
        continue

    if pid in rem:
        rej.add(pid)
        if "AURORA" in title:
            reason[pid] = "hard_remove_aurora_kinase"
        elif "CBL-INTERACTING PROTEIN KINASE" in title or "CIPK" in title:
            reason[pid] = "hard_remove_cipk"
        elif "CALCIUM-DEPENDENT PROTEIN KINASE" in title or "CDPK" in title:
            reason[pid] = "hard_remove_cdpk"
        elif "MAPK" in title or "MITOGEN-ACTIVATED PROTEIN KINASE" in title:
            reason[pid] = "hard_remove_mapk"
        else:
            reason[pid] = "hard_remove_non_ppck"
        continue

    if pid in high0:
        high.add(pid)
        reason[pid] = "canonical_ppck_classic_length"
        continue

    if pid in resc0:
        amb.add(pid)
        if "PEPKR" in title:
            reason[pid] = "ppck_related_noncore"
        else:
            reason[pid] = "canonical_ppck_nonclassic_length"
        continue

    if pid in amb0:
        amb.add(pid)
        reason[pid] = "ambiguous_blast"
        continue

    rej.add(pid)
    reason[pid] = "not_in_final_set"

overlap = (high & amb) | (high & rej) | (amb & rej)
if overlap:
    raise SystemExit(f"[ERROR] overlapping final groups: {len(overlap)}")

(D / f"{F}_high_conf.id").write_text("".join(x + "\n" for x in sorted(high)))
(D / f"{F}_ambiguous.id").write_text("".join(x + "\n" for x in sorted(amb)))
(D / f"{F}_rejected.id").write_text("".join(x + "\n" for x in sorted(rej)))

with (D / f"{F}_master_evidence.tsv").open("w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow([
        "protein_id", "family", "length_aa",
        "blast_top1", "blast_pident",
        "interpro_note",
        "kinase_domain", "efhand_domain", "pfam_list",
        "classification", "reason"
    ])
    for pid in sorted(cand):
        dm = domain_map.get(pid, {})
        w.writerow([
            pid,
            F,
            len_map.get(pid, "NA"),
            top1_map.get(pid, "NA"),
            pid_map.get(pid, "NA"),
            " || ".join(ipr_note.get(pid, [])) if pid in ipr_note else "NA",
            dm.get("kinase_domain", "NA"),
            dm.get("efhand_domain", "NA"),
            dm.get("pfam_list", "NA"),
            "high_conf" if pid in high else ("ambiguous" if pid in amb else "rejected"),
            reason.get(pid, "NA")
        ])
PY

LC_ALL=C sort -u "${D}/${F}_high_conf.id" > "${D}/${F}_high_conf.sorted.id"
LC_ALL=C sort -u "${D}/${F}_ambiguous.id" > "${D}/${F}_ambiguous.sorted.id"
LC_ALL=C sort -u "${D}/${F}_rejected.id" > "${D}/${F}_rejected.sorted.id"

cp "${D}/${F}_high_conf.sorted.id" "${D}/${F}_high_conf.id"
cp "${D}/${F}_ambiguous.sorted.id" "${D}/${F}_ambiguous.id"
cp "${D}/${F}_rejected.sorted.id" "${D}/${F}_rejected.id"

awk -v IDS="${D}/${F}_high_conf.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_high_conf.fa"
awk -v IDS="${D}/${F}_ambiguous.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_ambiguous.fa"
awk -v IDS="${D}/${F}_rejected.id" -f scripts/lib/extract_by_id.awk "$PROTEOME" > "${D}/${F}_rejected.fa"

if test -s "$TOP1"; then
  grep -Ff "${D}/${F}_high_conf.id" "$TOP1" > "${D}/${F}_high_conf.top1.tsv" || true
  grep -Ff "${D}/${F}_ambiguous.id" "$TOP1" > "${D}/${F}_ambiguous.top1.tsv" || true
  grep -Ff "${D}/${F}_rejected.id" "$TOP1" > "${D}/${F}_rejected.top1.tsv" || true
fi

{
  echo "PPCK QC (final standardized; directed+structure+InterPro+membership)"
  echo "Candidates: $(wc -l < "${D}/${F}_candidates.sorted.id")"
  echo "High_conf: $(wc -l < "${D}/${F}_high_conf.id")"
  echo "Ambiguous: $(wc -l < "${D}/${F}_ambiguous.id")"
  echo "Rejected: $(wc -l < "${D}/${F}_rejected.id")"
  echo "NoHit: $(wc -l < "${D}/${F}_nohit.sorted.id")"
  echo "MasterEvidence: ${D}/${F}_master_evidence.tsv"
  echo
  echo "[QC] high_conf ∩ ambiguous (must be 0):"
  comm -12 "${D}/${F}_high_conf.id" "${D}/${F}_ambiguous.id" | wc -l
  echo
  echo "[QC] high_conf ∩ rejected (must be 0):"
  comm -12 "${D}/${F}_high_conf.id" "${D}/${F}_rejected.id" | wc -l
  echo
  echo "[QC] ambiguous ∩ rejected (must be 0):"
  comm -12 "${D}/${F}_ambiguous.id" "${D}/${F}_rejected.id" | wc -l
} > "${D}/${F}_qc.txt"

echo "[DONE] standardized outputs in ${D}"
