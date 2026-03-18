#!/usr/bin/env bash
set -euo pipefail

F="UBQ"
D="results/${F}"
EVD="${D}/evidence"
PROTEOME="inputs/proteome.fa"
TOP1="${EVD}/${F}_blast_top1.tsv"
TOP5="${EVD}/${F}_vs_sprot.tsv"
IPR="${EVD}/${F}_interpro.tsv"
REPEAT_TSV="${D}/${F}_repeat_merged_counts.tsv"

CAND_RAW="${D}/${F}_candidates.id"
POLY_RAW="${D}/${F}_poly_merged.id"
REP1_KEEP_RAW="${D}/${F}_repeat1_keep_polyubq.id"
REP1_AMB_RAW="${D}/${F}_repeat1_ambiguous.id"
REP1_REM_RAW="${D}/${F}_repeat1_remove_nonubq.id"
NOHIT_RAW="${D}/${F}_nohit.id"

for f in "$PROTEOME" "$CAND_RAW" "$POLY_RAW" "$REP1_KEEP_RAW" "$REP1_AMB_RAW" "$REP1_REM_RAW" "$REPEAT_TSV"; do
  test -f "$f" || { echo "[ERROR] missing file: $f"; exit 1; }
done

test -f "$TOP1" || : > "$TOP1"
test -f "$TOP5" || : > "$TOP5"
test -f "$IPR" || : > "$IPR"
test -f "$NOHIT_RAW" || : > "$NOHIT_RAW"

LC_ALL=C sort -u "$CAND_RAW" > "${D}/${F}_candidates.sorted.id"
LC_ALL=C sort -u "$POLY_RAW" > "${D}/${F}_poly_merged.sorted.id"
LC_ALL=C sort -u "$REP1_KEEP_RAW" > "${D}/${F}_repeat1_keep_polyubq.sorted.id"
LC_ALL=C sort -u "$REP1_AMB_RAW" > "${D}/${F}_repeat1_ambiguous.sorted.id"
LC_ALL=C sort -u "$REP1_REM_RAW" > "${D}/${F}_repeat1_remove_nonubq.sorted.id"
LC_ALL=C sort -u "$NOHIT_RAW" > "${D}/${F}_nohit.sorted.id"

python3 - <<'PY'
from pathlib import Path
import csv

F = "UBQ"
D = Path("results") / F
EVD = D / "evidence"

def read_idset(path):
    if not path.exists():
        return set()
    return {x.strip() for x in path.read_text().splitlines() if x.strip()}

cand = read_idset(D / f"{F}_candidates.sorted.id")
poly = read_idset(D / f"{F}_poly_merged.sorted.id")
rep1_keep = read_idset(D / f"{F}_repeat1_keep_polyubq.sorted.id")
rep1_amb = read_idset(D / f"{F}_repeat1_ambiguous.sorted.id")
rep1_rem = read_idset(D / f"{F}_repeat1_remove_nonubq.sorted.id")
nohit = read_idset(D / f"{F}_nohit.sorted.id")

repeat_count = {}
with (D / f"{F}_repeat_merged_counts.tsv").open() as fh:
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 2:
            repeat_count[parts[0]] = parts[1]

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
    rep_n = int(repeat_count.get(pid, "0") or 0)

    if pid in poly:
        high.add(pid)
        reason[pid] = "repeat_ge_2_polyubiquitin"
        continue

    if pid in rep1_keep:
        high.add(pid)
        reason[pid] = "repeat1_blast_top5_polyubiquitin"
        continue

    if pid in rep1_amb:
        amb.add(pid)
        reason[pid] = "repeat1_ambiguous"
        continue

    if pid in rep1_rem:
        rej.add(pid)
        reason[pid] = "repeat1_noncanonical_ubq_or_ubl"
        continue

    if pid in nohit:
        rej.add(pid)
        reason[pid] = "repeat1_blast_nohit"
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
        "protein_id", "family", "merged_repeat_count",
        "blast_top1", "blast_pident",
        "interpro_note",
        "classification", "reason"
    ])
    for pid in sorted(cand):
        w.writerow([
            pid,
            F,
            repeat_count.get(pid, "NA"),
            top1_map.get(pid, "NA"),
            pid_map.get(pid, "NA"),
            " || ".join(ipr_note.get(pid, [])) if pid in ipr_note else "NA",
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
  echo "UBQ QC (final standardized; structure-first + repeat1 top5 consensus)"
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
