#!/usr/bin/env python3
import sys
from pathlib import Path

def get_best_representative(family_name):
    D = Path(f"results/{family_name}")
    true_ids_path = D / f"{family_name}_true_transcripts.id"
    pfam_tsv = Path("results/pfam.tsv")
    len_tsv = D / "evidence" / f"{family_name}_len.tsv"

    if not all(p.exists() for p in [true_ids_path, pfam_tsv, len_tsv]):
        print(f"[Error] 缺少文件，请确认 {family_name} 的前期步骤已完成。")
        return

    true_ids = {line.strip() for line in open(true_ids_path)}
    scores = {}
    with open(pfam_tsv) as f:
        for line in f:
            if line.startswith("#"): continue
            parts = line.split()
            if len(parts) < 15: continue
            tid = parts[3]
            if tid in true_ids:
                e_val, bit = float(parts[8]), float(parts[7])
                if tid not in scores or e_val < scores[tid]['e']:
                    scores[tid] = {'e': e_val, 'bit': bit}

    lengths = {}
    with open(len_tsv) as f:
        for line in f:
            p, l = line.strip().split("\t")
            lengths[p] = int(l)

    genes = {}
    for tid in true_ids:
        gid = tid.split('.')[0]
        genes.setdefault(gid, []).append(tid)

    rep_ids = []
    for gid, tids in genes.items():
        best_tid = min(tids, key=lambda x: (
            scores.get(x, {}).get('e', 1e10),
            -scores.get(x, {}).get('bit', 0),
            -lengths.get(x, 0)
        ))
        rep_ids.append(best_tid)

    out_file = D / f"{family_name}_representative_gene.id"
    with open(out_file, "w") as f:
        for rid in sorted(rep_ids): f.write(rid + "\n")
    print(f"已提取 {len(rep_ids)} 个基因的代表性转录本。")

if __name__ == "__main__":
    get_best_representative(sys.argv[1] if len(sys.argv) > 1 else "bHLH")
