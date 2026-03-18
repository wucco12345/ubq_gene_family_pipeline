#!/usr/bin/env python3
import sys
from pathlib import Path

def read_fasta(fasta_file):
    seqs = {}
    curr_id, curr_seq = None, []
    p = Path(fasta_file)
    if not p.exists(): return {}
    with open(p) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith(">"):
                if curr_id: seqs[curr_id] = "".join(curr_seq)
                curr_id = line[1:].split()[0]
                curr_seq = []
            else:
                curr_seq.append(line)
        if curr_id: seqs[curr_id] = "".join(curr_seq)
    return seqs

def main():
    F = "MYB"
    D = Path(f"results/{F}")
    
    # 1. 读取我们要安检的对象 (Repeat=2 的高置信组 + Rescue 组)
    ids_to_check = set()
    for f_name in [f"{F}_high_conf.id", f"{F}_rescue.id"]:
        p = D / f_name
        if p.exists():
            ids_to_check.update(line.strip() for line in open(p) if line.strip())

    # 2. 读取序列
    seqs = {}
    for f_name in [f"{F}_repeat2.fa", f"{F}_rescue.fa"]:
        seqs.update(read_fasta(D / f_name))
    
    # 3. 读取合并坐标 (基于你 run_MYB.sh Step 4 的产物)
    domain_info = {}
    merged_tsv = D / f"{F}_repeat_merged_counts.tsv"
    if merged_tsv.exists():
        with open(merged_tsv) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) >= 4:
                    domain_info[parts[0]] = (int(parts[2]), int(parts[3]))

    out_true = D / f"{F}_true_transcripts.id"
    out_atypical = D / f"{F}_atypical_excluded.id"

    true_myb, atypical_myb = [], []

    for seq_id in ids_to_check:
        seq = seqs.get(seq_id, "")
        info = domain_info.get(seq_id)
        if not seq or not info: continue
        
        start, end = info[0]-1, info[1]
        myb_region = seq[start:end]
        
        # 统计色氨酸 W 的数量
        w_count = myb_region.count('W')
        
        if w_count >= 5:
            true_myb.append(seq_id)
        else:
            atypical_myb.append((seq_id, f"Atypical_MYB(W={w_count})", myb_region))

    with open(out_true, "w") as f:
        for sid in sorted(true_myb): f.write(sid + "\n")
    with open(out_atypical, "w") as f:
        f.write("ID\tReason\tMYB_Domain_Sequence\n")
        for sid, rea, sstr in sorted(atypical_myb): f.write(f"{sid}\t{rea}\t{sstr}\n")
    
    print(f"MYB 安检插件完成：检查 {len(ids_to_check)} 条，保留 {len(true_myb)} 条，剔除 {len(atypical_myb)} 条。")

if __name__ == "__main__":
    main()
