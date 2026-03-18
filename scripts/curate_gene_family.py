import pandas as pd
import yaml
import sys
import os
from pathlib import Path
from Bio import SeqIO

def curate_family(family_name):
    # 1. 路径初始化
    root = Path(".")
    out_dir = root / "results" / family_name
    evd_dir = out_dir / "evidence"
    config_path = root / "config" / f"{family_name}.yml"
    pfam_path = root / "results" / "pfam.tsv"
    proteome_path = root / "inputs" / "proteome.fa"
    
    # 2. 读取 YAML 配置
    if not config_path.exists():
        print(f"❌ 错误: 找不到配置文件 {config_path}")
        return

    with open(config_path, 'r') as f:
        conf = yaml.safe_load(f)
    
    pf_acc = conf['pfam']['pf_acc']
    min_span = conf['thresholds']['min_span']
    min_len = conf['thresholds']['min_prot_len']
    rk_threshold = conf['thresholds']['rk_min']
    
    print(f"\n🚀 [Pipeline] 开始 {family_name} 自动化精修与审计...")

    # 3. 使用 Pandas 读取 Pfam 结果 (适配你的实测列号: Acc=2, ID=3, S=11, E=12)
    # Pandas 索引 0-based: [1, 2, 10, 11]
    try:
        df_pfam = pd.read_csv(pfam_path, comment='#', header=None, sep='\s+', usecols=[1, 2, 10, 11])
        df_pfam.columns = ['acc', 'id', 'start', 'end']
    except Exception as e:
        print(f"❌ 读取 pfam.tsv 出错: {e}")
        return
    
    # 筛选匹配 Pfam ID 的行 (自动处理版本号)
    family_df = df_pfam[df_pfam['acc'].str.contains(pf_acc)].copy()
    family_df['repeat'] = family_df.groupby('id')['id'].transform('count')
    
    # 4. 读取 BLAST 结果
    blast_file = evd_dir / f"{family_name}_vs_sprot.tsv"
    if not blast_file.exists():
        print(f"❌ 警告: 找不到 BLAST 结果 {blast_file}")
        df_top1 = pd.DataFrame(columns=['id', 'evalue', 'stitle'])
    else:
        blast_cols = ['id', 'sseqid', 'pident', 'length', 'mismatch', 'gapopen', 
                      'qstart', 'qend', 'sstart', 'send', 'evalue', 'bitscore', 'stitle']
        df_blast = pd.read_csv(blast_file, sep='\t', names=blast_cols)
        df_top1 = df_blast.sort_values(['id', 'evalue']).drop_duplicates('id')

    # 5. 合并物理与同源证据
    df_audit = pd.merge(family_df, df_top1[['id', 'evalue', 'stitle']], on='id', how='left')
    
    # 6. Biopython 基序与结构审计
    print(f"   [QC] 正在进行 Biopython 序列审计 (RK >= {rk_threshold})...")
    seq_dict = SeqIO.index(str(proteome_path), "fasta")
    
    def check_quality(row):
        qid = row['id']
        if qid not in seq_dict: return False
        
        full_seq = seq_dict[qid].seq
        if len(full_seq) < min_len: return False
        
        span = row['end'] - row['start']
        if span < min_span: return False
        
        # 特化基序检查 (碱性区 R+K)
        domain_seq = full_seq[int(row['start'])-1 : int(row['end'])]
        basic_region = domain_seq[:15]
        rk_count = basic_region.count('R') + basic_region.count('K')
        
        return rk_count >= rk_threshold

    df_audit['is_golden'] = df_audit.apply(check_quality, axis=1)

    # 7. 结果保存
    df_audit.to_csv(out_dir / f"{family_name}_final_audit.tsv", sep='\t', index=False)
    
    golden_ids = df_audit[df_audit['is_golden'] == True]['id'].unique()
    with open(out_dir / f"{family_name}_true_transcripts.id", 'w') as f:
        f.write("\n".join(sorted(golden_ids)) + "\n")

    print(f"✅ [Done] 审计完成，最终黄金成员: {len(golden_ids)}")
    
    # 8. 自动调用提取脚本
    os.system(f"python3 scripts/pick_representative.py {family_name}")

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 curate_gene_family.py <FamilyName>")
    else:
        curate_family(sys.argv[1])
