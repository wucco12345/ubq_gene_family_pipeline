# ubq_gene_family_pipeline 项目总说明

## 1. 项目目的

本项目用于在六倍体竹子蛋白组中，系统筛选和标准化整理多个基因家族成员，形成统一、可复现、可审阅的终稿结果。

当前项目已完成 12 个家族的标准化整理：

- ACT
- EF1A
- MYB
- MYB_like_circadian_core
- NAC
- PPCK
- PRK
- PRR
- SBPase
- UBQ
- bHLH
- bZIP

项目核心目标包括：

1. 基于 Pfam/HMM、BLAST、InterProScan、结构域规则、motif 规则等多层证据筛选候选成员。
2. 将每个家族最终统一整理为三分类结果：
   - high_conf
   - ambiguous
   - rejected
3. 为每个家族输出统一的终稿文件结构，便于后续：
   - 手工复核
   - 论文 methods/results 撰写
   - 跨家族横向比较
   - 后续复现与维护

## 2. 项目目录结构

项目主要目录如下：

- `config/`
  - 各家族参数配置文件（`*.yml`）
- `scripts/`
  - 各家族运行脚本 `run_<family>.sh`
  - 各家族标准化整理脚本 `post_<family>_standardize*.sh`
  - 公共函数与工具脚本 `scripts/lib/`
- `results/`
  - 各家族分析结果目录
- `inputs/`
  - 蛋白组、seed 序列等输入数据
- `db/`
  - Swiss-Prot、本地 BLAST 数据库等
- `cleanup_archive/`
  - 已归档的历史脚本或旧文件

## 3. 每个家族的主流程

每个家族通常分为两个阶段。

### 3.1 run 阶段

运行脚本：

```bash
bash scripts/run_<family>.sh
```

主要完成：

- 候选集提取
- 候选 FASTA 提取
- 长度统计
- BLAST 注释
- InterProScan 注释（部分家族）
- 结构域或 motif 判定
- 初步分类或支持证据整理

### 3.2 post 阶段

运行脚本：

```bash
bash scripts/post_<family>_standardize*.sh
```

主要完成：

- 统一生成终稿三分类文件
- 统一生成 FASTA
- 统一生成 `master_evidence.tsv`
- 统一生成最终 QC 文件

## 4. 三分类定义

### 4.1 high_conf

高可信成员。表示该蛋白在当前家族的判定规则下，有较强且一致的支持证据，适合作为正式家族成员用于后续分析。

### 4.2 ambiguous

待复核成员。表示该蛋白存在部分支持，但证据不充分、证据冲突，或满足部分但非全部严格条件，需要人工复查。

### 4.3 rejected

排除成员。表示该蛋白已被当前家族规则明确排除，或证据更支持其属于其他家族或其他功能类别。

## 5. 每个家族的统一终稿文件

每个家族目录下，最终应至少具备以下 5 个文件：

- `<family>_high_conf.id`
- `<family>_ambiguous.id`
- `<family>_rejected.id`
- `<family>_master_evidence.tsv`
- `<family>_qc.txt`

例如：

- `results/ACT/ACT_high_conf.id`
- `results/ACT/ACT_ambiguous.id`
- `results/ACT/ACT_rejected.id`
- `results/ACT/ACT_master_evidence.tsv`
- `results/ACT/ACT_qc.txt`

这 5 个文件构成该家族的终稿输出核心。

## 6. 终稿文件含义

### 6.1 `<family>_high_conf.id`

最终高可信成员 ID 列表。

### 6.2 `<family>_ambiguous.id`

最终待复核成员 ID 列表。

### 6.3 `<family>_rejected.id`

最终排除成员 ID 列表。

### 6.4 `<family>_master_evidence.tsv`

终稿级主证据表，用于整合该家族最关键的判定信息，通常包括：

- protein_id
- family
- top1_stitle
- interpro_class
- 结构域状态
- motif 状态
- 长度状态
- repeat/seed/家族特异支持信息
- final_class
- class_reason

不同家族会根据其生物学特征保留不同的证据列，但都会保留统一的最终分类字段。

### 6.5 `<family>_qc.txt`

该家族终稿 QC 汇总文件，通常记录：

- candidates 数量
- high_conf 数量
- ambiguous 数量
- rejected 数量
- master_evidence 行数或其他核心统计

## 7. 当前已完成家族及终稿统计

当前项目中 12 个家族的终稿状态如下：

| Family | Candidates | High_conf | Ambiguous | Rejected |
|---|---:|---:|---:|---:|
| ACT | 100 | 51 | 0 | 49 |
| EF1A | 193 | 13 | 0 | 180 |
| MYB | 1167 | 335 | 73 | 759 |
| MYB_like_circadian_core | 1167 | 31 | 232 | 904 |
| NAC | 581 | 362 | 219 | 0 |
| PPCK | 25 | 13 | 4 | 8 |
| PRK | 31 | 6 | 0 | 25 |
| PRR | 308 | 15 | 165 | 128 |
| SBPase | 25 | 6 | 0 | 19 |
| UBQ | 220 | 61 | 0 | 159 |
| bHLH | 637 | 415 | 210 | 12 |
| bZIP | 465 | 350 | 109 | 6 |

## 8. 各家族主要判定逻辑概述

### 8.1 ACT

- 以 Actin Pfam 候选为起点
- 结合 Swiss-Prot top1 注释区分：
  - actin
  - actin-related protein（ARP）
- InterPro 与 BLAST 一起用于支持或冲突判断
- 最终标准化为：
  - high_conf
  - ambiguous
  - rejected

### 8.2 EF1A

- 以 EF1A 相关 Pfam 候选为起点
- 重点依赖 top1 BLAST 注释及覆盖度/相似度质量控制
- 需要排除：
  - EF-Tu
  - 其他翻译相关 GTPase 类蛋白
- 最终得到精简 EF1A 高可信成员集

### 8.3 MYB

- 以 MYB repeat 结构域为基础
- 区分：
  - R1
  - R2
  - R3plus
- 结合 InterPro、motif、BLAST 支持进行三分类
- `master_evidence.tsv` 中保留 repeat_class 与 motif 支持信息

### 8.4 MYB_like_circadian_core

- 在 MYB 背景上进一步筛选节律核心相关子集
- 综合：
  - repeat 信息
  - InterPro 证据
  - seed 支持
  - 长度支持
- 属于功能特化子集，判定逻辑比普通 MYB 更严格

### 8.5 NAC

- 候选来自 NAC/NAM 相关 Pfam
- InterProScan 在较前阶段介入
- 结合：
  - domain_strict/domain_relaxed
  - IPR strict/support
  - BLAST keep/rescue/reject
- 最终形成 NAC 三分类终稿

### 8.6 PPCK

- 基于 seed-directed BLAST 建立候选池
- 结合激酶结构域与 EF-hand 排除规则
- 再使用 Swiss-Prot top1 区分：
  - PPCK core
  - PEPKR-related
  - 非 PPCK kinase
- 同时保留 classic length 作为支持信息

### 8.7 PRK

- 候选来自 PRK 相关 Pfam
- 重点用 BLAST top1 区分：
  - phosphoribulokinase
  - uridine kinase/UCK/TTM/GLYK 等非目标激酶
- 逻辑相对清晰，最终 high_conf 成员较少但可信度高

### 8.8 PRR

- 需要考虑双结构域特征
- 结合：
  - dual_strict
  - dual_domain
  - InterPro
  - 长度
  - BLAST 注释
- `master_evidence.tsv` 中保留 dual-domain 支持信息

### 8.9 SBPase

- 结合双结构域支持与 BLAST 注释
- 需要与 FBPase 等相近蛋白区分
- `master_evidence.tsv` 中保留：
  - dual_domain
  - high_len
  - InterPro 支持

### 8.10 UBQ

- 以 ubiquitin Pfam 重复数为关键起点
- 区分：
  - polyubiquitin（repeat>=2）
  - repeat1 单元蛋白
- repeat1 再结合 BLAST top1 及关键词分类：
  - keep_polyubq
  - remove_nonubq
  - ambiguous
- 已完成与文献口径的基本一致化

### 8.11 bHLH

- 以 bHLH 结构域为基础
- 综合：
  - InterPro
  - 长度
  - motif/结构支持
  - BLAST 注释
- 终稿含 `master_evidence.tsv`

### 8.12 bZIP

- 以 bZIP 结构域为基础
- 保留的核心证据包括：
  - domain_start_le150
  - basic_canonical_pass
  - basic_min_pass
  - zipper_strict_pass
  - zipper_hydro_pass
- `master_evidence.tsv` 中保留上述 bZIP 特异支持列

## 9. 关于 `master_evidence.tsv` 的统一原则

虽然每个家族的生物学规则不同，但 `master_evidence.tsv` 的设计遵循以下统一原则：

1. 一行对应一个候选蛋白。
2. 至少保留以下终稿核心字段：
   - protein_id
   - family
   - final_class
   - class_reason
3. 尽可能保留该家族最关键的判别证据列。
4. 避免只保留最终结论而丢失证据来源。
5. 表格应适合后续：
   - grep/awk 检索
   - 人工复核
   - methods/results 写作
   - 与其他家族横向对比

## 10. 当前正式输出清单

截至目前，以下 12 个家族都已具备终稿五件套：

- ACT
- EF1A
- MYB
- MYB_like_circadian_core
- NAC
- PPCK
- PRK
- PRR
- SBPase
- UBQ
- bHLH
- bZIP

每个家族均具备：

- `<family>_high_conf.id`
- `<family>_ambiguous.id`
- `<family>_rejected.id`
- `<family>_master_evidence.tsv`
- `<family>_qc.txt`

## 11. 当前推荐复现方式

对于单一家族，推荐使用以下顺序：

```bash
bash scripts/run_<family>.sh
bash scripts/post_<family>_standardize*.sh
```

运行完成后重点检查：

- `<family>_high_conf.id`
- `<family>_ambiguous.id`
- `<family>_rejected.id`
- `<family>_master_evidence.tsv`
- `<family>_qc.txt`

若要进行全项目核查，可逐家族检查上述 5 个文件是否存在。

## 12. 清理与归档建议

建议把项目文件分为三类。

### 12.1 正式保留

必须长期保留：

- `scripts/run_<family>.sh`
- 当前正式使用的 `post_<family>_standardize*.sh`
- `config/*.yml`
- 每个家族终稿 5 件套
- 核心证据文件（如必要的 blast/interpro/domain 表）
- 本说明文件

### 12.2 可归档

建议移动到 `cleanup_archive/`：

- 历史版本脚本
- `.bak`
- 已被替代的 `.v2/.v3` 老版本
- 不再用于终稿的临时说明文件

### 12.3 可谨慎删除

确认不再需要后可删除：

- 重复生成的旧中间表
- 已被终稿取代的旧输出
- 明显不再使用的临时调试文件

原则是：

**先归档，后删除；先确认终稿完整，再清理中间文件。**

## 13. 当前项目状态结论

截至当前，项目已完成 12 个家族的标准化终稿整理，并实现：

- 三分类结果统一
- 主证据表补齐
- QC 文件补齐
- 项目结果目录结构统一

因此，本项目已经具备：

- 结果可交付性
- 后续人工复核便利性
- 论文写作支撑性
- 后续维护与复现基础

## 14. 后续可选工作

后续如需继续完善，可按优先级考虑：

1. 统一脚本命名（去除剩余 `.v2` 标记）
2. 继续清理历史脚本和冗余结果文件
3. 为项目补充总统计脚本
4. 为论文撰写准备 methods/results 模板
5. 将每个家族的筛选逻辑进一步整理成补充材料格式

## 15. 备注

本文件用于项目级总说明。

每个家族的具体判定细节，以对应：

- `config/<family>.yml`
- `scripts/run_<family>.sh`
- `scripts/post_<family>_standardize*.sh`
- `results/<family>/<family>_master_evidence.tsv`
- `results/<family>/<family>_qc.txt`

为准。
