# ubq_gene_family_pipeline

A standardized pipeline for identifying and curating 12 gene families in the hexaploid bamboo proteome.

## Included families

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

## Repository contents

- `scripts/`: family-specific run and post-processing scripts
- `config/`: family-specific configuration files
- `PROJECT_OVERVIEW.md`: project-level documentation
- `results/family_final_summary.tsv`: summary table of final classification results

## Notes

This is a lightweight repository version intended for code, configuration, documentation, and summary outputs.

Large local resources such as proteome inputs, BLAST databases, InterProScan outputs, full intermediate result files, and backup archives are intentionally excluded from version control.
