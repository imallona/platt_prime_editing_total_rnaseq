# ADR 0018: screen analysis layout

Status: accepted
Date: 2026-08-26

## Context

The single cell rules read tables this workflow cannot regenerate: the cNMF factorisation, the guide calls, the mixscape classification. ADR 0011 records their checksums only.

## Decision

The layout is recorded as given by the lab's scRNA-seq analyst, verified against the file system on 2026-08-26.

- Paths are under `single_cell` in `config/config.euler.yaml`.
- Annotated object: `output_notebooks/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad`. `perturbation` is the variant, `NTC` the intergenic control, `mixscape_class_global` the perturbed call.
- DE tables: a Wilcoxon rank-sum test of each variant against intergenic, per day, over all moi 1 cells and over the mixscape perturbed cells.

```
output_notebooks/5_DE_analysis/de/{d4,d6,d9,d9old}/de/{day}_{mixscape_ko_only,all_moi1_cells}_de_{full,significant}.tsv
output_notebooks/bulk_3_sc_effect_sizes/sc_de_{mode}_{day}_{padj,lfc,score}_wide.tsv
```

- The wide tables under `bulk_3_sc_effect_sizes` have one column per variant: adjusted p, log fold change, test score, rank biserial effect size.
- The `bulk_...` notebooks have a single cell against bulk concordance analysis, with slides, on the previous bulk dataset.

## Consequences

- This workflow does not read the DE tables. `cnmf_program_report` uses the scores of ADR 0016. The DE tables are the next input, for a gene level comparison against `edger_dge.html`.
- `d9old` is a second day 9. The current one is not recorded.
- `mixscape_ko_only` tables select cells on their own outcome.
- The concordance analysis has to be redone on the 54 library run.
