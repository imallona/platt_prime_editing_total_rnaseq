# ADR 0018: what the screen's own analysis holds, and who produced it

Status: accepted
Date: 2026-08-26

## Context

The single cell rules read tables this workflow does not produce and cannot regenerate: the cNMF factorisation, the guide calls, the mixscape classification. ADR 0011 records that decision and pins the files by checksum, but not what else that analysis holds.

## Decision

Record the layout as given by the lab's scRNA-seq analyst, verified against the file system on 2026-08-26.

The objects sit in the screen's own output tree, whose paths are named under `single_cell` in `config/config.euler.yaml`. The annotated object is `output_notebooks/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad` under that tree; in it, `perturbation` is the variant, `NTC` is the control condition, which is the intergenic set, and `mixscape_class_global` carries the perturbed yes or no call.

The differential expression tables are a Wilcoxon rank-sum test of each variant against intergenic, run separately per day, in two versions: over all moi 1 cells and over the mixscape perturbed cells alone.

```
output_notebooks/5_DE_analysis/de/{d4,d6,d9,d9old}/de/{day}_{mixscape_ko_only,all_moi1_cells}_de_{full,significant}.tsv
output_notebooks/bulk_3_sc_effect_sizes/sc_de_{mode}_{day}_{padj,lfc,score}_wide.tsv
```

The wide tables under `bulk_3_sc_effect_sizes` carry one column per variant: adjusted p, log fold change, the test score, and a rank biserial effect size. A single cell against bulk concordance analysis already exists, in the `bulk_...` notebooks of the same tree, with slides, run against the previous bulk dataset rather than the 54 library run this workflow produces.

## Consequences

This workflow does not read the DE tables. `cnmf_program_report` compares the programs rather than the genes, through the program scores of ADR 0016. The DE tables are the obvious next input for a gene level comparison against `edger_dge.html`, and they are named here so that work starts from the right files.

`d9old` is a second day 9, and which of the two is current is not recorded here. Ask before using either.

The mixscape perturbed subset is selected on carrying a transcriptional perturbation signature, so a differential expression table computed on it selects on its own outcome. That applies to `mixscape_ko_only` in every table above.

The existing concordance analysis is against the earlier bulk data. Its conclusions do not carry over to the current run without being redone.
