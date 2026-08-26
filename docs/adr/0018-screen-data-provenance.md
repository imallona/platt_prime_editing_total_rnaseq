# ADR 0018: what the screen's own analysis holds, and who produced it

Status: accepted
Date: 2026-08-26

## Context

The single cell rules read tables this workflow does not produce and cannot regenerate: the cNMF factorisation, the guide calls, the mixscape classification. ADR 0011 records that decision and pins the files by checksum. It does not record what else that analysis holds, or who to ask.

Florian Hugi runs the scRNA-seq side. He described the object and the differential expression tables on Slack, in a message stamped 13:20 and relayed here on 2026-08-26. This ADR records what he said, so the next reader does not have to find the message.

## Decision

Record the layout as given, verified against the file system on 2026-08-26.

The object is `/cluster/project/platt/rick_melanie/output_notebooks/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad`. In it, `perturbation` is the variant, `NTC` is the control condition, which is the intergenic set, and `mixscape_class_global` carries the perturbed yes or no call.

The differential expression tables are a Wilcoxon rank-sum test of each variant against intergenic, run separately per day, in two versions: over all moi 1 cells and over the mixscape perturbed cells alone.

```
/cluster/project/platt/rick_melanie/output_notebooks/5_DE_analysis/de/{d4,d6,d9,d9old}/de/{day}_{mixscape_ko_only,all_moi1_cells}_de_{full,significant}.tsv
/cluster/project/platt/rick_melanie/output_notebooks/bulk_3_sc_effect_sizes/sc_de_{mode}_{day}_{padj,lfc,score}_wide.tsv
```

The wide tables under `bulk_3_sc_effect_sizes` carry one column per variant: adjusted p, log fold change, the test score, and a rank biserial effect size.

A single cell against bulk concordance analysis already exists, in the `bulk_...` notebooks of the same tree, with slides. It was run against the previous bulk dataset, not the 54 library run this workflow produces.

## Consequences

This workflow does not read the DE tables. `cnmf_programme_report` compares the programmes rather than the genes, through the programme scores of ADR 0016. The DE tables are the obvious next input for a gene level comparison against `edger_dge.html`, and they are named here so that work starts from the right files.

`d9old` is a second day 9, and which of the two is current is not recorded here. Ask before using either.

The mixscape perturbed subset is selected on carrying a transcriptional perturbation signature, so a differential expression table computed on it selects on its own outcome. ADR 0011 and the `cnmf_programs.html` limits both say this; it applies to `mixscape_ko_only` in every table above.

The existing concordance analysis is against the earlier bulk data. Its conclusions do not carry over to the current run without being redone.
