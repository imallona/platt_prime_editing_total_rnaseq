# ADR 0003: edgeR differential expression

Status: accepted
Date: 2026-08-13

## Context

STAR writes `ReadsPerGene.out.tab` with `--quantMode GeneCounts`. The matrix sums the two pools of the eight topped up libraries and takes the column of the measured strandedness. One library per condition per plate makes `replicate` a complete block.

## Decision

- edgeR quasi-likelihood tests on ARMOR's `scripts/edgeR_dge.Rmd` (Orjuela et al. 2019, MIT licence, copyright 2018 Charlotte Soneson), close to verbatim.
- Design `~ 0 + condition_id + replicate`: one coefficient per condition, so `makeContrasts` pools the controls as in ADR 0002. The plate block uses 2 of the 36 residual degrees of freedom.

Departures from ARMOR:

1. `DGEList()` with `calcNormFactors()` replaces `tximeta::makeDGEList()`, and `cpm()` has no offset. STAR counts have no transcript lengths.
2. Contrasts and design come from the workflow config.
3. Results go to the workflow's output directory.
4. camera takes an MSigDB subcategory: GO biological process without GO MF, GO CC and the human phenotype ontology. Added from `config/sf3b1_literature_misspliced_genes.csv`: every resolved gene, and the K700E subset.

## Consequences

- An isoform switch with flat total output gives no expression signal. See `splicing_rmats.html`.
- `msigdbr` is fixed at 7.5.1. Version 10 renamed `category` to `collection` and moved the gene sets to `msigdbdf`.
- Under `r-base=4.4` the builds are edgeR 4.4.0, limma 3.62 and SummarizedExperiment 1.36. A Bioconductor release number resolves to an r43 or r45 build and the solve fails.
- rMATS cannot block on plate, so the two readouts can differ from the models alone.
