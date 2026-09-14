# ADR 0003: edgeR differential expression

Status: accepted
Date: 2026-08-13

## Context

STAR writes `ReadsPerGene.out.tab` with `--quantMode GeneCounts`. A gene count matrix needs only the two pools of the eight topped up libraries summed and the column matching the measured strandedness. The replicate index is the preparation plate, with one library per condition per plate, so `replicate` is a complete block.

## Decision

edgeR quasi-likelihood tests, on ARMOR's `scripts/edgeR_dge.Rmd` (Orjuela et al. 2019, MIT licence, copyright 2018 Charlotte Soneson), kept close to verbatim so the scaffold stays recognisable.

Design is `~ 0 + condition_id + replicate`. With no intercept, `makeContrasts` has one coefficient per condition and can pool the controls as in ADR 0002. Blocking on the plate uses 2 of the 36 residual degrees of freedom.

Four departures from ARMOR, all forced by the input:

1. ARMOR quantifies with Salmon and imports through `tximeta`, which carries average transcript lengths. STAR gene counts have none, so `DGEList()` with `calcNormFactors()` replaces `tximeta::makeDGEList()`, and `cpm()` is called without an offset.
2. Contrasts and design come from the workflow config.
3. Results are written to the workflow's output directory.
4. camera takes an MSigDB subcategory where the config gives one, so GO biological process comes without GO MF, GO CC and the human phenotype ontology. Two sets from `config/sf3b1_literature_misspliced_genes.csv` are added: every resolved gene, and the subset reported for K700E.

## Consequences

- Without length offsets, an isoform switch with flat total output gives no expression signal. Isoform level change is read from `splicing_rmats.html`.
- `msigdbr` is pinned to 7.5.1. Version 10 renamed `category` to `collection` and moved the gene sets into `msigdbdf`, which breaks ARMOR's call.
- Bioconductor versions track the R minor. Under `r-base=4.4` the builds are edgeR 4.4.0, limma 3.62 and SummarizedExperiment 1.36. Pinning the Bioconductor release number resolves to an r43 or r45 build and the solve fails.
- rMATS cannot block on plate, so a difference between the two readouts can come from the models alone.
