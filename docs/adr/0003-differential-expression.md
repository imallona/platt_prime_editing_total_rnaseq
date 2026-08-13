# ADR 0003: edgeR for differential expression

Status: accepted
Date: 2026-08-13

## Context

STAR already writes `ReadsPerGene.out.tab` with `--quantMode GeneCounts`, so a gene count matrix costs nothing beyond summing the two pools of the eight topped up libraries and picking the column that matches the measured strandedness. Nothing read those files until now.

The experiment is 18 conditions in triplicate, with the replicate index being the preparation plate: every r1 on one plate, every r2 on a second, every r3 on a third. Every condition has exactly one library on each plate, so `replicate` is a complete block rather than a label.

## Decision

edgeR quasi-likelihood tests, on ARMOR's `scripts/edgeR_dge.Rmd` (Orjuela et al. 2019, MIT licence, copyright 2018 Charlotte Soneson), reused close to verbatim. The scaffold is a standard analysis that has been read by more people than anything written here would be, and keeping it recognisable is worth more than tailoring it.

Design is `~ 0 + condition_id + replicate`. No intercept, so `makeContrasts` has one coefficient per condition and can pool the controls the way ADR 0002 describes. Blocking on the plate costs 2 of the 36 residual degrees of freedom.

Four departures from ARMOR, all forced by the input rather than chosen:

1. ARMOR quantifies with Salmon and imports through `tximeta`, which carries average transcript lengths. STAR gene counts have none, so `DGEList()` with `calcNormFactors()` replaces `tximeta::makeDGEList()`, and `cpm()` is called without an offset.
2. Contrasts and design come from the workflow config rather than ARMOR's.
3. Results are written to the workflow's output directory.
4. camera takes an MSigDB subcategory where the config gives one, so GO biological process can be requested without also pulling GO MF, GO CC and the human phenotype ontology. Two sets built from `config/sf3b1_literature_misspliced_genes.csv` are added: every resolved gene, and the subset reported for K700E.

## Consequences

- Without length offsets, a gene that switches isoform while its total output stays flat produces no signal on the expression side. Isoform level change is read from `splicing_rmats.html`, not from `edger_dge.html`.
- `msigdbr` is pinned to 7.5.1. Version 10 renamed `category` to `collection` and moved the gene sets into a separate `msigdbdf` package, which would break ARMOR's call. An r-base 4.4 build of 7.5.1 exists, so the pin costs nothing today.
- Bioconductor versions track the R minor. Under `r-base=4.4` the builds are edgeR 4.4.0, limma 3.62 and SummarizedExperiment 1.36. Pinning the Bioconductor release number instead resolves to an r43 or r45 build and the solve fails.
- The rMATS side cannot block on plate, so the expression and splicing models are adjusted for different things. A difference between the two readouts is not automatically biology.
