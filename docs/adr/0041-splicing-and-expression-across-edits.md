# ADR 0041: splicing and expression across edits

Status: accepted
Date: 2026-09-28

## Context

The question is whether the edits' splicing changes drive their expression changes, the reverse, or both, and through which mechanism. One timepoint, 16 edits and 3 libraries each allow co-variation only; direction has to come from mechanism.

A prototype paired expression modules with events edit by edit. Between edits every pair looked coupled, because the edits span a few shared axes. Within edits, after the condition means, the test was anti-conservative until the degrees of freedom came from the design and the top-up pool, library size and two residual expression PCs were covariates.

## Decision

`expression_splicing.R` (rule `expression_splicing`, edgeR env) writes the tables `expression_splicing.Rmd` draws:

- PLS correlation of gene logFC (DE in at least two edits) against event deltaPSI (called in at least two edits), z-scored across edits, as the SVD of X'Y/(n - 1) through the thin SVDs of each view. Axes by permutation of the splicing view's edit labels; stability by bootstrap ratios and leave-one-edit-out; reruns per edited allele, at recurrence 3, without the synonymous edits, and with direct or indirect events only.
- Direct events: A3SS moved onto an upstream acceptor in the cryptic window (ADR 0028), placed by sequence and so upstream of expression.
- Same-gene consequence: `event_consequence.py` classes each event on the GENCODE CDS (outside CDS, retained intron, frameshift, in frame) and whether the edit moves toward the non-productive form.
- Splicing regulators: GO RNA splicing and Reactome mRNA splicing, enrichment within logCPM deciles.
- Within-edit coupling of module scores against event PSI, with the covariates above.

`library_psi.py` writes the per-library PSI from the rMATS IncLevel columns. cNMF usage and fitness enter the report only as external checks, outside every model.

## Consequences

On the 2026-09-05 rMATS and 2026-09-14 edgeR tables: two axes (permutation p 0.0006, 0.0008), 78 and 13% of the cross-covariance; the 89 direct events alone give axis 1 and not axis 2; regulators enriched on axis 2 and among G241ter's spliced genes; no same-gene decay signature; no within-edit pair at BH 0.1 of 33074.

Stop codon position is not modelled, so the consequence classes are approximate. Per-allele scaling divides by small allele fractions and weakens axis 1 (p 0.05).
