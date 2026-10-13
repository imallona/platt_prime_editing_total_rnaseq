# ADR 0004: Library distances

Status: accepted
Date: 2026-08-13

## Context

The splicing and expression reports draw a distance heatmap and an MDS of the same matrix. PSI per event and logCPM per gene are on different scales.

## Decision

- Splicing: mean |dPSI| per gene, the manhattan distance over gene level PSI divided by the number of genes. 0.05 is five PSI points on an average gene.
- Euclidean is rejected for PSI: a shift near 0.5 weighs more than near 0 or 1. `spearman`, 1 minus the rank correlation, is the alternative.
- Expression: root mean square logCPM difference over the 500 most variable genes, in log2 units.
- `leading_logfc` (edgeR, genes chosen per pair) is available but is not the default. Its matrix is close to a constant times (1 - I), and classical MDS gives each axis two or three percent: 3 percent on the first dimension over 53 libraries.
- Genes: `most_variable()` in `workflow/report/distances.R`, the `top_genes` with the widest spread, 500 in both readouts (`gene.selection = "common"` in `plotMDS`).
- `splicing.rmats.top_genes` at 0 restores every complete case gene, used until 2026-08-23. That distance followed the number of unchanging genes.
- Colour breaks are quantiles: 41 percent of pairs are in the lowest fifth of the range.

## Consequences

- `limma::plotMDS()` is not used. Its `distance.matrix.squared` is the double centred Gram matrix (diagonal around -15 over 53 libraries), so `cmdscale` fails on NaN. The leading logFC distance is computed directly, as `plotMDS` documents for `gene.selection = "pairwise"`. The report asserts no NAs and a zero diagonal.
- A non-euclidean distance such as Spearman gives negative eigenvalues. Only the positive ones enter the variance fractions on the MDS axes.
- 1378 pairs at 53 libraries: part of the memory `edger_dge` requests.
