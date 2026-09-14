# ADR 0004: Library distances

Status: accepted
Date: 2026-08-13

## Context

The splicing and expression reports draw a pairwise distance heatmap and an MDS of the same matrix, to see whether replicates group and whether anything separates by plate. The readouts are on different scales, PSI per event and logCPM per gene, so one distance cannot serve both.

## Decision

One distance per readout, each an average per gene difference.

Splicing uses mean |dPSI| per gene: the manhattan distance over gene level PSI divided by the number of genes, so 0.05 is five PSI points on an average gene. Euclidean weights a shift near 0.5 more than the same shift near 0 or 1, since PSI is a proportion. `spearman`, 1 minus the rank correlation, is the alternative and ignores an offset over a whole library.

Expression uses the root mean square logCPM difference over the 500 most variable genes, the same genes for every pair, in log2 units.

edgeR's leading log fold change, with genes chosen per pair, is available as `leading_logfc` and is not the default. Each pair then takes its own largest differences with a similar offset, so the matrix is close to a constant times (1 - I). Its double centred form has as many near equal eigenvalues as libraries, and classical MDS puts two or three percent on each axis: 3 percent on the first dimension over 53 libraries. The heatmap is unaffected, since it depends only on the ordering of distances.

Both readouts select genes with `most_variable()` in `workflow/report/distances.R`: the `top_genes` with the widest spread across libraries, 500 in both. `plotMDS` calls this `gene.selection = "common"`.

Splicing took every complete case gene until 2026-08-23. Most genes hold one PSI in every library, so the distance tracked the number of unchanging genes. `splicing.rmats.top_genes` at 0 restores that behaviour.

Colour breaks are quantiles: 41 percent of pairs fall in the lowest fifth of the range, and an evenly spaced ramp hides the replicate blocks.

## Consequences

- `limma::plotMDS()` is not used for the matrix. Its `distance.matrix.squared` element holds the double centred Gram matrix despite the name: over 53 libraries its diagonal is around -15 and its off-diagonal entries have mixed signs, so a square root gives NaN and `cmdscale` fails. The leading logFC distance is computed directly, as `plotMDS` documents for `gene.selection = "pairwise"`. The report asserts no NAs and a zero diagonal.
- The MDS is classical multidimensional scaling of the readout's matrix. A non-euclidean distance, such as Spearman, gives negative eigenvalues; only the positive ones enter the variance shares on the axes.
- The pairwise distance is quadratic in libraries: 1378 pairs at 53 libraries, each sorting the per gene differences. This is part of the memory `edger_dge` requests.
