# ADR 0004: How library distances are measured

Status: accepted
Date: 2026-08-13

## Context

Both the splicing and the expression report draw a pairwise distance heatmap and an MDS of the same matrix, which is where a reader looks to see whether replicates group together and whether anything separates by plate rather than by genotype. The two readouts are on different scales, PSI per event against logCPM per gene, so a single distance cannot serve both.

## Decision

One distance per readout, chosen so both read as an average per gene difference.

Splicing uses mean |dPSI| per gene: the manhattan distance over gene level PSI divided by the number of genes, so 0.05 means the two libraries differ by five PSI points on an average gene. Euclidean is worse here, because PSI is a proportion and euclidean weights a shift near 0.5 more than the same shift near 0 or 1. `spearman`, 1 minus the rank correlation, is the alternative and ignores an offset moving a whole library.

Expression uses the root mean square logCPM difference over the 500 most variable genes, the same genes for every pair, which reads in log2 units.

Choosing the genes per pair instead, which is edgeR's own leading log fold change, is available as `leading_logfc` and is not the default. Every pair then takes its own largest differences and carries a similar offset, so the matrix sits close to a constant times (1 - I), its double centred form has as many near equal eigenvalues as there are libraries, and classical MDS puts two or three percent on each axis: on 53 libraries the first dimension came out at 3 percent and the plot showed nothing. The heatmap is unaffected, since only the ordering of distances matters there.

Both select their genes the same way, `most_variable()` in `workflow/report/distances.R`: the `top_genes` with the widest spread across libraries, 500 in both reports. That is what `plotMDS` calls `gene.selection = "common"`.

Splicing took every complete case gene until 2026-08-23. Most genes hold one PSI in every library and contribute the same near zero difference to every pair, so the distance was carried by how many genes sit still. Set `splicing.rmats.top_genes` to 0 to get the old behaviour back.

Colour breaks are quantiles rather than evenly spaced values, since 41 percent of pairs fall in the lowest fifth of the range and an evenly spaced ramp washes the replicate blocks out.

## Consequences

- `limma::plotMDS()` is not used for the matrix. Its `distance.matrix.squared` element is the double centred Gram matrix, not squared distances: on 53 libraries its diagonal is around -15 and its off-diagonal entries have mixed signs, so taking a square root gives NaN and `cmdscale` refuses. The leading logFC distance is computed directly instead, which is the definition `plotMDS` documents for `gene.selection = "pairwise"`. The report asserts the matrix has no NAs and a zero diagonal.
- The MDS is classical multidimensional scaling of whichever matrix the readout produced. Negative eigenvalues appear when the distance is not euclidean, as Spearman's is not, and only the positive ones enter the variance shares printed on the axes.
- Computing the pairwise distance is quadratic in libraries: 1378 pairs at 53 libraries, each sorting the per gene differences. It is part of why `edger_dge` asks for more memory than the count matrix alone would need.
