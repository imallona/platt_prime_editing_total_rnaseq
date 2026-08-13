# ADR 0004: How library distances are measured

Status: accepted
Date: 2026-08-13

## Context

Both the splicing and the expression report draw a pairwise distance heatmap and an MDS of the same matrix. They are the panels a reader looks at first, to see whether replicates group together and whether anything separates by plate rather than by genotype.

The two readouts are on different scales. Splicing gives PSI per event, a proportion; expression gives logCPM per gene. A single distance cannot serve both.

## Decision

One distance per readout, chosen so both read as an average per gene difference.

Splicing uses mean |dPSI| per gene: the manhattan distance over gene level PSI divided by the number of genes. It reads directly, 0.05 meaning the two libraries differ by five PSI points on an average gene. Euclidean was used before and is worse here, because PSI is a proportion and euclidean weights a shift near 0.5 more than the same shift near 0 or 1. `spearman`, 1 minus the rank correlation, is the alternative and ignores an offset moving a whole library.

Expression uses the leading log fold change: for each pair, the root mean square of their largest per gene logCPM differences, over the top 500 genes chosen separately for that pair. It reads in log2 units, which is the closest expression has to "differ by this much on an average gene".

Both feed the same two panels, in `workflow/report/distances.R`, so a distance figure means the same thing in both reports.

Colour breaks are quantiles rather than evenly spaced values. Distances pile up in the middle: 41 percent of pairs fall in the lowest fifth of the range, so an evenly spaced ramp spends a fifth of its colours on them and the replicate blocks wash out.

## Consequences

- `limma::plotMDS()` is not used for the matrix. Its `distance.matrix.squared` element is the double centred Gram matrix, not squared distances: on 53 libraries its diagonal is around -15 and its off-diagonal entries have mixed signs, so taking a square root gives NaN and `cmdscale` refuses. The leading logFC distance is computed directly instead, which is the definition `plotMDS` documents for `gene.selection = "pairwise"`. The report asserts the matrix has no NAs and a zero diagonal.
- The MDS is classical multidimensional scaling of whichever matrix the readout produced. Negative eigenvalues appear when the distance is not euclidean, as Spearman's is not, and only the positive ones enter the variance shares printed on the axes.
- Computing the pairwise distance is quadratic in libraries: 1378 pairs at 53 libraries, each sorting the per gene differences. It is part of why `edger_dge` asks for more memory than the count matrix alone would need.
