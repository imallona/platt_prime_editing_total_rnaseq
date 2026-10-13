# ADR 0043: MOFA views and samples

Status: accepted
Date: 2026-09-29

## Context

Three defects of the first MOFA run (ADR 0042):

- Control libraries were in the fit. mofapy2 centres every feature per group by default, so the centring on the controls before the fit had no effect and a score of 0 was the mean library.
- The regulator view had every expressed gene of GOBP_RNA_SPLICING and REACTOME_MRNA_SPLICING (441), DE or not, while every other gene had to be DE in at least 2 edits. The non-DE regulators added noise: F2, the latent factor with their largest weights, followed the top-up pool and sequencing depth. The view also included SF3B1, lowered by NMD in G241ter.
- Features are selected as DE or significant against the controls in at least 2 edits. Edits with many calls supply most features, so a factor following the number of DE genes or events is expected by construction.

mofapy2 scales a view by the standard deviation of all its entries, so a gene has the same weight in any view. The regulator view changed only the reporting of R2 and the sharing of sparsity.

## Decision

- Fit on the edited libraries only. `mofa_views.py` centres each feature on them and scales each view to unit variance over them, with mofapy2's centring and scaling off. Control libraries are projected onto the weights by least squares for display.
- No regulator view. Regulators enter the expression view under the same DE rule as any gene. After the fit, their fraction among each factor's top genes and the gene set test on the expression weights annotate the factors.
- SF3B1 genes and events are excluded from every view (`sf3b1.symbol`).
- A refit with features called in at least `sensitivity_min_edits` (3) edits is compared factor by factor, next to the seed and leave-one-edit-out refits.
- Edit clusters are cut at k = 3 (`mofa.edit_clusters`). The mean silhouette peaks at k = 2 (0.57 in the prototype) because an edit alone in its cluster scores 0. k = 3 (0.49) separates G241ter, as the expression profile also does.
- The report marks the correlations with the number of DE genes and splicing events as expected by construction. The tests against residue position, the 9K1R distances, dose, fitness and cNMF usage are external to the selection.

## Consequences

One `mofa` rerun, about 30 minutes on Euler. Factor numbers and signs change, so the report names factors by rule: the splicing-led factor with the largest splicing R2, and the non-technical factor with the largest expression R2 among the rest.
