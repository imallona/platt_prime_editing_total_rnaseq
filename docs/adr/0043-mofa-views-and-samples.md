# ADR 0043: MOFA views and samples

Status: accepted
Date: 2026-09-29

## Context

The first MOFA run (ADR 0042) had three defects.

- The control libraries were in the fit. mofapy2 centres every feature per group by default, so the centring on the controls done before the fit had no effect and a score of 0 was the mean library, not the controls.
- The regulator view took every expressed gene of GOBP_RNA_SPLICING and REACTOME_MRNA_SPLICING (441), DE or not, while every other gene had to be DE in at least 2 edits. The non-DE regulators added noise: the factor they led, F2, followed the top-up pool and sequencing depth. The view also held SF3B1, so the edited gene's own expression, lowered by NMD in G241ter, was a feature.
- Expression and splicing features are selected as DE or significant against the controls in at least 2 edits. Edits with many calls supply most features, so a factor tracking the number of DE genes or events is expected by construction.

mofapy2 scales a view by the standard deviation of all its entries, so a gene weighs the same whichever view holds it; the regulator view changed how R2 is reported and how sparsity is shared, not the weight of its genes.

## Decision

- The fit uses the edited libraries only. `mofa_views.py` centres each feature on them and scales each view to unit variance over them, with mofapy2's centring and scaling off. The control libraries are projected onto the weights by least squares for display and take no part in any factor.
- No regulator view. Regulators enter the expression view only when they pass the same DE rule as any gene. Their share among each factor's top genes and the gene set test on the expression weights annotate the factors after the fit.
- SF3B1 genes and events are excluded from every view (`sf3b1.symbol`).
- A refit with the stricter selection, features called in at least `sensitivity_min_edits` (3) edits, is compared factor by factor, next to the seed and leave-one-edit-out refits.
- Edit clusters are cut at k = 3 (`mofa.edit_clusters`). The mean silhouette peaks at k = 2 (0.57 in the prototype) because an edit alone in its cluster scores 0; k = 3 (0.49) separates G241ter, which the expression profile also favours.
- The report marks the correlations with the number of DE genes and splicing events as expected by construction. The tests against residue position, the 9K1R distances, dose, fitness and cNMF usage are external to the selection.

## Consequences

One `mofa` rerun (about 30 minutes on Euler). Factor numbers and signs change, so the report names factors by rule (the splicing-led factor with the largest splicing R2; the non-technical factor with the largest expression R2 among the rest) rather than by number.
