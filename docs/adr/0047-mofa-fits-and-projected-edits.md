# ADR 0047: MOFA fits by name, projected edits and factor annotation

Status: accepted
Date: 2026-10-13

## Context

The synonymous edits I641I and P363P are in the fit of ADR 0043 and are hard to read on its latent factors. Features are centred on the mean edited library, so an edit without effect scores away from zero (about -1.4 on F1, next to the controls at -1.8). I641I has the largest negative F5 score, and F3 and F5 are recovered at r = 0.80 and 0.74 without it.

The report annotated two factors by hand: the splicing-led one against the SUGP1 interface (ADR 0045) and the expression-led one against stop-prone splicing (ADR 0046). The minor factors had no annotation, and five structural features were tested on the kept factors only.

## Decision

- `expression.mofa.fits` names the fits. Each has `projected`, the edits left out, and its own `edit_clusters`.
- Rules `mofa` and `mofa_report` take the fit as a wildcard: tables in `results/expression/<fit>/`, report `<fit>.html`, figures and CSV tables under `results/reports/figures/<fit>/` and `results/reports/tables/<fit>/`.
- Two fits: `mofa`, every edit as before, and `mofa_no_synonymous`, with I641I and P363P projected. G241ter is in both.
- The libraries of a projected edit are treated like the controls: outside the centring, the scaling and the fit, and scored on the weights by least squares.
- Features are counted over the fitted edits: DE or called in at least `min_edits` of them. For that count `expression_splicing.R` writes `library_de_calls.tsv`, the edits with each gene DE.
- The report tests every factor, minor and technical ones included, against the structural features of each missense edit: distances in both RNA-bound entries, the change of the partner distances from the apo core, burial, the distance to the tract in the K700E and R625H structures against the wild type, the distance to SUGP1, and the charge and volume change of the substitution. Spearman, BH over the grid.
- One tab per factor with its largest weights, gene sets and the three structural features of largest |rho|. One table of candidate drivers per factor (genes, splicing events, regulators, structural features).
- The report writes the tables behind its figures as CSV, with the weights of every feature.

## Consequences

- Reruns: `expression_splicing`, both fits and both reports.
- `edit_clusters` of `mofa_no_synonymous` starts at 3 and has to be checked against the silhouette panel of its first run.
- Factor numbers of the two fits are unrelated.
- The structural features are correlated with each other, and there are 13 missense edits, 12 of them modelled, so the grid is descriptive.
- The categorical features (HEAT repeat, RNA contact class, SUGP1 interface class) are untested: each is derived from a distance or a position already in the grid.
