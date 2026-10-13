# ADR 0042: MOFA2 over the libraries

Status: accepted; views and samples amended by ADR 0043
Date: 2026-09-28

## Context

The PLS of ADR 0041 finds two axes over 16 edit means. Open: which edits share which actors, expression or splicing, and which side leads.

## Decision

`mofa_views.py`, rule `mofa`, env `mofa.yaml` (mofapy2 0.7.1 from PyPI), fits MOFA2 latent factors over the libraries.

- Views: logCPM of the recurrent DE genes outside the splicing regulators; logCPM of the regulators (GO RNA splicing and Reactome mRNA splicing); PSI of the recurrent events split by rMATS class. Features centred on the control libraries.
- Refits over 5 seeds and without each edit.
- Edit groups: Ward clustering of mean scores on factors explaining at least 2% of a view.
- Lead side, from the top features: fraction of direct SF3B1 events among the top 50 events and of regulators among the top 50 genes.
- RNA allele fraction and the top-up pool are correlated with each factor, outside the model. cNMF and fitness are external checks.

Report (`mofa.Rmd`, panels in `mofa_panels.R`):

- Factor type, from its largest view R2 per readout: a readout counts at 2% or more and at least a quarter of the other readout's. A factor is technical when |r| with the top-up pool or log10 input reads reaches 0.4 over libraries.
- Gene sets: rank-sum test of the expression weights, as in MOFA2's run_enrichment.
- Edit clusters: Ward on mean scores over the kept factors, each weighted by the square root of its R2, separately for the splicing and the expression readout. The two trees are compared by cophenetic correlation against label permutations. Cluster stability from resampling libraries within edit.
- Post hoc tests of the factors against the hotspot window (config `sf3b1.windows.cancer_hotspot`), the 9K1R distances, dose, fitness and cNMF usage, BH across all tests.

## Consequences

First run 2026-09-29. Factors are co-variation, so direction depends on the lead labels. With 16 edits the structure tests are exploratory.
