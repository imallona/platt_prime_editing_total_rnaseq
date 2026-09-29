# ADR 0042: MOFA2 over the libraries

Status: accepted; views and samples amended by ADR 0043
Date: 2026-09-28

## Context

The PLS of ADR 0041 finds two axes over 16 edit means. The question is which edits share which actors, expression or splicing, and which side leads.

## Decision

`mofa_views.py`, rule `mofa`, env `mofa.yaml` (mofapy2 0.7.1 from PyPI), fits MOFA2 over the libraries. Views: logCPM of the recurrent DE genes that are not splicing regulators, logCPM of the regulators (GO RNA splicing and Reactome mRNA splicing), and PSI of the recurrent events split by rMATS class; features centred on the control libraries. Factors are refit over 5 seeds and without each edit. Edits are grouped by Ward clustering of their mean scores on factors explaining at least 2% of a view. The lead side is read from the top features: the share of direct SF3B1 events among the top 50 events and of regulators among the top 50 genes. RNA allele fraction and the top-up pool are correlated with each factor, outside the model; cNMF and fitness are external checks.

The report (`mofa.Rmd`, panels in `mofa_panels.R`) types each factor from its largest view R2 per readout: a readout counts at 2% or more and at least a quarter of the other readout's; a factor is technical when |r| with the top-up pool or log10 input reads reaches 0.4 over libraries. Gene sets are annotated by a rank-sum test of the expression weights, as MOFA2's run_enrichment does. Edits are clustered by Ward on their mean scores over the kept factors, each weighted by the square root of its R2, separately for the splicing and the expression readout; the two trees are compared by cophenetic correlation against label permutations, and cluster stability comes from resampling libraries within edit. Factors are tested post hoc against the hotspot window (config `sf3b1.windows.cancer_hotspot`), the 9K1R distances, dose, fitness and cNMF usage, BH across all tests.

## Consequences

First run 2026-09-29. Factors are co-variation, so direction rests on the lead labels. With 16 edits the structure tests are exploratory.
