# ADR 0042: MOFA2 over the libraries

Status: proposed
Date: 2026-09-28

## Context

The PLS of ADR 0041 finds two axes over 16 edit means. The question is which edits share which actors, expression or splicing, and which side leads.

## Decision

`mofa_views.py`, rule `mofa`, env `mofa.yaml` (mofapy2 0.7.1 from PyPI), fits MOFA2 over the libraries. Views: logCPM of the recurrent DE genes that are not splicing regulators, logCPM of the regulators (GO RNA splicing and Reactome mRNA splicing), and PSI of the recurrent events split by rMATS class; features centred on the control libraries. Factors are refit over 5 seeds and without each edit. Edits are grouped by Ward clustering of their mean scores on factors explaining at least 2% of a view. The lead side is read from the top features: the share of direct SF3B1 events among the top 50 events and of regulators among the top 50 genes. RNA allele fraction and the top-up pool are correlated with each factor, outside the model; cNMF and fitness are external checks.

## Consequences

Not run yet; written for the Euler run of 2026-09-28. Factors are co-variation, so direction rests on the lead labels.
