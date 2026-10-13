# ADR 0030: polypyrimidine tract of the moved acceptors

Status: accepted
Date: 2026-09-04

## Context

Section 6 of the structure report correlates each edit's distance to the RNA with its splicing counts. The correlation is close to circular: the edits near the RNA are the seven HEAT 4-8 edits, already known as the strong ones. Zhang et al. 2025 (Nucleic Acids Res, gkaf759) report that K700E and R625H displace the polypyrimidine tract 3' of the branch point from the mutated face of the HEAT solenoid, weakening RNA binding. Prediction: introns with a moved 3' splice site have the weakest tracts, most of all for the edits touching the tract in 9K1R.

## Decision

- `acceptor_tract.py` scores the tract at the acceptors disturbed by each contrast against those tested and unchanged in the same contrast.
- Scored site: the acceptor used by the control libraries, from the control PSI.
- Features: pyrimidine fraction in two windows upstream of the AG, longest pyrimidine run, purine interruptions, distance to the nearest competing AG.
- Backgrounds: every other interpretable event of the contrast, and a coverage-matched subset, since a weak tract and a low read count both mark a poorly used splice site.
- Test: Mann-Whitney, label permutation p value, rank-biserial effect size, Benjamini-Hochberg across contrasts within one feature and background. No scipy in the environment, and no new dependency.
- Windows keyed by genomic interval: 763 thousand rows across 17 contrasts need 34 thousand sequence extractions.
- The rule fails when under 90 percent of the scored windows end in AG.

## Consequences

- Prediction not supported. Called events have slightly weaker tracts than background for most contrasts, including G241ter, a truncation (rank-biserial -0.17 over 427 events), and K700E, the edit with the largest tract displacement in its mutant structure (-0.03 over 363).
- Largest deficits, on the contrasts with the fewest calls: L544P -0.53 over 11 events, R739G -0.32 over 37.
- Coverage matching removes about half the deficit.
- On the competing-AG feature K700E and W658C have the opposite sign from the rest.
- The edits do not act by selecting introns with weak tracts.
- Untested here: the binding affinity claim of Zhang et al., and the branch point, which needs experimental branch points.
- Reported in section 10 of `sf3b1_structure.html`. Section 6 states that its correlation is close to circular.
