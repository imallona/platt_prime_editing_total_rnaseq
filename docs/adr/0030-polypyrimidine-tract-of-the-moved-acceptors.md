# ADR 0030: polypyrimidine tract of the moved acceptors

Status: accepted
Date: 2026-09-04

## Context

Section 6 of the structure report correlates each edit's distance to the RNA with its splicing counts, and that correlation is close to circular: the edits near the RNA are the seven HEAT 4-8 edits, already known as the strong ones. Zhang et al. 2025 (Nucleic Acids Res, gkaf759) report that K700E and R625H push the polypyrimidine tract 3' of the branch point away from the mutated face of the HEAT solenoid, weakening RNA binding. If the edits here act that way, the introns whose 3' splice site moves should have the weakest tracts, and the effect should be largest for the edits that touch the tract in 9K1R.

## Decision

`acceptor_tract.py` measures the tract under the acceptor each contrast disturbs and tests it against the acceptors the same contrast tests and leaves unchanged.

The scored site is the acceptor the control libraries use, taken from the control PSI, so called and background events are anchored the same way. Features: the pyrimidine fraction in two windows upstream of the AG, the longest pyrimidine run, the number of purine interruptions, and the distance to the nearest competing AG, excluding the event's own second acceptor.

Two backgrounds: every other interpretable event of the contrast, and a subset matched to the called events on coverage, since a weak tract and a low read count both mark a poorly used splice site. Mann-Whitney with a label permutation p value and a rank-biserial effect size; Benjamini-Hochberg across contrasts within one feature and one background. No new dependency; the environment has no scipy.

Windows are keyed by genomic interval, so the 763 thousand rows across 17 contrasts need 34 thousand sequence extractions. The rule fails when under 90 percent of the scored windows end in AG, the signature of an off-by-one anchor or a strand error.

## Consequences

The prediction is not supported. Called events sit on slightly weaker tracts than background for most contrasts, including G241ter, a truncation, over 427 events at rank-biserial -0.17, and K700E at -0.03 over 363 events, the edit whose mutant structure shows the largest tract displacement. The largest deficits, L544P at -0.53 over 11 events and R739G at -0.32 over 37, are on the contrasts with the fewest calls. Coverage matching removes about half the deficit. On the competing-AG feature K700E and W658C go the other way from the rest.

So the edits do not act by selecting introns with weak tracts. The affinity claim of Zhang et al., about binding, is untested here, and so is the branch point itself, which needs experimental branch points.

Section 10 of `sf3b1_structure.html` carries this, and section 6 states that its correlation is close to circular.
