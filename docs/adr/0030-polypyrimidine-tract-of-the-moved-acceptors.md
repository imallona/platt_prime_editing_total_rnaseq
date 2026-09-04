# ADR 0030: the polypyrimidine tract under the acceptors each edit moves

Status: accepted
Date: 2026-09-04

## Context

ADR 0029 places the edits in the structures, and section 6 of that report correlates each edit's distance to the RNA with its splicing counts. That correlation cannot fail: the edits near the RNA are the seven in the HEAT 4-8 window, which are the published hotspots and were already known to be the strong ones. It describes the data; it is not evidence for a mechanism.

Zhang et al. 2025 (Nucleic Acids Res, gkaf759) give a claim that can fail. They report that K700E and R625H push the polypyrimidine tract 3' of the branch point away from the mutated face of the HEAT solenoid, weakening RNA binding. If the edits here act that way, the introns whose 3' splice site moves should be the ones whose tract is weakest to begin with, and the effect should be largest for the edits that touch the tract in 9K1R.

## Decision

`acceptor_tract.py` measures the tract under the acceptor each contrast disturbs and tests it against the acceptors the same contrast tests and leaves alone.

The scored site is the acceptor the control libraries use, taken from the control PSI rather than from the call, so a called event and a background event are anchored the same way. Features are the pyrimidine fraction in two windows upstream of the AG, the longest uninterrupted pyrimidine run, the number of purine interruptions, and the distance to the nearest competing AG. That last one leaves out the event's own second acceptor, which every A3SS event has by construction and which would otherwise be counted as a competitor in most rows.

Two backgrounds: every other interpretable event of the contrast, and a subset of those matched to the called events on coverage, since a weak tract and a low read count both mark a poorly used splice site. The test is Mann-Whitney with a label permutation p value and a rank-biserial effect size, Benjamini-Hochberg across contrasts within one feature and one background. No new dependency; the environment has no scipy.

Windows are named by their genomic interval rather than by event, so the 763 thousand rows across 17 contrasts need 34 thousand sequence extractions.

The rule fails when under 90 percent of the scored windows end in AG, which is what an off-by-one anchor or a strand error looks like.

## Consequences

The prediction is not supported. Called events sit on slightly weaker tracts than background events for most contrasts, but the deficit is generic rather than specific to the edits that touch the tract: it is present for G241ter, a truncation, over 427 events at rank-biserial -0.17, and it is -0.03 for K700E over 363 events, the edit whose own mutant structure shows the largest displacement of the tract. The largest deficits, L544P at -0.53 over 11 events and R739G at -0.32 over 37, sit on the contrasts with the fewest calls. Coverage matching removes about half of what is there. On the competing-AG feature K700E and W658C go the other way from the rest.

What that rules out is the simple version: the edits do not act by selecting introns with weak tracts. It does not touch the affinity claim in Zhang et al., which is about binding rather than about which introns respond, and it does not test the branch point itself, which would need experimental branch points rather than the geometry these features measure.

Section 10 of `sf3b1_structure.html` carries this, and section 6 now says in the text that its own correlation is close to circular.
