# ADR 0026: the junction level acceptor readout against rMATS A3SS

Status: accepted
Date: 2026-09-04

## Context

Two readouts of a shifted 3 prime splice site are in this workflow. rMATS tests A3SS events, which are two acceptors sharing a donor inside its transcriptome-derived event set, and reports a dPSI with an FDR per event. `junction_stats.py` reads the STAR SJ files and reports, per library, the share of a donor's reads that the upstream acceptor took, over every competing pair, with no test.

`alignment_qc.Rmd` asserted that rMATS does not cover these pairs. That was an argument, not a measurement, and the manuscript question is whether the second readout adds anything to the first.

The two use different coordinates. STAR writes the first and last intron base; rMATS writes the exon start 0-based and the exon end. The constant relating them differs by strand, and getting it wrong returns an overlap of zero, which reads as two methods disagreeing rather than as an off-by-one.

## Decision

`acceptor_rmats_overlap.py` counts the overlap on coordinates, in both directions, and measures the offset rather than assuming it.

The offset is found by counting matches at every value in a small range, per strand, and taking the mode. The script refuses when no offset matches more sites than the next one, since that means the two tables are not describing the same coordinates and the counts would be noise. The full offset table is written, so a convention that changes upstream shows as a shifted mode.

Forward: how many of the acceptors rMATS called are also a junction level pair. Reverse: how many junction level pairs in the shift window sit on an acceptor rMATS tested as A3SS, interpretable rather than called, since the question is what rMATS looked at.

## Consequences

Measured on the 2026-08-26 configured set: offset 0 on the plus strand, matching 155 sites against 5 for the next best, and offset 2 on the minus strand, 143 against 5. Both modes are unambiguous.

298 of 347 rMATS cryptic acceptors, 86 percent, are also a junction level pair. The junction level readout contains what rMATS finds.

19,465 of the 25,924 junction level pairs in the 10 to 30 nt window, 75 percent, sit on an acceptor rMATS tested as A3SS. The other 6,459 are outside its event set and rMATS never looks at them.

Both readouts belong in the manuscript and they are not substitutes. rMATS carries a per-event test. The junction level readout carries a per-library usage fraction on every pair, including the quarter rMATS does not test and including the annotated sites a novel junction count cannot see.

The forward number falls as the thresholds loosen, 86 percent at the configured set, 83 at permissive and 74 at exploratory, because a looser rMATS call admits events with too few reads for the junction table's own floor.
