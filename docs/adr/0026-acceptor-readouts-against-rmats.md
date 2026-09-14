# ADR 0026: junction level acceptor readout and rMATS A3SS

Status: accepted
Date: 2026-09-04

## Context

Two readouts measure a shifted 3 prime splice site here. rMATS tests A3SS events, two acceptors sharing a donor within its transcriptome-derived event set, with a dPSI and an FDR per event. `junction_stats.py` reads the STAR SJ files and reports, per library, the share of a donor's reads going to the upstream acceptor, over every competing pair, untested. `alignment_qc.Rmd` stated, unmeasured, that rMATS does not cover these pairs. The coordinates also differ: STAR writes the first and last intron base, rMATS the 0-based exon start and the exon end, with a strand-dependent constant. A wrong constant gives an overlap of zero.

## Decision

`acceptor_rmats_overlap.py` counts the overlap on coordinates in both directions and measures the offset. It counts matches at every offset in a small range, per strand, and takes the mode. It stops when no offset matches more sites than the next. The full offset table is written, so an upstream convention change shows as a shifted mode.

Forward: rMATS called acceptors that are also a junction level pair. Reverse: junction level pairs in the shift window on an acceptor rMATS tested as A3SS, interpretable rather than called.

## Consequences

On the 2026-08-26 configured set the offset is 0 on the plus strand, 155 sites against 5 for the next, and 2 on the minus strand, 143 against 5.

298 of 347 rMATS cryptic acceptors, 86 percent, are also a junction level pair. 19,465 of the 25,924 junction level pairs in the 10 to 30 nt window, 75 percent, sit on an acceptor rMATS tested as A3SS; the other 6,459 are outside its event set.

rMATS carries a per-event test. The junction level readout carries a per-library usage fraction on every pair, including the quarter rMATS does not test and the annotated sites a novel junction count misses.

The forward share falls as the thresholds loosen: 86 percent configured, 83 permissive, 74 exploratory. A looser rMATS call includes events below the junction table's read threshold.
