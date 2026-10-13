# ADR 0026: junction level acceptor readout and rMATS A3SS

Status: accepted
Date: 2026-09-04

## Context

Two readouts measure a shifted 3 prime splice site:

- rMATS A3SS events: two acceptors sharing a donor within its transcriptome-derived event set, with a dPSI and an FDR.
- `junction_stats.py`: from the STAR SJ files, per library and competing pair, the untested fraction of a donor's reads at the upstream acceptor.

`alignment_qc.Rmd` stated, unmeasured, that rMATS does not cover these pairs. STAR writes the first and last intron base, rMATS the 0-based exon start and the exon end. A wrong strand-dependent constant gives zero overlap.

## Decision

- `acceptor_rmats_overlap.py` counts the coordinate overlap in both directions.
- Offset: mode of the matches over a small range, per strand. The script stops unless the mode exceeds the next offset, and writes the full offset table.
- Forward: rMATS called acceptors that are also a junction level pair.
- Reverse: junction level pairs in the shift window on an acceptor tested by rMATS as A3SS, called or uncalled.

## Consequences

2026-08-26 configured set:

- Offset 0 on the plus strand (155 sites, next 5), 2 on the minus (143, next 5).
- Forward: 298 of 347 rMATS cryptic acceptors, 86 percent. 83 permissive, 74 exploratory: looser calls include events below the junction table's read threshold.
- Reverse: 19,465 of 25,924 pairs in the 10 to 30 nt window, 75 percent. The other 6,459 are outside the rMATS event set.
- The junction level readout adds a per-library usage fraction on every pair, including the untested quarter and the annotated sites missed by a novel junction count.
