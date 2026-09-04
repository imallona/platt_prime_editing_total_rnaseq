# ADR 0028: direction of the acceptor shift

Status: accepted
Date: 2026-09-04

## Context

The cryptic acceptor selection keeps A3SS events whose gained acceptor is upstream of the lost one, the HEAT 4-8 shift toward the branch point. The junction level table kept minor acceptors upstream of the major one only. Neither could show a shift in the other direction.

A second SF3B1 hotspot, HEAT 9-12, is reported to shift acceptors downstream, into the exon. G915R sits in it. Whether the edits outside HEAT 4-8 shift downstream was asked on 2026-09-03 and nothing in the tree could answer it.

The sign of rMATS's inclusion difference names the gained form, which fixes the direction of the shift but not whether the gained site is cryptic. Onto an annotated acceptor a short distance away is alternative splicing between two annotated sites; cryptic needs the gained site absent from the annotation. And at every shift distance the direction split mixes phenotypes: the hotspot edits' downstream events have median shifts of 60 to 100 nt, which are alternative exons.

## Decision

`acceptor_direction.py` writes every called A3SS event per contrast with its direction, its shift, whether it is in the 10 to 30 nt window, and whether the gained and the lost acceptor are in the annotation. The summary counts upstream and downstream gains in the window, novel gains apart.

The coordinate convention between the GTF and rMATS is measured, not assumed: the acceptors the edits move away from are matched against the annotation at every offset from -3 to +3, per strand, and the script refuses unless the mode is at zero and clear of the next offset. The first version checked the hit rate instead, on the premise that rMATS events come from the transcript models and the lost acceptor is therefore annotated. On this data the rate is 47 percent on the plus strand and 49 on the minus, with the mode at zero and nothing at the neighbouring offsets: `--novelSS` builds events from observed junctions, so half the lost acceptors are themselves novel. The rate is reported per contrast; the guard reads the shape.

`junction_stats.py` keeps the mirror window too, minor acceptors 5 to 50 nt downstream of the major one, with a `direction` column. `alignment_qc.html` draws the downstream usage per library beside the upstream one.

No test on the counts. The edits this was asked about have 10 and 3 window events.

## Consequences

On the 2026-08-22 tables at the configured thresholds, inside the window, the HEAT 4-8 edits gain the upstream acceptor in 76 to 88 percent of events, K700E 140 to 26, and 99 of K700E's 140 upstream gains are onto novel sites. G915R has 10 window events, 9 downstream, 1 of them novel. A1076V has 3, all downstream, 1 novel. The downstream shifts in those two edits are mostly between annotated acceptors.

Over all shift distances the split is not readable: G241ter has 403 downstream events against 24 upstream, with a median shift of 260 nt, which is a different phenotype.

About half the acceptors an edit moves away from are unannotated at the configured thresholds, so "novel gain" and "annotated loss" are both reported per event rather than the gained side alone.

`competing_acceptors.tsv` roughly doubles. `acceptor_rmats_overlap.py` filters on the sign and is unchanged.
