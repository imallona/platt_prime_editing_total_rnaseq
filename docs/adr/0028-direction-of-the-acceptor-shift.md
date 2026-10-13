# ADR 0028: acceptor shift direction

Status: accepted
Date: 2026-09-04

## Context

The cryptic acceptor selection and the junction level table kept upstream gains only, so neither could show a downstream shift. HEAT 9-12, where G915R is, is reported to shift acceptors downstream into the exon. The sign of the rMATS inclusion difference gives the direction; a cryptic gain also needs the gained site absent from the annotation. Over all shift distances the direction split mixes phenotypes: the hotspot edits' downstream events have median shifts of 60 to 100 nt, which are alternative exons.

## Decision

- `acceptor_direction.py` writes every called A3SS event per contrast with direction, shift, 10 to 30 nt window membership, and annotation of the gained and the lost acceptor. The summary counts upstream and downstream gains in the window, novel gains separately.
- GTF to rMATS convention: lost acceptors matched to the annotation at offsets -3 to +3, per strand. The script stops unless the mode is at zero and above the next offset.
- The hit rate is reported per contrast and is uninformative (47 percent plus strand, 49 minus): `--novelSS` builds events from observed junctions, and half the lost acceptors are novel.
- `junction_stats.py` also keeps minor acceptors 5 to 50 nt downstream of the major one, with a `direction` column. `alignment_qc.html` draws downstream usage per library beside upstream.
- Counts are untested: the edits in question have 10 and 3 window events.

## Consequences

2026-08-22 tables, configured thresholds, inside the window:

- HEAT 4-8 edits gain upstream in 76 to 88 percent of events. K700E: 140 upstream, 26 downstream, 99 of the 140 onto novel sites.
- G915R: 10 events, 9 downstream, 1 of them novel. A1076V: 3, all downstream, 1 novel. Mostly between annotated acceptors.
- About half the lost acceptors are unannotated, so novel gain and annotated loss are both reported per event.
- Over all shift distances G241ter has 403 downstream events against 24 upstream, median shift 260 nt.
- `competing_acceptors.tsv` roughly doubles. `acceptor_rmats_overlap.py` filters on the sign and is unchanged.
