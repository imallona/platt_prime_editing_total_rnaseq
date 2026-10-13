# ADR 0010: Cryptic 3 prime splice site sequences

Status: accepted
Date: 2026-08-25

## Context

Alsafadi et al. 2016 (Nat Commun 7:10615) placed the SF3B1 cryptic acceptor 10 to 30 nt upstream of the canonical one, from a different branch point. rMATS reports neither the acceptor gaining usage nor the distance.

On the 2026-08-22 tables, 192 of K700E's 363 A3SS calls gain the upstream acceptor, 73 percent of them 10 to 30 nt away (median 19). In G241ter, the nonsense allele, 403 of 427 gain the downstream acceptor (median shift 160 nt).

## Decision

- A3SS calls gaining the upstream acceptor within a configured shift window are selected. A fixed sequence window per acceptor is extracted for logos and an edit clustering.
- Direction: the sign of `IncLevelDifference`. Positive is an upstream gain, because rMATS scores inclusion of the long exon.
- Window: 50 nt upstream and 5 into the exon, anchored on the first exonic base, in transcript orientation (`bedtools getfasta -s`). The branch point is 20 to 40 nt from a 3 prime splice site.
- `acceptor_windows.py` fails the rule when the cryptic or canonical AG rate is below 0.9, as `allele_fraction.py` does on its reference base.
- Comparison sets: the canonical acceptor of the same events, and the upstream acceptors of tested, uncalled events in the same shift range.
- The PSI filter is kept. It excludes no cryptic site.

## Consequences

- Seven edits have 10 or more events: K700E 140, W658C 88, K741E 47, L747W 31, N626D 17, R739G 14, K666R 12. The rest are counts only.
- Events outside the shift window are untested, so the report does not show that the signature is confined to 10 to 30 nt. `splicing_rmats.html` has the full distribution.
- Logos show base composition. The branch point claim needs a branch point model.
