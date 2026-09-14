# ADR 0010: Cryptic 3 prime splice site sequences

Status: accepted
Date: 2026-08-25

## Context

Alsafadi et al. 2016 (Nat Commun 7:10615) placed the SF3B1 cryptic acceptor 10 to 30 nt upstream of the canonical one and traced it to a different branch point. rMATS reports the two acceptors of an A3SS event without the one gaining usage or the distance between them.

On the 2026-08-22 tables at the configured thresholds, K700E has 363 A3SS calls; 192 gain the upstream acceptor, and 73 percent of those sit 10 to 30 nt away, median 19. In G241ter, the nonsense allele, 403 of 427 calls gain the downstream acceptor, median shift 160 nt.

## Decision

A3SS calls gaining the upstream acceptor with a shift inside a configured window are selected, a fixed sequence window around each acceptor is extracted, and logos and an edit clustering are built on them.

Direction is the sign of `IncLevelDifference`: rMATS scores A3SS by inclusion of the long exon, so a positive difference is an upstream gain.

The window is anchored on the first exonic base, where rMATS reports the exon boundary, and `bedtools getfasta -s` returns it in transcript orientation. The acceptor AG then sits at the same offset in every row on either strand, and a coordinate or strand error shows as a low AG rate. `acceptor_windows.py` fails the rule when the cryptic or canonical rate falls below 0.9, as `allele_fraction.py` does on its reference base. The window is 50 nt upstream and 5 into the exon: the branch point sits 20 to 40 nt from a 3 prime splice site, with the polypyrimidine tract between it and the AG.

Two comparison sets are extracted: the canonical acceptor of the same events, and the upstream acceptors of tested, uncalled events in the same shift range. A single logo of 3 prime splice sites shows only the generic consensus.

The PSI floor is kept for these events: it removes acceptors unused in every library, which excludes no cryptic site.

## Consequences

Seven edits have 10 or more events: K700E 140, W658C 88, K741E 47, L747W 31, N626D 17, R739G 14, K666R 12. The rest are reported as counts only, too few for a position frequency matrix. The clustering uses matrices whose event counts differ by an order of magnitude.

Events outside the shift window are excluded without testing, so this report does not show that the SF3B1 signature is confined to 10 to 30 nt. `splicing_rmats.html` has the full distribution.

The logos show base composition, weaker evidence than a branch point model on the same sequences, which Alsafadi's branch point claim needs.
