# ADR 0010: measuring the cryptic 3 prime splice sites

Status: accepted
Date: 2026-08-25

## Context

Alsafadi et al. 2016 (Nat Commun 7:10615) placed the SF3B1 cryptic acceptor 10 to 30 nt upstream of the canonical one and traced it to a different branch point. rMATS reports the pair of acceptors for an A3SS event without saying which one gained usage or how far apart they are, so neither the direction nor the distance was available in any report.

Measured on the 2026-08-22 tables at the configured thresholds, K700E has 363 A3SS calls, 192 of which gain the upstream acceptor, and 73 percent of those sit 10 to 30 nt away with a median of 19. G241ter, the nonsense allele, goes the other way: 403 of its 427 calls gain the downstream acceptor and its median shift is 160 nt.

## Decision

Select A3SS calls whose gained acceptor is the upstream one and whose shift falls in a configured window, extract a fixed sequence window around each acceptor, and report logos and an edit clustering built on them.

Direction comes from the sign of `IncLevelDifference`, since rMATS scores A3SS by inclusion of the long exon, so a positive difference is the upstream acceptor gaining.

The window is anchored on the first exonic base rather than on the exon boundary as rMATS reports it, and `bedtools getfasta -s` returns it in transcript orientation. The acceptor AG then lands at the same offset in every row whatever the strand, which turns a coordinate or strand error into a measurable AG rate rather than a shifted logo. `acceptor_windows.py` fails the rule when the cryptic or canonical rate falls below 0.9, the same guard `allele_fraction.py` uses on its reference base.

The window is 50 nt upstream and 5 into the exon. The branch point sits 20 to 40 nt from a 3 prime splice site and the polypyrimidine tract lies between it and the AG.

Two comparison sets are extracted alongside the cryptic acceptor: the canonical acceptor of the same events, and the upstream acceptors of tested but uncalled events in the same shift range. A logo of 3 prime splice sites looks alike whatever the biology, so a single panel would show the generic consensus and nothing else.

## Consequences

Seven edits clear a 10 event floor: K700E 140, W658C 88, K741E 47, L747W 31, N626D 17, R739G 14, K666R 12. The rest have too few events for a position frequency matrix and are reported as counts only. The clustering rests on matrices whose evidence differs by an order of magnitude between edits.

Events outside the shift window are excluded as a different phenotype without being tested, so nothing in this report bounds the SF3B1 signature to 10 to 30 nt. `splicing_rmats.html` carries the full distribution.

The logos show base composition, which is weaker than running a branch point model over the same sequences. Reproducing Alsafadi's branch point claim needs that model.

## Alternatives

Lifting the PSI floor for these events was considered and rejected: the floor removes acceptors that are never used in any library, which is what a cryptic site is not.
