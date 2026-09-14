# ADR 0032: pan-cancer cohort

Status: accepted
Date: 2026-09-07

## Context

The literature analysis had two cohorts, uveal melanoma and CLL, each one tumour type with one hotspot residue group: R625 and K666 in uveal melanoma, K700E in CLL. Neither gives how common any of the 16 edited residues is, or whether a residue behaves the same in different tissues.

Seiler M, Peng S, Agrawal AA, et al. Somatic mutational landscape of splicing factor genes and their functional consequences across 33 cancer types. Cell Rep 23:282-296 (2018), https://doi.org/10.1016/j.celrep.2018.01.088. Two supplementary tables carry SF3B1 data. Table S2 is a mutation catalogue: 302 SF3B1 calls in 268 patients, with tumour type, residue and amino acid change. Residues: 625 with 22 calls, 700 with 17, 666 with 8, 902 with 7, then 740, 741, 957 and 315 with 5 each, over a tail of 194 distinct positions, 156 seen once. Tumour types: UCEC 61 SF3B1 calls, SKCM 35, BLCA 26, COAD 22, BRCA 21, UVM 18, LUAD 15, LUSC 14, STAD 14, LIHC 11, LAML 9 and KIRP 8. Table S3 is a junction call set, 4343 rows over eight comparisons of five splicing factors; the one SF3B1 comparison is E902K against wild type in bladder carcinoma, 134 junctions, all with a positive log ratio, so junctions gained in the mutant only. Table S2 covers 12 tumour types with enough SF3B1 patients to count; Table S3 covers one tumour type and one residue, E902K in HEAT 9-12, which no library here carries.

## Decision

Seiler is a third cohort, `pancan`, split by table.

The mutation catalogue gives SF3B1 calls by residue and tumour type, with the 16 edited residues placed against them. Every call carries a single mutator flag and the report reads the flagged ones, 241 patients of 268, since a patient with several calls cannot be attributed to one residue. One stomach tumour carries five calls, a hypermutator.

The junction set feeds a direction profile over every source: per source, the fraction of gained acceptors upstream of the acceptor they compete with, with a Wilson interval, and Fisher tests for the contrasts the design names. Direction is comparable between a short read tumour pipeline, nanopore reads and rMATS, since the side of the competing acceptor follows from geometry. Magnitudes are not pooled: no PSI, dPSI or event count is compared across sources, and the CLL analysis reads only the sign of its published dPSI.

A gain is defined per source. The pan-cancer and CLL tables name the gained junction; in uveal melanoma a pair counts when the minor acceptor rises by at least `literature.min_delta_psi`, 0.1, in mutant over wild type tumours.

The pan-cancer table holds 1492 called acceptor pairs from four other splicing factors through the same pipeline, which measures that pipeline's direction bias. The other sources have no matched background and are read as proportions.

A pair is two junctions sharing a donor and differing at the acceptor. The event class flags are not used, since a junction can be an alternative 3 prime site against one canonical partner and an alternative 5 prime site against another. Every row flagged alternative 3 prime must yield a donor-sharing partner, or the rule fails.

Coordinates are GRCh37, not lifted over, since direction and shift distance do not depend on the assembly and nothing is compared by position.

Left out: the 10 to 30 nt window on the Seiler junctions, whose shifts run from 4 to 55240 nt with a median of 769, so the window would select on the answer; the join of catalogue and junction set, since the junction comparison rests on 7 patients; and any frequency claim without a second source, since TCGA has no CLL and no MDS cohort.

## Consequences

The direction profile separates the two hotspots. The HEAT 4-8 edits here gain upstream in 82 percent of 403 window pairs, 76 to 88 percent across the six edits with at least ten pairs. Uveal melanoma gives 71 percent at R625 and 68 percent at K666, CLL 88 percent at K700E. E902K gives 33 percent of 49 pairs, and the four other splicing factors of the same pipeline 50 percent of 1492, so the direction follows the mutation. This project's HEAT 9-12 edits agree with E902K: G915R 10 percent and A1076V 0 percent upstream.

Seven of the 16 edited residues are mutated in no patient of this cohort: T358, P363, I641, W658, R739, L747 and G915. Where a residue is mutated the allele often differs: all 17 calls at K700 are K to E, matching the edit, none of the 8 at K666 is K to R, and 1 of 4 at N626 is N to D.

`uv_cll_comparison` is renamed `cohort_comparison`, with the rule, the report index entry, the README and the three slurm scripts. ADR 0017 and ADR 0023 keep the old name.

The report renders on a laptop; both supplements are direct downloads.
