# ADR 0032: the pan-cancer cohort

Status: accepted
Date: 2026-09-07

## Context

The literature arm carried two cohorts, uveal melanoma and CLL, each one tumour type with one hotspot residue group: R625 and K666 in uveal melanoma, K700E in CLL. Neither says how common any of the 16 edited residues is, or whether a residue behaves the same way in different tissues.

Seiler M, Peng S, Agrawal AA, et al. Somatic mutational landscape of splicing factor genes and their functional consequences across 33 cancer types. Cell Rep 23:282-296 (2018), https://doi.org/10.1016/j.celrep.2018.01.088. Two of its supplementary tables carry SF3B1 data, and they are not the same kind of table.

Table S2 is a mutation catalogue: 302 SF3B1 calls in 268 patients, with the tumour type, the residue and the amino acid change. The residues run 625 with 22 calls, 700 with 17, 666 with 8, 902 with 7, then 740, 741, 957 and 315 with 5 each, over a tail of 194 distinct positions of which 156 are seen once. The tumour types run UCEC with 61 SF3B1 calls, SKCM 35, BLCA 26, COAD 22, BRCA 21, UVM 18, LUAD 15, LUSC 14, STAD 14, LIHC 11, LAML 9 and KIRP 8.

Table S3 is a junction call set, 4343 rows over eight comparisons of five splicing factors. Only one is SF3B1: E902K against wild type in bladder carcinoma, 134 junctions. Every one has a positive log ratio, so the table holds junctions gained in the mutant rather than a two-sided call set.

The tumour type stratification the two tables support is not the same. Table S2 covers 12 tumour types with enough SF3B1 patients to count. Table S3 covers one, and one residue, E902K in HEAT 9-12, which no library in this project carries.

## Decision

Add Seiler as a third cohort, `pancan`, and split it by what each table can carry.

The mutation catalogue is the stratified half: SF3B1 calls by residue and tumour type, and the 16 edited residues placed against them. Every call is written with a single mutator flag and the report reads the flagged ones, 241 patients of 268, since a patient with several calls cannot have anything attributed to one residue. One stomach tumour carries five, which is a hypermutator rather than SF3B1 biology.

The junction set feeds a direction profile that spans every source at once. For each source, the fraction of gained acceptors sitting upstream of the acceptor they compete with, with a Wilson interval, and Fisher tests for the contrasts the design names. Direction is the one quantity that survives between a short read tumour pipeline, nanopore reads and rMATS: which side of a competing acceptor the gained one sits on is geometry, not a threshold a caller chose. Magnitudes are not pooled, so no PSI, dPSI or event count is compared across sources. The CLL arm reads the sign of its published dPSI to say which acceptor gained, never its size.

Each source needs a rule for what counts as a gain. The pan-cancer and CLL tables name the gained junction directly. Uveal melanoma does not, so a pair counts there when the minor acceptor rises by at least `literature.min_delta_psi`, 0.1, in the mutant tumours over the wild type ones.

The pan-cancer arm brings its own background. Its table holds 1492 called acceptor pairs from four other splicing factors run through the same pipeline, which measures that pipeline's direction bias directly. The other sources have no matched background and are read as proportions.

A pair is two junctions sharing a donor and differing at the acceptor, which is how this project defines a competing acceptor everywhere else. The event class flags are not the handle: a junction can be an alternative 3 prime site against one canonical partner and an alternative 5 prime site against another, so a row carries several. Every row flagged alternative 3 prime must yield a donor-sharing partner, and the rule fails if one does not.

Coordinates are GRCh37 and are not lifted over. Direction and shift distance do not depend on the assembly, and nothing here is compared by position.

Three things are left out. The 10 to 30 nt window is not applied to the Seiler junctions, whose shifts run from 4 to 55240 nt with a median of 769, so the window would select on the answer. The mutation catalogue is not joined to the junction set, since the junction comparison rests on 7 patients. And the catalogue is not used for a frequency claim without a second source, because TCGA has no CLL and no MDS cohort, which are the two diseases where SF3B1 mutation matters most.

## Consequences

The direction profile separates the two hotspots. The HEAT 4-8 edits of this project gain upstream in 82 percent of 403 window pairs, 76 to 88 percent across the six edits with at least ten pairs. Uveal melanoma gives 71 percent at R625 and 68 percent at K666, CLL 88 percent at K700E. E902K goes the other way at 33 percent of 49 pairs, and the four other splicing factors of the same pipeline sit at 50 percent of 1492, so the direction is a property of the mutation rather than of the caller. This project's own HEAT 9-12 edits agree with E902K: G915R 10 percent and A1076V 0 percent upstream.

The panel covers the tumour residues only in part. Seven of the 16 edited residues are mutated in no patient of this cohort: T358, P363, I641, W658, R739, L747 and G915. Where a residue is mutated the allele often differs. All 17 calls at K700 are K to E, matching the edit exactly, while none of the 8 at K666 is K to R and only 1 of 4 at N626 is N to D.

`uv_cll_comparison` is renamed `cohort_comparison`, since it now holds three cohorts. The rule, the report index entry, the README and the three slurm scripts move with it. ADR 0017 and ADR 0023 keep the old name, which is what they were written against.

The report renders on a laptop. Both supplements are a direct download, the parse takes seconds, and every other input was already local.
