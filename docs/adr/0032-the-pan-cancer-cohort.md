# ADR 0032: pan-cancer cohort

Status: accepted
Date: 2026-09-07

## Context

The literature analysis had two cohorts, each one tumour type with one hotspot residue group: uveal melanoma (R625 and K666) and CLL (K700E). Neither shows how common the 16 edited residues are, or whether a residue behaves the same across tissues.

Seiler M, Peng S, Agrawal AA, et al. Somatic mutational landscape of splicing factor genes and their functional consequences across 33 cancer types. Cell Rep 23:282-296 (2018), https://doi.org/10.1016/j.celrep.2018.01.088.

- Table S2, mutation catalogue: 302 SF3B1 calls in 268 patients, with tumour type, residue and amino acid change, over 12 tumour types with enough SF3B1 patients to count.
  - Residues: 625 with 22 calls, 700 with 17, 666 with 8, 902 with 7, then 740, 741, 957 and 315 with 5 each, and 194 further positions, 156 seen once.
  - Tumour types: UCEC 61 SF3B1 calls, SKCM 35, BLCA 26, COAD 22, BRCA 21, UVM 18, LUAD 15, LUSC 14, STAD 14, LIHC 11, LAML 9 and KIRP 8.
- Table S3, junction call set: 4343 rows over eight comparisons of five splicing factors. The one SF3B1 comparison is E902K against wild type in bladder carcinoma: 134 junctions, all with a positive log ratio (gained in the mutant only). E902K is in HEAT 9-12 and in no library here.

## Decision

- Seiler is a third cohort, `pancan`, split by table.
- Mutation catalogue: SF3B1 calls by residue and tumour type, with the 16 edited residues placed against them. The report reads the calls with the single mutator flag, 241 patients of 268: several calls in one patient cannot be attributed to one residue. One stomach tumour has five calls, a hypermutator.
- Junction set: per source, the fraction of gained acceptors upstream of their competing acceptor, with a Wilson interval, and Fisher tests for the contrasts named by the design.
- Direction is comparable between a short read tumour pipeline, nanopore reads and rMATS: the side of the competing acceptor follows from geometry.
- No PSI, dPSI or event count is compared across sources. The CLL analysis reads only the sign of its published dPSI.
- Gain: the pan-cancer and CLL tables name the gained junction. In uveal melanoma a pair counts when the minor acceptor rises by at least `literature.min_delta_psi`, 0.1, in mutant over wild type tumours.
- Pipeline direction bias: 1492 called acceptor pairs from four other splicing factors in the pan-cancer table. The other sources have no matched background and are read as proportions.
- Pair: two junctions sharing a donor and differing at the acceptor. Event class flags are unused: a junction can be an alternative 3 prime site against one canonical partner and an alternative 5 prime site against another. The rule fails unless every row flagged alternative 3 prime yields a donor-sharing partner.
- Coordinates stay GRCh37: direction and shift distance do not depend on the assembly, and nothing is compared by position.
- Left out:
  - the 10 to 30 nt window on the Seiler junctions: shifts run from 4 to 55240 nt, median 769, so the window would select on the answer;
  - the join of catalogue and junction set: the junction comparison has 7 patients;
  - any frequency claim without a second source: TCGA has no CLL and no MDS cohort.

## Consequences

The direction follows the mutation and separates the two hotspots. Gains upstream:

- HEAT 4-8 edits here: 82 percent of 403 window pairs, 76 to 88 percent across the six edits with at least ten pairs.
- Uveal melanoma: 71 percent at R625, 68 percent at K666. CLL: 88 percent at K700E.
- E902K: 33 percent of 49 pairs. Four other splicing factors, same pipeline: 50 percent of 1492.
- HEAT 9-12 edits here, as E902K: G915R 10 percent, A1076V 0 percent.

Seven of the 16 edited residues are mutated in no patient: T358, P363, I641, W658, R739, L747 and G915. The allele often differs: all 17 calls at K700 are K to E, as in the edit, none of the 8 at K666 is K to R, and 1 of 4 at N626 is N to D.

`uv_cll_comparison` is renamed `cohort_comparison`, with the rule, the report index entry, the README and the three slurm scripts. ADR 0017 and ADR 0023 keep the old name.

The report renders on a laptop; both supplements are direct downloads.
