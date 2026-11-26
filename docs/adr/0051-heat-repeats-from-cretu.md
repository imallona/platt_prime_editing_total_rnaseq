# ADR 0051: HEAT repeats from Cretu et al. 2016, hotspot region H4 to H7

Status: accepted
Date: 2026-11-26

Supersedes the repeat assignment of ADR 0029 and the region bounds of ADR 0040.

## Context

Three definitions of the SF3B1 hotspot region were in use:

- `sf3b1.windows.heat_4_8: [643, 840]` in the config, taken from UniProt. UniProt annotates 11 repeats, so its repeats 4 to 8 are not the H4 to H8 of the structure papers. The structure tables and reports grouped edits with it.
- 605 to 797, H4 to H8 of the 20 repeats paired from the helices of PDB 9K1R by `sf3b1_heat_repeats.py`. Figure 3g and Figure 4 used it.
- 605 to 797 and 802 to 965 written as numbers in `expression_splicing.Rmd`, and 643 to 840 in `cohort_comparison.Rmd`.

The manuscript Methods quoted 643 to 840 as repeats 4 to 8 "following Cretu et al.", which Alessio found not to match Cretu's ranges. The residue ranges of the helix pairing are not published anywhere, so they cannot be cited.

Cretu et al. 2016 (Mol Cell 64:307-319, doi:10.1016/j.molcel.2016.08.036) print the range of each of the 20 repeats over the alignment of Supplemental Data S1, panel D. The ranges are contiguous: a linker between two repeats is counted with a repeat.

The papers disagree on the extent of the hotspot region. Cretu et al. write that 33 of more than 40 cancer residues cluster in H4 to H7, and also name H5 to H8 and H4 to H8. Zhang et al. 2023 (Genes Dev 37:968) use H4 to H7, residues 606 to 756. Seiler et al. 2018 (Cell Rep 23:282) use HDs 4 to 8 and 9 to 12. No edit of this dataset is in H8, and the one H8 variant of the screen library, E802D, has no effect.

## Decision

The repeats are those of Cretu et al. 2016, Supplemental Data S1, in the tracked table `config/sf3b1_heat_repeats_cretu2016.tsv` (`structure.heat_repeats` in the config):

| Repeat | Residues | Repeat | Residues |
|---|---|---|---|
| H1 | 491-527 | H11 | 886-921 |
| H2 | 528-567 | H12 | 922-967 |
| H3 | 568-605 | H13 | 968-1012 |
| H4 | 606-640 | H14 | 1013-1051 |
| H5 | 641-681 | H15 | 1052-1089 |
| H6 | 682-720 | H16 | 1090-1124 |
| H7 | 721-758 | H17 | 1125-1165 |
| H8 | 759-802 | H18 | 1166-1204 |
| H9 | 803-845 | H19 | 1205-1242 |
| H10 | 846-885 | H20 | 1243-1276 |

Residues 1277 to 1304 are the anchor and belong to no repeat.

- The hotspot region is H4 to H7, residues 606 to 758, labelled "HEAT 4-7". H9 to H12, residues 803 to 967, stays "HEAT 9-12".
- Every report and script reads the repeats from the table. `sf3b1.windows.heat_4_7: [606, 758]` replaces `heat_4_8`, and a test holds it equal to the span of the H4 to H7 rows.
- The placement and mutant tables name the repeat of each residue from the table (H1 to H20) in the column `region`, which had the 11 repeats of UniProt. The column `heat_4_8` is now `heat_4_7`, and `rmsd_heat_4_8_A` is `rmsd_heat_4_7_A`.
- `sf3b1_heat_repeats.py` and its rule are deprecated as the source. They stay as a check of the published ranges against a structure, and no rule reads their output.

## Agreement with the helix pairing on 9K1R

Over H1 to H19, residues 491 to 1242:

- repeat starts differ by 1.4 residues on average and at most 3, repeat ends by 3.4 on average and at most 8;
- 679 of 752 residues (90%) are in the same repeat, 55 are in a repeat for Cretu et al. and in a linker of the pairing, 18 are in the neighbouring repeat, all at a boundary;
- L833, E902 and R957 are in H9, H11 and H12 in both, as in Seiler et al. 2018.

## Consequences

- Figure 3g and the Figure 4 strip: the label changes to HEAT 4-7 and the shaded window from 605-797 to 606-758. The edits of the group are the same nine: N626D, I641I, W658C, K666R, K700E, A708V, R739G, K741E, L747W.
- Displays by repeat: I641I is in H5; the pairing had it in the linker between H4 and H5.
- Structure tables and the reports grouping edits with the config window (`sf3b1_structure`, `sf3b1_mutant_structures`, `cohort_comparison`, `figure_candidates`, the fallback of `questions`): N626D and I641I join the group, which had seven edits with 643 to 840. The RMSD over the window is taken over 606 to 758.
- The answers of `sf3b1_structure.Rmd` that give counts and distance ranges for the group were rewritten for nine edits from the placement tables of 2026-11-17. The other written answers of the structure and cohort reports were composed with the earlier group and have to be read again after the next run.
- Tables written before this date have the old column names. The structure rules and the reports have to be rerun together; on Euler that is a forced run of those rules, which does not reach the alignments or rMATS.
- Blocks quoting a question as it was asked keep "HEAT 4-8".
