# ADR 0008: Following and departing from the rMATS-turbo protocol

Status: proposed, being revisited
Date: 2026-08-21

## Context

Wang et al. 2024, Nature Protocols 19:1083-1104, https://doi.org/10.1038/s41596-023-00944-2, is the reference protocol for rMATS-turbo, written by its authors. The published SF3B1 studies this project compares itself against all used rMATS-turbo, so a departure from the protocol is a departure from the numbers we are trying to be comparable with. This record says which departures are deliberate and which were faults, so a reader of the results does not have to reconstruct the reasoning from the shell commands.

## Followed

`--anchorLength` is left at 1, the protocol's own recommendation, which uses every junction-spanning read rather than discarding those with a short overhang. A cryptic 3 prime acceptor 10 to 30 nt from the canonical one is exactly a short-overhang junction.

`--variable-read-length` with `--readLength 125`, the length every library carries. Eight libraries were topped up at 150 nt and the flag admits their reads. Effective length normalisation is a ratio, so read length largely cancels from PSI; ADR 0002 and the read length section of `docs/plan.md` carry the rest of that argument.

`--libType fr-firststrand`, from `strandedness` in the config, which `infer_strandedness` measures rather than assumes.

`--novelSS` on. Mutant SF3B1 activates unannotated splice sites, which is what the protocol names this flag for.

Pre-aligned BAMs rather than letting rMATS call STAR, which the protocol also recommends, so the alignment stays under the workflow's control.

rMATS-turbo from bioconda in its own environment, as in the protocol's equipment setup.

## Departures, deliberate

`--cstat 0.05` against the protocol default 0.0001. The default null is that |dPSI| exceeds 0.0001, meaning any difference at all, and the protocol then applies a `|dPSI| >= 0.05` filter to the point estimate afterwards. Those are different operations, and the difference is what ADR 0007 measures on the control-against-control contrast. The value comes from the sweep recorded there, not from preference.

FDR 0.05 and `|dPSI| >= 0.1` against the protocol's 0.01 and 0.05, plus a read support requirement the protocol does not have. Chosen against the `chr10_vs_chr6a` contrast, whose answer is known to be near zero, rather than against a convention. ADR 0007.

Multi-sample pooled two-pass STAR against the protocol's per-sample `--twopassMode Basic`. Under per-sample two-pass an edited library builds a second-pass index containing its own cryptic junction while the control library does not, so the comparison is biased in the direction of the hypothesis. Pooling the first-pass junctions across all libraries removes the asymmetry. This is the one place where the protocol's recipe, written for a general two-group comparison, is wrong for this design.

## Departures that were faults

These are corrected in the same change that files this record.

`--task both` was run once per contrast. With 17 contrasts across two read sets that is 34 rMATS runs, each re-preparing its 9 BAMs, so the 6 intergenic control libraries were prepared 34 times. The protocol's prep and post split exists for this. Prep now runs once per library and read set, and each contrast is a post step over the shared `.rmats` files.

The event set differed between contrasts. With `--novelSS` on, each run discovers its events from its own 9 BAMs, so an event absent from one contrast's table can mean it was never enumerated rather than that it was tested and not significant. Every cross-contrast statement rests on this: the sharing report, the A3SS share per variant, and the comparison of variants inside and outside the HEAT repeats. One post step over all libraries now fixes the event set, and `--fixed-event-set` points every contrast at it.

`--tmp` pointed at `$TMPDIR`, which the scheduler deletes when the job ends, so `[datetime]_read_outcomes_by_bam.txt` was lost every run. That file counts the reads rMATS could not use and why. It is kept now.

Soft-clipped alignments were discarded silently. STAR runs with its default `--alignEndsType Local`, which soft-clips, and rMATS drops clipped reads unless `--allow-clipping` is given. The protocol avoids the question by aligning with `--alignEndsType EndToEnd`. Changing the aligner would re-run every alignment, so `--allow-clipping` is passed instead, and the read outcome files now record how many reads it recovers.

Events near-constitutive in both groups were not filtered. The protocol drops events whose mean PSI is below 0.05 or above 0.95 in both groups, because a two-read wobble at PSI 0.99 produces a large apparent dPSI. `collect_rmats.py` filtered on FDR, dPSI and read support but not on this.

The filter is written but `psi_floor` defaults to 0, which is a departure from the protocol in the other direction. Two group means inside [0.95, 1] differ by at most 0.05, so at |dPSI| 0.1 the filter cannot remove an event the deltaPSI cut would keep; all it changes is the number of tests corrected across. Measured on the cstat 0.0001 tables at 20 reads, it removes about 80 percent of the A3SS and SE tests, and the threshold loosens enough to take K700E A3SS from 177 calls to 231 and the control against control contrast from 6 to 33. The extra power is spent mostly on clone to clone differences. It is swept in the calibration grid and read against the control count like every other threshold, rather than adopted because the protocol names it.

## A departure the protocol does not recommend

The protocol's step 4 selects events by rMATS' own FDR and then applies the coverage filter. Those two operations are in the wrong order. rMATS runs Benjamini-Hochberg over every event it could form counts for, most of which carry too few reads to be interpretable, and subsetting afterwards does not give a set whose FDR is controlled at the stated level. The correct form of the same idea is independent filtering: drop the events that lack coverage first, then run Benjamini-Hochberg over what remains. Coverage is independent of the p-value under the null, which is the condition that makes the filter admissible.

The direction of the change is not the obvious one. Removing events shrinks the number of tests, which by itself loosens the threshold, but the events being removed are enriched for small p-values: a low coverage event tested against a near-zero null reaches a small p-value on a handful of reads, which is what ADR 0007 measured. Removing that mass moves the surviving events to much lower ranks, and the threshold at rank k is stricter, not looser.

Measured on the tables from the cstat 0.0001 run, at FDR 0.05, |dPSI| 0.1 and 20 informative reads per replicate, with Benjamini-Hochberg recomputed over the supported events:

| contrast | rMATS FDR | recomputed | control as percent of the edit, before and after |
|---|---|---|---|
| G241ter | 1764 | 1788 | 10.3, 2.7 |
| K700E | 523 | 444 | 34.8, 11.0 |
| W658C | 266 | 202 | 68.4, 24.3 |
| K666R | 143 | 79 | 127.3, 62.0 |
| P363P | 80 | 3 | 227.5, none left to compare |
| chr10 vs chr6a | 182 | 49 | |

The control against control contrast falls from 35 percent of the K700E count to 11 percent, and the synonymous P363P falls from 80 calls to 3. Both are comparisons whose answer should be near zero, so the recomputation separates signal from floor about three times better across the whole set.

Those numbers are from the cstat 0.0001 tables, which is what the local copy holds; the current reports use the cstat 0.05 run. The ordering of the operations is wrong at any cstat, but the size of the gain has to be re-measured, and ADR 0007 picked its cstat and read threshold against rMATS' FDR. That calibration has to be redone on top of the corrected one.

## Companion tool

The protocol plots rMATS output with rmats2sashimiplot and pins 2.0.4. `workflow/envs/sashimi.yaml` takes 4.0.0. 2.0.4 is python 2 source and needs its own `2to3.sh` run before it imports under python 3; 4.0.0 is python 3 and is on bioconda, which the protocol predates. The command line arguments this workflow uses are the same in both.

## Left as it is

JCEC tables are written and not read. JC counts junction-spanning reads only; JCEC adds reads inside the exon body. For a 3 prime splice site shift the junction reads are the measurement and the exon body reads dilute it, so JC is the right table here. The JCEC files are kept because retained introns are read differently, and dropping them would mean another rMATS run to get them back.

`--paired-stats` does not replace the primary test. The replicate index is a preparation plate shared across all 18 conditions (ADR 0006), so PAIRADISE is applicable in principle and the protocol recommends it for paired replicates. It needs equal group sizes, and each edited condition is tested against all 6 intergenic libraries rather than 3. Pooling both intergenic controls is the decision ADR 0002 records and it is not up for revision, so the primary test stays unpaired 3 against 6.

Where PAIRADISE does fit is the 3 against 3 sub-contrasts, each edit against chr10 alone and against chr6a alone, which are paired by plate. Those run as a diagnostic alongside the pooled test: agreement says the plate effect is not carrying the result, disagreement says it is. That takes the protocol's recommendation as far as the design allows without giving up the pooled control.

## Consequences

The splicing stage has to be re-run once, and its results are not comparable with the 2026-08-13 tables. The event set becomes shared, so a zero in a contrast means tested and not significant rather than possibly not enumerated.

Prep runs 61 times instead of 306. rMATS matches a prep file to a post step by the BAM path it recorded, and 46 of the 53 libraries were sequenced in one pool only, so their `all_reads` and `reads_125nt` paths are the same file and one prep serves both. Only the 8 topped up libraries need a second.

The event-level FDR changes, so `collect_rmats.py` and `workflow/report/rmats.R` both recompute it and both have to change together, as ADR 0007 already requires of the coverage rule they share.

The shared event set is larger than any single contrast's was, because `--novelSS` discovery now runs over all 53 libraries at once. More events are tested per contrast, so the multiple-testing correction is stricter and the counts will fall even where nothing else changed. That is the price of the zeros meaning what they say.
