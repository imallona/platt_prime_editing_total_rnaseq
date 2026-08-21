# Analysis plan

SF3B1 prime editing, total RNA-seq, HAP1 cells. This document records what the pipeline does and why, and carries the to-do list at the bottom.

## Experiment

HAP1 clones carrying prime edits in SF3B1, harvested at day 6, 18 conditions in biological triplicate, 54 libraries. Libraries were prepared with the Illumina Stranded Total RNA Prep with Ribo-Zero Plus kit from 150 ng input, so they are rRNA depleted and directional.

The 18 conditions are 13 missense variants, 1 nonsense (G241ter), 2 synonymous controls (I641I, P363P) and 2 intergenic controls (chr10, chr6a). `config/conditions.tsv` and `config/samples.tsv` are generated from `config/metadata_total_rnaseq.csv` by `workflow/scripts/build_sample_tables.py`; edit the csv, not the tsv files.

The annotation in that csv, meaning the variant assignments, editing efficiencies and fitness calls, comes from the lab Dropbox, under `Platt lab data/Melanie/.../03 PROJECTS/SF3B1/02 DATA/07 bulkRNAseq and total RNAseq/05 TotalRNAseq`. Ask the lab for access rather than looking for a link here: Dropbox share URLs embed an `rlkey` token that grants read access to anyone holding them, so they do not belong in a repository.

That folder is the upstream source and the copy under `config/` is a snapshot. If the annotation changes, the snapshot has to be replaced and the tables regenerated. Nothing in the workflow reads Dropbox, so an upstream edit will not propagate on its own.

Editing efficiency ranges from 3 percent (K666R replicate r2) to 62 percent (G915R r1). This is a bulk measurement of a mixed population, not a clonal genotype, so every effect size is diluted by the unedited fraction and the dilution differs between conditions. Effect sizes are not comparable across conditions until they are scaled by editing efficiency, and a condition edited at 3 percent is close to a negative control whatever its biology.

### First pass

The lab asked that the first analysis be restricted to K700E, T358A, L747W and A1076V, compared against the four control conditions. K700E is the literature hotspot and acts as the positive control: if the pipeline does not recover cryptic 3' splice sites in K700E, nothing downstream is trustworthy. The `priority` column in both tables marks these plus all controls. `priority_only` is true by default, so every target runs 24 of the 54 libraries; `--config priority_only=false`, or `make FULL=1`, runs all of them.

### Sequencing and batch structure

All 54 libraries were sequenced in POOL-1507 across four AVITI24 runs at PE125. Eight libraries were then topped up in POOL-1532 at PE150 to reach the 100 million read target, so those eight have fastq files in two pools that must be concatenated before alignment, and they carry a mixture of 125 bp and 150 bp reads.

Read length changes junction detection sensitivity, because a longer read gives a longer overhang across a splice junction and is more likely to be placed. The eight topped up libraries are spread over eight different conditions and all three replicate groups, so the effect is not confounded with any single contrast, but it is an uneven covariate and it points in the direction of finding more junctions in the topped up libraries. Two consequences: pool membership is a covariate in the differential test, and the QC report breaks junction counts down by pool so the size of the effect is visible rather than assumed.

Melanie confirmed on 2026-08-11 that the replicate index is a plate: every r1 was done on one plate, every r2 on a second, every r3 on a third. So `replicate` is a batch covariate shared across all 18 conditions, not an arbitrary label. Two consequences. Any count or junction model carries `replicate` as a blocking factor. And rMATS' `--paired-stats`, which matches replicate i of one group with replicate i of the other, becomes applicable rather than meaningless, since the two groups really are paired by plate.

Within the priority subset the imbalance is: K700E, L747W, chr10 and I641I each have one topped up replicate of three; T358A, A1076V, chr6a and P363P have none. Four of the eight topped up libraries are in the priority subset. The positive control has a topped up replicate, and so do two of the four controls, which spreads the effect across the edited and the control conditions without balancing it.

### Merging fastq, or aligning per pool

Each pool is aligned on its own and the BAMs are merged into one per library.

The two pools are the same library, the same cDNA, sequenced twice to reach depth. They are technical, not biological, so they must end as one count per library whatever happens; the only question is whether they merge before or after alignment. Aligning them as separate samples and testing them separately is not an option, because that would treat one library as two replicates and inflate every effect.

Per pool alignment followed by a BAM merge, with a read group per pool, is what the workflow now does. It gives per-pool alignment statistics for free, which turns the read length effect from an assumption into a measurement, and downstream still sees one BAM per library. The cost is four extra alignments in the priority subset and eight in the full set, against 48 and 108. STAR handles mixed read lengths within one run correctly either way, so the gain here is in what can be measured afterwards.

Preferentially using the 150 bp reads is the one thing that must not happen. Only eight libraries have them, spread over eight conditions, so any sensitivity advantage given to those reads becomes a condition-level confounder pointing at whichever conditions happen to be topped up, including K700E. The same argument as the pooled two pass.

Trimming everything to 125 bp is rejected. It discards the last 25 bases of every read in eight libraries to equalise a covariate, which is paying in data for something that can be measured and reported instead. It is kept only as a fallback if the measured effect turns out large enough to swamp the biology, and that is not the expected outcome for the reason below.

The read length difference is almost certainly second order to a depth difference the analysis has to handle anyway. PF clusters across the 54 libraries run from 49.8 to 160.4 million, a 3.2-fold spread, and every count-based method already normalises for that. Against that, 125 against 150 bases in part of eight libraries is a small perturbation on the same axis. Whatever handles the depth spread handles most of this.

So: keep everything, align per pool, merge the BAMs. Nothing is discarded, the per-pool alignment statistics come out as a by-product, and the tools that require one BAM per sample get one. Read length then enters the differential model the same way depth does, as a per-library covariate, with its measured size reported rather than assumed.

MG-C8-d6-C2-r3 (`d6_C2_r3`, the I641I synonymous control replicate 3) yielded 49.8 million PF clusters against a median of 113.6 million. The facility flagged it as an outlier at library prep. It carries a `low_yield` flag in `samples.tsv` and is excluded from every readout by `exclude_qc_flagged`, which is true by default. The full run confirmed the yield problem reaches the analysis: its depth at the I641I edit site is 2 reads, against 241 for the next lowest library at its own site. I641I keeps two replicates. `alignment_qc.html` still draws all 54, marked, so the exclusion is visible rather than silent.

## Cryptic 3 prime exons

Mutant SF3B1 causes usage of cryptic 3' splice sites, typically 10 to 30 nt upstream of the canonical acceptor, genome-wide rather than in one gene. That is a junction-level event and LeafCutter sees it well. The lab's expectation is that the affected introns are frequently the last intron, which is a different claim: a cryptic acceptor in the last intron shifts the last exon boundary, and if it is accompanied by a new polyadenylation site it becomes an alternative last exon or intronic polyadenylation event, which LeafCutter cannot see at all because there is no downstream junction to count.

So the detection has to be two-sided, and the two sides answer different questions:

- Junction level, LeafCutter, answers "did a new 3' splice site get used". This is the primary readout and the one with published precedent for SF3B1.
- 3' end level, PAPA, answers "did the transcript end somewhere new". This is what tests the last-intron expectation. PAPA requires stranded libraries, which these are.

LeafCutter does no intron retention. If the phenotype turns out to be a retained last intron rather than a shifted acceptor, both tools are blind to it, so the QC report includes a plain intronic coverage ratio per gene as a cheap third view.

### The signature is a usage ratio, not a novel junction

Measured on the K700E against chr10 prototype, 2026-08-07. DYNLL1 carries two junctions sharing the donor at chr12:120496217, their acceptors 14 nt apart. The one 14 nt upstream is used in 29.7 percent of reads in K700E against 4.5 percent in the control, deltaPSI 25.1 points, with no overlap between the groups and thousands of reads behind each measurement. At 35 percent editing efficiency that implies near complete switching in the edited cells.

That junction is in GENCODE. `junction_stats.py` skipped annotated junctions, so the strongest SF3B1 event in the data was invisible to the cryptic acceptor scan, which meanwhile reported 155 candidates that were all singletons at 3 to 7 reads. The scan was looking for the wrong object: what SF3B1 changes is the ratio between two acceptors competing for one donor, and the shifted acceptor is often already annotated.

`competing_acceptors.tsv` measures that ratio directly, annotated or not, and DYNLL1 is its test case. It runs on the SJ.out.tab files with no realignment.

### Novelty comes from the GTF, not from STAR

`junction_stats.py` used to read column 6 of SJ.out.tab as "annotated". At the second pass that column means "in the index", and the index is the GTF plus the 336,410 junctions pooled from the first pass, about 40,000 of which are not in GENCODE. Every junction the first pass discovered therefore came back labelled annotated, and the whole novel class collapsed: `cryptic_acceptor_candidates.tsv` was empty and `n_cryptic_upstream_acceptor` was zero for all 24 libraries.

Novelty is now decided by membership in the intron set derived from the GTF. On the same data that turns 0 candidates into 7,391, and 0 into 1,600 to 3,700 upstream-shifted acceptors per library. STAR's own flag is kept as `n_in_index`, whose excess over `n_annotated` is what pooling the first pass added.

The pass two index is meant to hold both the GTF junctions and the pooled novel ones, and does; the fault was only in reading the flag it produces.

The singleton population is real but separate, and it is where the detection floor bites: a cryptic acceptor 10 to 30 nt from the canonical one leaves a short overhang, `--alignSJoverhangMin 8` demands 8 nt for a novel junction against 1 for an annotated one, and the aligner prefers the canonical. `pass1_min_samples` is now 1 so a junction seen in one library still enters the second pass index, but the real fix is candidate enumeration with decoys, which is not written.

## Tool choices

**LeafCutter, the Python rewrite.** The original R LeafCutter has had no release since 2017, is not on CRAN or Bioconductor, and its `rstan` dependency no longer builds; the maintainers have an open issue asking whether installation is still possible. The same group's Python rewrite is on bioconda, uses Pyro rather than Stan, and its FDR values correlate at R=0.968 with the old version. Speed is not the deciding axis: current benchmarks put MAJIQ and LeafCutter within about 1.5x of each other, and both are far below alignment time.

**LeafCutter2** alongside it, for the productive / unproductive-NMD / ambiguous label on each junction. A cryptic exon that introduces a premature stop is an NMD target, and knowing which junctions are NMD substrates is most of the interpretation. It is MIT licensed.

**MAJIQ is excluded on licensing, not on merit.** Its academic licence makes UPenn a joint owner of derivative works and forbids redistribution except to non-profits who each sign their own agreement. That cannot go into a conda environment or a shareable pipeline, which is why no bioconda recipe or biocontainer exists. MAJIQ is the tool that would give intron retention, so this is a real loss and the intronic coverage ratio is the partial substitute.

**PAPA** from the Fratta lab, published on TDP-43 induced cryptic polyadenylation, classifies events as alternative last exon, 3' UTR extension, or intronic polyadenylation. Those are exactly the three readings of the last-intron expectation.

## rMATS-turbo

Decided on 2026-08-06: rMATS-turbo runs alongside LeafCutter. It was opt-in and off by default while the rules were unwritten; since 2026-08-07 it runs by default, and `RMATS=0` turns it off. The reason for opt-in was that its event proportions should not be mistaken for the discovery result, and that is enforced in the report rather than by leaving the tables unbuilt. `workflow/rules/splicing.smk` implements it; LeafCutter is still to come.

Each edited condition is tested against all the intergenic controls at once, 3 libraries against 6. Where the two controls disagree the control group's variance is wide and nothing reaches significance; where they agree power is unaffected.

Revised on 2026-08-08: the synonymous conditions are no longer controls. `control_consequences` is `[intergenic]` and `build_sample_tables.py` puts I641I and P363P in the edited group, so they are tested like any other edit. The Statistics section below gives the original argument for treating them as a tighter baseline; the first rMATS run refuted it. P363P differs from chr10 by 1727 significant events and from chr6a by 1598, against 2140 to 3128 for the missense variants, so it is not a null and subtracting it removes real biology. The contrast set goes from 22 to 13. Both synonymous conditions keep `priority` TRUE, so the first pass still runs the same 24 libraries and no realignment is needed.

chr10 against chr6a gives 1709 significant events. That contrast is kept as a diagnostic of how far apart the controls are, not as part of the analysis: since 2026-08-11 the pooled control absorbs that difference, so the per-edit counts no longer have to be read against it.

Read length needs a different treatment here than everywhere else. rMATS is a two group test with no covariate slot, so carrying pool membership as a per-library covariate is not available. `--readLength` is 125, the length every library has, with `--variable-read-length` admitting the 150 bp reads of the eight topped up ones; the effective length normalisation is a ratio of inclusion to skipping, so read length largely cancels from PSI. On top of that, every contrast runs twice, once on the merged BAMs and once on the reads from POOL-1507 alone, which is uniformly 125 bp. `merge_bam` writes a read group per pool, so the uniform subset comes back out with `samtools view -r` and no realignment. Agreement between the two runs is the measurement that the read length imbalance is not driving the result, which is what item 201 asks for. Disagreement is the trigger for trimming and realigning.

The lab's slide deck (`docs/literature/sf3b1_known_mutations_slides.pdf`) shows that the SF3B1 papers it summarises all use rMATS-turbo: Uguen et al. 2026 on K700E, E722K, P780L and N829S at FDR 0.05 and |deltaPSI| 0.1, Beusch et al. 2023, and Kesarwani et al. 2017. Two things argue for including it.

Comparability. Those papers report results as proportions of five event classes (SE, A5SS, A3SS, MXE, RI). Reproducing that breakdown per variant needs the same classification, and no other caller produces it.

Intron retention. rMATS reports RI, which LeafCutter cannot. That is the gap MAJIQ would have filled before it was excluded on licensing, and rMATS is on bioconda with no such restriction.

Against that, the caveat the deck states itself. Kesarwani et al. found skipped exons to be the commonest altered event, "seemingly contrary to the primary role of SF3B1 in 3'SS selection", and gave annotation bias as the first explanation: rMATS tests annotated events, and SE is the commonest annotated class. That is the same argument this plan already makes for an annotation-free caller. rMATS answers the comparability question while being blind, by construction, to a cryptic acceptor that no transcript model contains.

Opt-in rather than default is what keeps those two roles apart. LeafCutter is the primary readout and runs always; rMATS is a comparison against published work and is requested deliberately, so a reader of the results cannot mistake its event proportions for the discovery result. The report states the annotation bias wherever rMATS numbers appear.

Reference: Wang et al. 2024, Nature Protocols, https://www.nature.com/articles/s41596-023-00944-2.

## Alignment

**Multi-sample two-pass, not per-sample `--twopassMode Basic`.** The usual argument for two-pass is sensitivity. The decisive argument here is bias: under per-sample two-pass, an edited library builds a second-pass index containing its own cryptic junction while the control library does not, so the comparison is confounded in the direction of the hypothesis. Pooling the first-pass junctions across all libraries removes the asymmetry. Most published pipelines in this field, including the Fratta lab's, use plain `Basic`; in a differential design that is a mistake.

**Injecting candidate junctions.** For a junction where every supporting read has a short overhang, de novo detection is close to hopeless, because a 7-mer occurs by chance about every 16 kb. STAR's author recommends enumerating candidate junctions and supplying them through `--sjdbFileChrStartEnd` so they are treated as annotated. Cryptic 3' splice sites sit 10 to 30 nt from the canonical acceptor, which is exactly the short-overhang regime, so this step is where the sensitivity comes from. Candidates are enumerated by scanning each annotated acceptor's upstream window for AG dinucleotides and pairing them with the annotated donor. Matched decoy junctions, drawn from the same window but not usable as acceptors, are injected alongside and should collect no reads; if decoys collect reads, the injection is manufacturing signal and the call set is void. This is a later step and is not in the first alignment run.

The reference is GENCODE primary assembly rather than the full analysis set. Scaffolds and alt contigs pull multi-mapping split reads away from the primary locus, and a junction seen only on an alt contig is not interpretable as a cryptic exon.

`--sjdbOverhang` is 149, from the longest read (150) minus 1, and one index serves both read lengths. STAR's manual gives max(ReadLength)-1 as the ideal value for reads of varying length; an overhang longer than a given read needs costs index size, not correctness. A second index at 124 would only shorten the junction flanks for the 125 bp libraries, and the eight topped up libraries mix both lengths inside a single fastq anyway, which STAR handles in one run.

## rRNA content and read distribution

These are Ribo-Zero Plus libraries, so residual rRNA is expected and its level varies between libraries. Three reasons it has to be measured rather than assumed.

Depth. rRNA reads consume sequencing depth without contributing anything. A library at 30 percent residual rRNA has 70 percent of its nominal depth available for mRNA, and junction detection sensitivity follows the usable depth, not the cluster count. The QC report currently normalises by junction reads, which absorbs some of this, but the per-library rRNA fraction is what explains why two libraries with the same cluster count behave differently.

The low yield library. `d6_C2_r3` already has 49.8 million clusters against a median of 114. If its rRNA fraction is also high, its usable depth is worse than the count suggests, and that is the number the keep-or-drop decision should rest on.

Intronic signal. Total RNA carries pre-mRNA, so intronic coverage is high by construction. The intronic coverage ratio planned as the intron retention stand-in is only interpretable against the overall intronic fraction, and a library with poor depletion or degraded RNA shifts that baseline. Without it, a difference in intronic signal cannot be told apart from a difference in library quality.

Measured on 2026-08-07: `PCT_RIBOSOMAL_BASES` comes out at 0.0004 percent, which does not mean the libraries are clean. The 18S and 28S arrays are largely absent from the GENCODE primary assembly, reads matching rRNA repeats exceed `--outFilterMultimapNmax 20` and are dropped, and Ribo-Zero Plus also depletes the mitochondrial rRNA, so almost no rRNA reaches the BAM. What the metric reports is rRNA among the reads STAR kept. Depth lost to rRNA sits in the unmapped fraction, 7 to 14 percent depending on the library, and measuring it properly needs a count against an rRNA reference before alignment. The compartment fractions from the same file are sound: 31 to 34 percent intronic with 4 to 5 percent intergenic, which is a clean total RNA profile.

Picard `CollectRnaSeqMetrics` gives all of it in one pass: `PCT_RIBOSOMAL_BASES`, `PCT_CODING`, `PCT_UTR`, `PCT_INTRONIC`, `PCT_INTERGENIC` and the 5 prime to 3 prime bias. It needs a refFlat and a ribosomal interval list, both derivable from the GENCODE annotation, and MultiQC reads its output directly. The interval list has to cover the nuclear rRNA genes, the rRNA pseudogenes and the mitochondrial `MT-RNR1` and `MT-RNR2`, which are often what survives depletion.

## Coverage tracks

Stranded bigwigs, one file per strand per library, CPM normalised, so the SF3B1 locus and any candidate cryptic exon can be inspected in the UCSC browser before any statistics are run. Splitting by strand matters for a directional library: an intronic signal on the wrong strand is antisense transcription or a mispriming artefact, not a retained intron, and an unstranded track cannot tell those apart.

The bigwigs are the first real deliverable. Reading K700E against a control at a known SF3B1-sensitive intron is the check that the library prep, the strandedness call and the alignment are all right, and it costs nothing but eyes.

## Statistics

LeafCutter and PAPA are both pairwise. With 18 conditions that is 14 tests against the pooled controls, at n=3 per group. n=3 is below LeafCutter's validated calibration range; the R version hard-errors below n=4 and its authors state they only checked calibration down to 4 per group. `--min_samples_per_intron` defaults to 5, which in a 3-against-3 comparison deletes exactly the condition-specific junctions being hunted, so it has to be set to 2.

The grouping the metadata makes available is by predicted consequence: missense, nonsense, synonymous, intergenic. Collapsing to consequence groups gives 39 missense against 12 control libraries, which is far better calibrated than 14 underpowered 3-against-3 tests, and per-condition effects are still readable from the deltaPSI columns. Both are run: the grouped test is the calibrated one, the per-condition tests are exploratory and reported as such.

The two control types are not interchangeable. Intergenic controls carry an unedited SF3B1 and a prime editing event somewhere harmless, so they control for the editing procedure. Synonymous controls carry an edit inside SF3B1 that does not change the protein, so they were expected to additionally control for anything the edit does to the transcript locally, making a hit present against intergenic but absent against synonymous a property of editing SF3B1 rather than of the amino acid change.

That argument assumed the synonymous edits are splicing neutral, and it assumed it rather than testing it. A synonymous substitution still changes exonic sequence and can hit a splicing enhancer or silencer. The first rMATS run measured it and P363P is not neutral, so as of 2026-08-08 the synonymous conditions are tested rather than used as a baseline; see the rMATS section. The comparison against them is still available from the deltaPSI columns whenever the amino-acid-specific reading is wanted.

### The splicing thresholds, next round

`chr10_vs_chr6a` is a comparison whose answer is known to be zero, so its call count is an empirical false discovery estimate and the thresholds are chosen by spending it rather than by driving it to zero. Measured on the 2026-08-14 sweep, at FDR 0.05 and |dPSI| 0.1: cstat 0.05 with a 40 read threshold gives 0 control calls and 87 for K700E; with 20 reads, 1 and 146; with 10 reads, 7 and 201, which is 3.5 percent of the K700E calls. All three sit under the 5 percent used elsewhere, so the 10 read threshold is defensible and the 20 currently configured is stricter than the question needs. The control is the better powered comparison of the two, 3 against 3 with replicate-only variance against 3 against 6 for the edits, so it should overstate the false rate rather than understate it.

Settle it on the run that recomputes the grid at cstat 0.05 for all 17 contrasts: take the loosest setting whose control count stays under about 5 percent of the K700E count, and check that P363P, the synonymous edit, stays near zero there. If cstat 0.02 continues to gain calls at a fixed control count, that is one more rMATS rerun to place. ADR 0007 carries the decision and the tables.

### Expression against the single cell figures

Bulk total RNA-seq calls 4642 genes for K700E at FDR 0.05, 18.5 percent of the 25105 tested, where the paper's scRNA-seq shows little change. The two are measuring the same thing at different detection floors rather than disagreeing: the median |log2 fold change| among those 4642 genes is 0.23, about a 17 percent shift, and only 570 pass 1.5-fold and 173 pass 2-fold. G241ter is the same shape, median 0.25 with 898 above 1.5-fold. A clonal HAP1 line at n=3 has low enough dispersion for a 20 percent shift to reach FDR 0.05, and a 3' droplet assay cannot see one. Counting is not the cause: STAR `--quantMode GeneCounts` assigns reads to exons, so retained introns do not inflate a gene's count.

Report the bulk side with `glmTreat` at log2 0.585 so the number in the text is the one a reader arriving from the single cell figure expects: K700E 570, G241ter 898, T358A 343, K666R 0. The plain FDR count stays as the secondary figure, with the effect size distribution beside it.

## Genotype QC

Every edit is confirmed from the RNA reads themselves rather than trusted from the metadata. The alleles in `gDNA_change` are written on the SF3B1 coding strand, which is the genomic minus strand; `build_sample_tables.py` records both readings. The derived genomic allele for K700E, chr2:197402110 T>C, matches the ClinVar representation, which is one independent confirmation.

Implemented on 2026-08-08 as `allele_fraction.py` and the `allele_fraction` rule. It drives `samtools mpileup` at each of the 16 edit positions that carry an intended substitution, over every library at once, and writes reference and alternative counts per library per site. Reads need mapping quality 30, which keeps STAR's uniquely mapped alignments, and base quality 20; BAQ is off and the depth cap removed, since both would make an allele fraction depend on coverage.

Two things fall out of it. The alternative fraction at a library's own site is an RNA-level editing efficiency, to be read against the lab's gDNA number rather than as a reproduction of it: allele specific expression and nonsense mediated decay both separate the two, and that separation is the interesting part. And the same table read off the diagonal is a sample swap and contamination check, free because one mpileup call at one position already returns a column per BAM.

Coordinates are 1-based in the metadata, in `conditions.tsv`, in `samtools mpileup -r` and in the pileup output. The script compares the reference base the pileup reads out of the FASTA against `genome_ref` at every site and aborts on a mismatch, which is what an off-by-one anywhere in that chain looks like. `tests/` has a synthetic reference and BAM that assert both the correct position and the rejection of a one base shift.

Two limits are known in advance. The measured allele fraction in RNA is not the DNA editing efficiency, because a premature stop triggers NMD and depletes its own transcript; G241ter should read lower in RNA than in DNA, and that discrepancy is a result rather than a failure. The intergenic controls are not transcribed and cannot be confirmed from RNA at all; those rows are reported as uncovered, not as failed.

SF3B1 autoregulates through a poison exon, so total SF3B1 expression is itself a readout and is reported per condition.

## Layout

- `config/` the facility csv, the derived sample tables, the reference definitions
- `workflow/` Snakefile, `rules/*.smk`, `envs/*.yaml` (one environment per tool), `scripts/`
- `docs/adr/` decision records, one per choice that would be expensive to reverse
- `resources/`, `results/`, `logs/` generated, git ignored

## To do

A ticked item means the code is written and its tests pass. Items that need the cluster, credentials or the actual data are not ticked, however complete the code behind them is.

### Setup

- [x] Directory skeleton, `.gitignore`, Makefile with a help target
- [x] Reference definition for human GRCh38 GENCODE
- [x] Move the facility metadata under `config/`
- [x] Derive `config/samples.tsv` and `config/conditions.tsv` from the metadata csv
- [x] Work out the allele strand convention and record both readings
- [x] Record the Dropbox provenance of the annotation
- [x] Place the literature misspliced gene list and resolve it against GENCODE
- [x] pytest suite over the table derivation, the merge, the parsers and the shift direction
- [x] Integration test: the alignment path end to end on a synthetic genome carrying a competing acceptor, `make test-integration`
- [x] GitHub Actions running lint, the unit suite and the integration test on push and on demand
- [x] README
- [x] Commit the repository
- [x] Take the P363P correction from the updated metadata csv: chr2:197408397, coding A>C, genomic T>G
- [ ] Keep detrimental/neutral in the fitness columns; the updated csv reverted them to TRUE/FALSE
- [ ] Keep SEPT2 in the literature gene list; the updated copy spells it SETP2

### Euler

- [x] Confirm the conda strategy: environments on `/cluster/project`, built once on a login node
- [x] `profiles/euler/config.yaml` with the SLURM executor and resource defaults
- [x] Pin Snakemake and the executor plugin to a tested pair, and pin jobstep around the bioconda recipe bug
- [x] Establish that compute nodes need `module load eth_proxy`, and that the proxy is rate limited
- [x] ADR recording the deployment decision
- [ ] Fill in the shareholder account from `my_share_info` and the group name in the conda prefix
- [x] Check whether `sinfo -o %P` reports a starred default partition. It reports `ultramem.bulk*`, and it does not matter: Slurm routes by requirements and every job of two probe runs landed on `normal.4h`
- [x] Turn array submission back on. The released Slurm plugin runs every task of a chunk with the chunk's first job's command; `workflow/envs/snakemake-euler.yaml` records the fork that fixes it, and `make array-check` refuses to submit against a plugin that does not. ADR 0001 and https://github.com/imallona/platt_arrayjobs
- [ ] Check what variables `module show eth_proxy` sets
- [x] `slurm/01_prototype.sh`, one sbatch entry point that downloads and analyses in the same job: 96 hours, 4 cpus, `TMPDIR` unset, `--signal=B:TERM@300` forwarded to snakemake
- [x] `sbatch slurm/00_probe.sh` before the first real run: it plans from inside a batch job, submits one child, and reports whether the driver's `TMPDIR` reached it. Run 2026-08-11 and again 2026-08-12 after the `--tmp` change; driver and child each get their own node local `$TMPDIR` on xfs, so the `unset TMPDIR` guard is a no-op that stays
- [ ] Ask Euler support whether a driver job holding 4 cpus for up to 96 hours while waiting on the jobs it submitted is acceptable use, and what wall clock `es_platt` can actually request. If not, the driver goes back on a login node under tmux
- [ ] Check that `--signal=B:TERM@300` is honoured, since the clean shutdown depends on it
- [ ] Decide what survives a run: the merged BAM with its unmapped reads, or the tables and bigwigs alone
- [ ] Keep the 24 priority libraries and the other 30 separable when publishing, so the second set can be dropped later
- [x] Ask cluster support whether personal scratch can be extended for the full run. It cannot; the quota is fixed for every user. Support checked the transfer side, agreed the dataset suits Lustre, and cleared the full run to go ahead. See "All 54 within 2.7 TB" in docs/euler.md for the sequence that fits
- [x] `config/datasets.tsv` covers all 54 libraries, 448 datasets
- [ ] Publish and delete the 24-library merged BAMs before starting the full run. The pass two index is rebuilt from junctions pooled across all 54, so they are regenerated anyway, and keeping them costs 582 GB of the headroom the run needs

### Download

- [x] openBIS login and download scripts
- [x] Dataset resolution from sample permIds, asserting the pool count matches the metadata
- [x] Download rule with a per-dataset manifest and size verification
- [x] Per-pool fastq rule concatenating only the runs within a pool, holding mate order identical
- [x] Per-pool alignment with a read group each, then `samtools merge` into one BAM per library
- [x] Report the measured read length effect next to the depth effect, and carry both as per-library covariates
- [x] Read-only openBIS probe (`make openbis-check`) that reports datasets and byte totals without transferring
- [x] Confirm openbis-gfb.ethz.ch is reachable and its certificate verifies
- [ ] Run `make openbis-login`, then `make openbis-check`, and read the byte total
- [x] Filter openBIS datasets by the metadata pool columns, so other assays on the same biological samples are not picked up
- [x] Establish that all datasets sit in one experiment, `/BSSE_PLATT/PLATT/P3718_MELANIE`, so the pool columns are not experiment identifiers
- [x] Find where the pools live: samples of type POOL, named in each library's `parents`
- [x] Derive the run to pool mapping from the fastq filenames, checked against Total_PF_clusters
- [x] Resolve `config/datasets.tsv`: 200 datasets, 24 libraries, all read counts matching
- [ ] Decide where the fastq lands, from the byte total
- [ ] Run the download
- [x] Resolve datasets for all 54 libraries and commit `config/datasets.tsv`
- [x] Feed STAR the per-run fastq as a comma separated list and drop `pool_fastq`, which duplicated 1370 GB at 54 libraries

### Alignment and coverage

- [x] Reference download and STAR index build, `--sjdbOverhang 149`
- [x] STAR first pass rule
- [x] Pooled junction filter across the first pass
- [x] Second index and STAR second pass against the pooled junctions
- [x] Stranded, CPM normalised bigwigs at one base resolution
- [x] UCSC track hub, composites per condition with both strands overlaid
- [x] Run the alignment on the priority subset
- [x] Fix the hub. Its `bigDataUrl` entries resolved one directory short of the bigwigs, so every track was a dead link, and nothing validated it. `hubCheck` is a rule now and `docs/track_hub.md` covers serving it
- [ ] Serve the hub at platt-bioinfo.ethz.ch and inspect K700E against controls at SF3B1 and at a known sensitive intron
- [x] `--outSAMunmapped Within`, so the merged BAM holds every read its fastq held
- [ ] Check the merged BAM record count against the fastq read count before any fastq is deleted
- [ ] Point the uniform read set at the merged BAM for the 46 single-pool libraries, where the two are identical; only the 8 topped up ones need a filtered copy
- [x] Make the downloaded fastq `temp()`, so Snakemake frees each dataset once the alignments have read it and re-downloads on demand. Costs `download_dataset` its partial-transfer resume
- [ ] Measure the merged BAM against the fastq byte total, to replace the 13 percent estimate for what the unmapped reads add
- [ ] Raise `coverage.max_literature_figures` past 9, which was sized for the K700E gene set
- [ ] Widen `igv_regions` beyond the literature list, to the top scoring event windows
- [ ] Publish the IGV slices, which are what makes a locus browsable without the merged BAM
- [x] Aggregate `ReadsPerGene.out.tab` into one gene by library count matrix, in `collect_gene_counts`
- [x] Differential expression on that matrix with edgeR, design `~ 0 + condition_id + replicate`, on ARMOR's `scripts/edgeR_dge.Rmd` scaffold
- [x] camera gene set testing over the MSigDB hallmark collection, GO biological process and Reactome, plus two sets built from `config/sf3b1_literature_misspliced_genes.csv`: every resolved gene, and the subset reported for K700E
- [x] Take the strand column from the measured strandedness rather than the declaration
- [x] Sum the per pool counts into one column per library, and keep the per pool tables as the read length measurement
- [ ] Check the per gene 125 against 150 count ratio inside the eight libraries sequenced in both pools, against expression level and gene length
- [ ] Carry the fraction of 150 nt reads as the covariate, not a topped up flag
- [x] Exclude the low yield libraries from every readout, behind `exclude_qc_flagged`. One is flagged, d6_C2_r3
- [ ] Read the integration report: whether an edit's differentially expressed genes and its mis-spliced genes overlap more than chance, and whether they share direction
- [ ] Offsets for the expression side. STAR gene counts carry no transcript lengths, so an isoform switch at constant gene output is invisible to edgeR here
- [x] Keep `N_unmapped`, `N_multimapping`, `N_noFeature` and `N_ambiguous` in their own table
- [ ] Rename `pooled_junctions`, which shares the word with the sequencing pools

### QC

- [x] Rmd over `Log.final.out` and `SJ.out.tab`: mapping rates, novel against annotated junctions, short overhang junctions, per pool and per condition
- [x] Upstream shifted acceptor counting, which is the SF3B1 signature itself
- [x] Strandedness measured rather than assumed
- [x] Coverage of the literature gene set
- [x] FastQC and MultiQC over the priority subset, for the prototype run
- [ ] Decide whether `d6_C2_r3` stays, from its alignment statistics rather than its cluster count
- [x] Quantify the pool read length effect on junction discovery: 8 to 10 percent more splices per read at 150 bp, measured within the two libraries sequenced both ways, alongside twice the mismatch rate and 3 points less unique mapping
- [x] Picard CollectRnaSeqMetrics: residual rRNA, coding, UTR, intronic and intergenic fractions, plus 5 prime to 3 prime bias
- [x] Build the ribosomal interval list, covering nuclear rRNA, rRNA pseudogenes and MT-RNR1/MT-RNR2
- [ ] Read the rRNA fraction before deciding on `d6_C2_r3`, since usable depth matters more than cluster count
- [x] Genotype confirmation from RNA: `allele_fraction.py` counts both alleles at the 16 edit sites carrying an intended substitution, in every library
- [x] Sample swap check, which is the same table read off its diagonal
- [ ] Read the RNA allele fractions against the lab's gDNA numbers, once the rule has run
- [ ] SF3B1 expression and poison exon inclusion per condition
- [x] Recheck `collect_junction_stats` memory, which reads 54 SJ.out.tab instead of 24: it peaked at 16.2 GB and was killed against the 16 GB request, so the Euler profile now asks for 32 GB
- [x] Name the FastQC reports per library, by streaming the reads into `fastqc stdin:<sample>_<pool>_R<mate>`; every report used to be called `POOL-1507_R1` and MultiQC kept one row
- [x] Consistency checks section in the QC report: FastQC name collisions, strandedness against the declaration, the allele fraction off its diagonal, RNA against gDNA editing, reads reaching STAR against the facility count, and palette coverage
- [x] The bare `Log.final.out` filenames did collide in MultiQC: it strips `Log.final` as an extension and falls back to the containing directory, so both passes of all 54 libraries landed on `POOL-1507` and `POOL-1532`. The `multiqc` rule now stages the logs under `{sample}_{pool}_{pass}.Log.final.out`. Picard collided the same way on `stdin`, because the BAM is piped in; `config/multiqc_config.yaml` sets `use_filename_as_sample_name` for it
- [ ] Give MultiQC a sample metadata table from `samples.tsv`, so condition is a column in the general statistics

### Splicing

- [x] Decide on rMATS-turbo: yes, alongside LeafCutter, on by default through `splicing.rmats.enabled`
- [x] Implement the rMATS-turbo rules (Wang et al. 2024, Nature Protocols, https://www.nature.com/articles/s41596-023-00944-2), reporting the five event classes per variant
- [x] Run every rMATS contrast on the merged BAMs and on the uniform 125 bp subset, as the read length check
- [x] Split rMATS into prep and post, as the protocol does. 61 prep jobs instead of 306 BAM reads, and the read outcome files survive the run. ADR 0008
- [x] One discovery pass over every library, and `--fixed-event-set` for the contrasts, so a zero in a contrast means tested and not called
- [x] `--allow-clipping`, since STAR clips by default and rMATS drops clipped reads without it
- [x] Recompute the FDR after the coverage filter instead of selecting on the one rMATS writes. ADR 0008
- [x] Decide the near-constitutive PSI filter once over all libraries rather than inside each comparison
- [ ] Re-sweep cstat and the read threshold on top of the corrected FDR, over all 17 contrasts, and amend ADR 0007 with the result
- [ ] Read the `--allow-clipping` gain out of `read_outcomes.txt`, which is the first measurement of what was being discarded
- [ ] Run rMATS `--paired-stats` on the 3 against 3 sub-contrasts as a plate diagnostic, keeping the pooled test as the primary
- [ ] State the rMATS annotation bias wherever its numbers appear in the report
- [ ] Report the intersection of the chr10 and chr6a hit sets as the headline
- [x] Hotspot map: each edit at its residue along SF3B1, UniProt O75533, 1304 aa, significant events and median |dPSI|, coloured by consequence
- [x] Sample MDS from the same library distances as the heatmap, coloured by condition and shaped by plate
- [x] Library distance in PSI points or Spearman rather than euclidean, with quantile colour breaks so the replicate blocks separate
- [x] Pool the intergenic conditions into one control group, and test each edited condition's 3 libraries against all 6 of them, keeping chr10 against chr6a as a diagnostic
- [ ] Re-read the P363P demotion against the 1709 event control-control floor
- [x] Establish what the replicate index means: r1, r2 and r3 are three plates, so it is a batch covariate across every condition
- [ ] Carry `replicate` as a blocking factor wherever a model has a design matrix
- [ ] Try rMATS `--paired-stats`, now that the replicate index pairs the two groups by plate, and compare against the unpaired run
- [ ] Ask the lab for the delivery vector sequence, add it as a contig, and carry per library editor and pegRNA expression as a covariate
- [ ] Compare the deltaPSI distribution of the control-control events against K700E's, and set the threshold from it
- [ ] Pick the read threshold from the control count as an empirical FDR, once the cstat 0.05 run has recomputed the grid for all 17 contrasts; 10 reads gives 7 control calls against K700E's 201, and 20 gives 1 against 146
- [ ] Read the cstat 0.02 sweep against 0.05; another rerun if it still gains calls at a fixed control count
- [ ] Report the expression side with `glmTreat` at log2 0.585, so the counts are comparable with the single cell figures rather than with the plain FDR cut
- [ ] One `--statoff` run over all 54 libraries, so the per library inclusion and skipping counts feed a beta-binomial model carrying pool, allele fraction and condition
- [ ] Dose response on the RNA allele fraction, which is testable within K666R alone: 3.0 to 15.4 percent in one population
- [x] Competing acceptor usage, the readout that sees an annotated cryptic site
- [x] Plot the competing acceptor usage, which was computed but never drawn
- [x] Decide novelty against the GTF rather than against the annotated flag in `SJ.out.tab`
- [x] Per library junction summary, with the pools merged before any junction is counted
- [x] Sashimi figures with rmats2sashimiplot, the companion the rMATS-turbo protocol names, over the literature genes rMATS called plus the strongest few events per contrast. Replaces the Gviz genome tracks report
- [x] Render date and the last commit touching each Rmd in its header
- [ ] Candidate cryptic junction enumeration, with decoys
- [ ] LeafCutter clustering and differential test, `--min_samples_per_intron 2`
- [ ] LeafCutter2 NMD annotation
- [ ] PAPA, for alternative last exons and intronic polyadenylation
- [ ] Intronic coverage ratio, as the intron retention stand-in
- [ ] Grouped test by consequence, and per condition exploratory tests. Nonsense is one condition, so that group is its own contrast and must not be reported as a group
- [ ] Read G241ter as loss of function against the missense change of function: a missense whose events overlap it heavily is acting by losing activity rather than by shifting 3' splice site choice
- [ ] Check the direction of SF3B1 poison exon inclusion in G241ter, where autoregulation should push output up
- [ ] Check hits against `config/sf3b1_literature_misspliced_genes.csv`
- [ ] Scale effect sizes by editing efficiency
- [ ] Report
