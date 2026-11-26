# Analysis plan

SF3B1 prime editing, total RNA-seq, HAP1 cells. What the pipeline does and why, with the to-do list at the bottom.

## Experiment

HAP1 clones carrying prime edits in SF3B1, harvested at day 6, 18 conditions in biological triplicate, 54 libraries. Libraries were prepared with the Illumina Stranded Total RNA Prep with Ribo-Zero Plus kit from 150 ng input, so they are rRNA depleted and directional.

The 18 conditions are 13 missense variants, 1 nonsense (G241ter), 2 synonymous controls (I641I, P363P) and 2 intergenic controls (chr10, chr6a). `config/conditions.tsv` and `config/samples.tsv` are generated from `config/metadata_total_rnaseq.csv` by `workflow/scripts/build_sample_tables.py`; edit the csv, not the tsv files.

The variant assignments, editing efficiencies and fitness calls in that csv are a snapshot of the lab's annotation. Nothing in the workflow reads the upstream, so if the annotation changes the snapshot has to be replaced and the tables regenerated.

Editing efficiency ranges from 3 percent (K666R replicate r2) to 62 percent (G915R r1). This is a bulk measurement of a mixed population, not a clonal genotype, so every effect size is diluted by the unedited fraction and the dilution differs between conditions. Effect sizes are not comparable across conditions until they are scaled by editing efficiency, and a condition edited at 3 percent is close to a negative control whatever its biology.

### First pass

The lab asked that the first analysis be restricted to K700E, T358A, L747W and A1076V against the four control conditions. K700E is the literature hotspot and acts as the positive control: if the pipeline does not recover cryptic 3' splice sites in K700E, nothing downstream is trustworthy. The `priority` column in both tables marks these plus all controls, and `priority_only` is true by default, so every target runs 24 of the 54 libraries; `--config priority_only=false`, or `make FULL=1`, runs all of them.

### Sequencing and batch structure

All 54 libraries were sequenced in POOL-1507 across four AVITI24 runs at PE125. Eight libraries were then topped up in POOL-1532 at PE150 to reach the 100 million read target, so those eight have fastq in two pools that must be concatenated before alignment and carry a mixture of 125 bp and 150 bp reads.

Read length changes junction detection sensitivity, since a longer read gives a longer overhang across a splice junction. The eight topped up libraries are spread over eight conditions and all three replicate groups, so the effect is not confounded with any single contrast, but it is an uneven covariate pointing toward finding more junctions in those libraries. So pool membership is a covariate in the differential test, and the QC report breaks junction counts down by pool.

Measured within the two libraries sequenced both ways, 150 bp gives 8 to 10 percent more splices per read than 125 bp, alongside twice the mismatch rate and 3 points less unique mapping.

Within the priority subset the imbalance is: K700E, L747W, chr10 and I641I each have one topped up replicate of three; T358A, A1076V, chr6a and P363P have none. The positive control has a topped up replicate, and so do two of the four controls.

The lab confirmed on 2026-08-11 that the replicate index is a plate: every r1 on one plate, every r2 on a second, every r3 on a third. So `replicate` is a batch covariate shared across all 18 conditions and any count or junction model carries it as a blocking factor. It also makes rMATS' `--paired-stats` applicable rather than meaningless, since the two groups really are paired by plate.

### Merging fastq, or aligning per pool

Each pool is aligned on its own with a read group per pool, and the BAMs are merged into one per library. The two pools are the same cDNA sequenced twice to reach depth, so they must end as one count per library whatever happens; treating them as two replicates would inflate every effect. Per pool alignment gives per-pool alignment statistics for free, which turns the read length effect from an assumption into a measurement, and downstream still sees one BAM per library. It costs four extra alignments in the priority subset and eight in the full set.

Preferentially using the 150 bp reads is the one thing that must not happen. Only eight libraries have them, spread over eight conditions, so any sensitivity advantage given to those reads becomes a condition-level confounder pointing at whichever conditions happen to be topped up, including K700E.

Trimming everything to 125 bp is rejected: it discards the last 25 bases of every read in eight libraries to equalise a covariate that can be measured and reported instead. It is kept as a fallback if the measured effect turns out large enough to swamp the biology, which is not expected, since PF clusters across the 54 libraries run from 49.8 to 160.4 million, a 3.2-fold spread that every count-based method already normalises for. Read length enters the differential model the same way depth does, as a per-library covariate.

MG-C8-d6-C2-r3 (`d6_C2_r3`, the I641I synonymous control replicate 3) yielded 49.8 million PF clusters against a median of 113.6 million and was flagged by the facility as an outlier at library prep. It carries a `low_yield` flag in `samples.tsv` and is excluded from every readout by `exclude_qc_flagged`, true by default. The full run confirmed the problem reaches the analysis: its depth at the I641I edit site is 2 reads, against 241 for the next lowest library at its own site. I641I keeps two replicates, and `alignment_qc.html` still draws all 54, marked.

## Cryptic 3 prime exons

Mutant SF3B1 causes usage of cryptic 3' splice sites, typically 10 to 30 nt upstream of the canonical acceptor, genome-wide rather than in one gene. That is a junction-level event and LeafCutter sees it well. The lab's expectation is that the affected introns are frequently the last intron, which is a different claim: a cryptic acceptor in the last intron shifts the last exon boundary, and with a new polyadenylation site it becomes an alternative last exon or intronic polyadenylation event, which LeafCutter cannot see because there is no downstream junction to count.

So the detection is two-sided. Junction level, LeafCutter, answers whether a new 3' splice site got used; it is the primary readout and the one with published precedent for SF3B1. 3' end level, PAPA, answers whether the transcript ended somewhere new, which is what tests the last-intron expectation and needs the stranded libraries these are. LeafCutter does no intron retention, so if the phenotype is a retained last intron both tools are blind to it and the QC report includes a plain intronic coverage ratio per gene as a cheap third view.

### A usage ratio rather than a novel junction

Measured on the K700E against chr10 prototype, 2026-08-07. DYNLL1 carries two junctions sharing the donor at chr12:120496217, their acceptors 14 nt apart. The one 14 nt upstream is used in 29.7 percent of reads in K700E against 4.5 percent in the control, deltaPSI 25.1 points, with no overlap between the groups and thousands of reads behind each measurement. At 35 percent editing efficiency that implies near complete switching in the edited cells.

That junction is in GENCODE. `junction_stats.py` skipped annotated junctions, so the strongest SF3B1 event in the data was invisible to the cryptic acceptor scan, which meanwhile reported 155 candidates that were all singletons at 3 to 7 reads. What SF3B1 changes is the ratio between two acceptors competing for one donor, and the shifted acceptor is often already annotated. `competing_acceptors.tsv` measures that ratio directly, annotated or not, on the SJ.out.tab files with no realignment, and DYNLL1 is its test case.

### Novelty from the GTF, not from STAR

`junction_stats.py` used to read column 6 of SJ.out.tab as annotated. At the second pass that column means in the index, and the index is the GTF plus the 336,410 junctions pooled from the first pass, about 40,000 of which are not in GENCODE. Every junction the first pass discovered came back labelled annotated, so `cryptic_acceptor_candidates.tsv` was empty and `n_cryptic_upstream_acceptor` was zero for all 24 libraries.

Novelty is now decided by membership in the intron set derived from the GTF. On the same data that turns 0 candidates into 7,391, and 0 into 1,600 to 3,700 upstream-shifted acceptors per library. STAR's own flag is kept as `n_in_index`, whose excess over `n_annotated` is what pooling the first pass added.

The singleton population is real but separate, and it is where the detection floor bites: a cryptic acceptor 10 to 30 nt from the canonical one leaves a short overhang, `--alignSJoverhangMin 8` demands 8 nt for a novel junction against 1 for an annotated one, and the aligner prefers the canonical. `pass1_min_samples` is now 1 so a junction seen in one library still enters the second pass index, but the real fix is candidate enumeration with decoys, which is not written.

## Tool choices

LeafCutter, the Python rewrite. The original R LeafCutter has had no release since 2017, is not on CRAN or Bioconductor, and its `rstan` dependency no longer builds. The same group's Python rewrite is on bioconda, uses Pyro rather than Stan, and its FDR values correlate at R=0.968 with the old version. Speed is not the deciding axis: MAJIQ and LeafCutter are within about 1.5x of each other and both far below alignment time.

LeafCutter2 alongside it, for the productive, unproductive-NMD or ambiguous label on each junction. A cryptic exon that introduces a premature stop is an NMD target, and knowing which junctions are NMD substrates is most of the interpretation. It is MIT licensed.

MAJIQ is excluded on licensing, not on merit. Its academic licence makes UPenn a joint owner of derivative works and forbids redistribution except to non-profits who each sign their own agreement, so it cannot go into a conda environment or a shareable pipeline and no bioconda recipe exists. MAJIQ is the tool that would give intron retention, so this is a real loss and the intronic coverage ratio is the partial substitute.

PAPA, from the Fratta lab and published on TDP-43 induced cryptic polyadenylation, classifies events as alternative last exon, 3' UTR extension, or intronic polyadenylation, which are the three readings of the last-intron expectation.

## rMATS-turbo

Decided on 2026-08-06: rMATS-turbo runs alongside LeafCutter, by default since 2026-08-07, and `RMATS=0` turns it off. `workflow/rules/splicing.smk` implements it; LeafCutter is still to come. Each edited condition is tested against all the intergenic controls at once, 3 libraries against 6.

Revised on 2026-08-08: the synonymous conditions are no longer controls. `control_consequences` is `[intergenic]` and `build_sample_tables.py` puts I641I and P363P in the edited group, so they are tested like any other edit. The first rMATS run refuted the argument for treating them as a tighter baseline: P363P differs from chr10 by 1727 significant events and from chr6a by 1598, against 2140 to 3128 for the missense variants, so it is not a null and subtracting it removes real biology. The contrast set goes from 22 to 13, and both synonymous conditions keep `priority` TRUE, so the first pass still runs the same 24 libraries.

chr10 against chr6a gives 1709 significant events. That contrast is kept as a diagnostic of how far apart the controls are, not as part of the analysis: since 2026-08-11 the pooled control absorbs that difference.

Read length needs a different treatment here. rMATS is a two group test with no covariate slot, so pool membership cannot be carried per library. `--readLength` is 125 with `--variable-read-length` admitting the 150 bp reads, and the effective length normalisation is a ratio of inclusion to skipping, so read length largely cancels from PSI. On top of that every contrast runs twice, once on the merged BAMs and once on the reads from POOL-1507 alone, which is uniformly 125 bp; `merge_bam` writes a read group per pool, so the uniform subset comes back out with `samtools view -r` and no realignment. Agreement between the two runs is the measurement that the read length imbalance is not driving the result, and disagreement is the trigger for trimming and realigning.

The SF3B1 papers in the lab's slide deck (`docs/literature/sf3b1_known_mutations_slides.pdf`) all use rMATS-turbo. Two things argue for including it. Comparability: those papers report results as proportions of five event classes (SE, A5SS, A3SS, MXE, RI), and no other caller produces that breakdown. Intron retention: rMATS reports RI, which LeafCutter cannot, and which is the gap MAJIQ would have filled.

Against that, the caveat the deck states itself. Kesarwani et al. found skipped exons to be the commonest altered event, against the primary role of SF3B1 in 3'SS selection, and gave annotation bias as the first explanation, since rMATS tests annotated events and SE is the commonest annotated class. rMATS answers the comparability question while being blind, by construction, to a cryptic acceptor that no transcript model contains, so the report states the annotation bias wherever rMATS numbers appear and LeafCutter stays the primary readout.

Reference: Wang et al. 2024, Nature Protocols, https://www.nature.com/articles/s41596-023-00944-2.

## Alignment

Multi-sample two-pass, not per-sample `--twopassMode Basic`. The usual argument for two-pass is sensitivity; the decisive argument here is bias, since under per-sample two-pass an edited library builds a second-pass index containing its own cryptic junction while the control does not, so the comparison is confounded in the direction of the hypothesis. Pooling the first-pass junctions across all libraries removes the asymmetry. Most published pipelines in this field use plain `Basic`; in a differential design that is a mistake.

Injecting candidate junctions. For a junction where every supporting read has a short overhang, de novo detection is close to hopeless, because a 7-mer occurs by chance about every 16 kb. STAR's author recommends enumerating candidate junctions and supplying them through `--sjdbFileChrStartEnd` so they are treated as annotated, and cryptic 3' splice sites at 10 to 30 nt are exactly that regime. Candidates are enumerated by scanning each annotated acceptor's upstream window for AG dinucleotides and pairing them with the annotated donor. Matched decoy junctions, drawn from the same window but not usable as acceptors, are injected alongside and should collect no reads; if decoys collect reads, the injection is manufacturing signal and the call set is void. This is a later step and is not in the first alignment run.

The reference is GENCODE primary assembly rather than the full analysis set, since scaffolds and alt contigs pull multi-mapping split reads away from the primary locus and a junction seen only on an alt contig is not interpretable as a cryptic exon.

`--sjdbOverhang` is 149, from the longest read minus 1, and one index serves both read lengths, which is what STAR's manual gives for reads of varying length. An overhang longer than a given read needs costs index size, not correctness, and the eight topped up libraries mix both lengths inside a single fastq anyway.

## rRNA content and read distribution

These are Ribo-Zero Plus libraries, so residual rRNA is expected and its level varies between libraries. It has to be measured rather than assumed for three reasons. Depth: rRNA reads consume sequencing depth without contributing anything, and junction detection sensitivity follows the usable depth rather than the cluster count. The low yield library: if `d6_C2_r3` also has a high rRNA fraction, its usable depth is worse than its count suggests, and that is the number the keep-or-drop decision should rest on. Intronic signal: total RNA carries pre-mRNA, so the intronic coverage ratio planned as the intron retention stand-in is only interpretable against the overall intronic fraction, which poor depletion or degraded RNA shifts.

Measured on 2026-08-07: `PCT_RIBOSOMAL_BASES` comes out at 0.0004 percent, which does not mean the libraries are clean. The 18S and 28S arrays are largely absent from the GENCODE primary assembly, reads matching rRNA repeats exceed `--outFilterMultimapNmax 20` and are dropped, and Ribo-Zero Plus also depletes the mitochondrial rRNA, so almost no rRNA reaches the BAM and the metric reports rRNA among the reads STAR kept. Depth lost to rRNA sits in the unmapped fraction, 7 to 14 percent depending on the library, and measuring it properly needs a count against an rRNA reference before alignment. The compartment fractions from the same file are sound: 31 to 34 percent intronic with 4 to 5 percent intergenic, a clean total RNA profile.

Picard `CollectRnaSeqMetrics` gives all of it in one pass: `PCT_RIBOSOMAL_BASES`, `PCT_CODING`, `PCT_UTR`, `PCT_INTRONIC`, `PCT_INTERGENIC` and the 5 prime to 3 prime bias. It needs a refFlat and a ribosomal interval list, both derivable from the GENCODE annotation, and MultiQC reads its output directly. The interval list has to cover the nuclear rRNA genes, the rRNA pseudogenes and the mitochondrial `MT-RNR1` and `MT-RNR2`, which are often what survives depletion.

## Coverage tracks

Stranded bigwigs, one file per strand per library, CPM normalised, so the SF3B1 locus and any candidate cryptic exon can be inspected in the UCSC browser before any statistics are run. Splitting by strand matters for a directional library: an intronic signal on the wrong strand is antisense transcription or a mispriming artefact, not a retained intron, and an unstranded track cannot tell those apart. The bigwigs are the first real deliverable, since reading K700E against a control at a known SF3B1-sensitive intron is the check that the library prep, the strandedness call and the alignment are all right.

## Statistics

LeafCutter and PAPA are both pairwise. With 18 conditions that is 14 tests against the pooled controls at n=3 per group, which is below LeafCutter's validated calibration range: the R version hard-errors below n=4 and its authors state they only checked calibration down to 4 per group. `--min_samples_per_intron` defaults to 5, which in a 3-against-3 comparison deletes exactly the condition-specific junctions being hunted, so it has to be set to 2.

The grouping the metadata makes available is by predicted consequence: missense, nonsense, synonymous, intergenic. Collapsing to consequence groups gives 39 missense against 12 control libraries, far better calibrated than 14 underpowered 3-against-3 tests, and per-condition effects are still readable from the deltaPSI columns. Both are run: the grouped test is the calibrated one, the per-condition tests are exploratory and reported as such.

The two control types are not interchangeable. Intergenic controls carry an unedited SF3B1 and a prime editing event somewhere harmless, so they control for the editing procedure. Synonymous controls carry an edit inside SF3B1 that does not change the protein, so they were expected to additionally control for anything the edit does to the transcript locally. That argument assumed rather than tested that the synonymous edits are splicing neutral, and a synonymous substitution still changes exonic sequence and can hit a splicing enhancer or silencer. The first rMATS run measured it and P363P is not neutral, so as of 2026-08-08 the synonymous conditions are tested rather than used as a baseline; the comparison against them is still available from the deltaPSI columns.

### The splicing thresholds, next round

`chr10_vs_chr6a` is a comparison whose answer is known to be zero, so its call count is an empirical false discovery estimate and the thresholds are chosen by spending it rather than by driving it to zero. Measured on the 2026-08-14 sweep, at FDR 0.05 and |dPSI| 0.1: cstat 0.05 with a 40 read threshold gives 0 control calls and 87 for K700E; with 20 reads, 1 and 146; with 10 reads, 7 and 201, which is 3.5 percent of the K700E calls. All three sit under the 5 percent used elsewhere, so the 10 read threshold is defensible and the 20 currently configured is stricter than the question needs. The control is the better powered comparison of the two, 3 against 3 with replicate-only variance against 3 against 6 for the edits, so it should overstate the false rate.

Settle it on the run that recomputes the grid at cstat 0.05 for all 17 contrasts: take the loosest setting whose control count stays under about 5 percent of the K700E count, and check that P363P stays near zero there. ADR 0007 carries the decision and the tables.

### Expression against the single cell figures

Bulk total RNA-seq calls 4642 genes for K700E at FDR 0.05, 18.5 percent of the 25105 tested, where the paper's scRNA-seq shows little change. The two are measuring the same thing at different detection floors rather than disagreeing: the median |log2 fold change| among those 4642 genes is 0.23, about a 17 percent shift, and only 570 pass 1.5-fold and 173 pass 2-fold. G241ter is the same shape, median 0.25 with 898 above 1.5-fold. A clonal HAP1 line at n=3 has low enough dispersion for a 20 percent shift to reach FDR 0.05, and a 3' droplet assay cannot see one. Counting is not the cause: STAR `--quantMode GeneCounts` assigns reads to exons, so retained introns do not inflate a gene's count.

Report the bulk side with `glmTreat` at log2 0.585 so the number in the text is the one a reader arriving from the single cell figure expects: K700E 570, G241ter 898, T358A 343, K666R 0. The plain FDR count stays as the secondary figure, with the effect size distribution beside it.

## Genotype QC

Every edit is confirmed from the RNA reads themselves rather than trusted from the metadata. The alleles in `gDNA_change` are written on the SF3B1 coding strand, which is the genomic minus strand, and `build_sample_tables.py` records both readings. The derived genomic allele for K700E, chr2:197402110 T>C, matches the ClinVar representation, which is one independent confirmation.

Implemented on 2026-08-08 as `allele_fraction.py` and the `allele_fraction` rule. It drives `samtools mpileup` at each of the 16 edit positions that carry an intended substitution, over every library at once, and writes reference and alternative counts per library per site. Reads need mapping quality 30, which keeps STAR's uniquely mapped alignments, and base quality 20; BAQ is off and the depth cap removed, since both would make an allele fraction depend on coverage.

Two things fall out of it. The alternative fraction at a library's own site is an RNA-level editing efficiency, to be read against the lab's gDNA number rather than as a reproduction of it, since allele specific expression and nonsense mediated decay both separate the two and that separation is the interesting part. And the same table read off the diagonal is a sample swap and contamination check, free because one mpileup call at one position already returns a column per BAM.

Coordinates are 1-based in the metadata, in `conditions.tsv`, in `samtools mpileup -r` and in the pileup output. The script compares the reference base the pileup reads out of the FASTA against `genome_ref` at every site and aborts on a mismatch, which is what an off-by-one anywhere in that chain looks like. `tests/` has a synthetic reference and BAM that assert both the correct position and the rejection of a one base shift.

Two limits are known in advance. The measured allele fraction in RNA is not the DNA editing efficiency, because a premature stop triggers NMD and depletes its own transcript, so G241ter should read lower in RNA than in DNA and that discrepancy is a result rather than a failure. The intergenic controls are not transcribed and cannot be confirmed from RNA at all; those rows are reported as uncovered, not as failed.

SF3B1 autoregulates through a poison exon, so total SF3B1 expression is itself a readout and is reported per condition.

## Layout

- `config/` the facility csv, the derived sample tables, the reference definitions
- `workflow/` Snakefile, `rules/*.smk`, `envs/*.yaml` (one environment per tool), `scripts/`
- `docs/adr/` decision records, one per choice that would be expensive to reverse
- `resources/`, `results/`, `logs/` generated, git ignored

## To do

Open items only. A completed item is recorded in the code, in an ADR, or in the prose above.

### Setup

- [ ] Keep detrimental and neutral in the fitness columns; the updated csv reverted them to TRUE and FALSE
- [ ] Keep SEPT2 in the literature gene list; the updated copy spells it SETP2

### Cluster and download

`config/datasets.tsv` resolves 200 datasets for the 24 priority libraries, with all read counts matching, and is committed for all 54.

- [ ] Keep the 24 priority libraries and the other 30 separable when publishing, so the second set can be dropped later
- [ ] Run `make openbis-login`, then `make openbis-check`, and read the byte total
- [ ] Decide where the fastq lands, from the byte total, and run the download

### Alignment and coverage

- [ ] Serve the hub from a public URL and inspect K700E against controls at SF3B1 and at a known sensitive intron
- [ ] Check the merged BAM record count against the fastq read count before any fastq is deleted
- [ ] Point the uniform read set at the merged BAM for the 46 single-pool libraries, where the two are identical; only the 8 topped up ones need a filtered copy
- [ ] Measure the merged BAM against the fastq byte total, to replace the 13 percent estimate for what the unmapped reads add
- [ ] Raise `coverage.max_literature_figures` past 9, which was sized for the K700E gene set
- [ ] Widen `igv_regions` beyond the literature list, to the top scoring event windows, and publish the IGV slices
- [ ] Check the per gene 125 against 150 count ratio inside the eight libraries sequenced in both pools, against expression level and gene length
- [ ] Carry the fraction of 150 nt reads as the covariate, not a topped up flag
- [ ] Read the integration report: whether an edit's differentially expressed genes and its mis-spliced genes overlap more than chance, and whether they share direction
- [ ] Offsets for the expression side. STAR gene counts carry no transcript lengths, so an isoform switch at constant gene output is invisible to edgeR here
- [ ] Rename `pooled_junctions`, which shares the word with the sequencing pools

### QC

- [ ] Decide whether `d6_C2_r3` stays, from its alignment statistics and its rRNA fraction rather than its cluster count, since usable depth matters more
- [ ] Read the RNA allele fractions against the lab's gDNA numbers, once the rule has run
- [ ] SF3B1 expression and poison exon inclusion per condition
- [ ] Give MultiQC a sample metadata table from `samples.tsv`, so condition is a column in the general statistics

### Splicing

- [ ] Re-sweep cstat and the read threshold on top of the corrected FDR, over all 17 contrasts, and amend ADR 0007 with the result
- [ ] Pick the read threshold from the control count as an empirical FDR, once the cstat 0.05 run has recomputed the grid for all 17 contrasts; 10 reads gives 7 control calls against K700E's 201, and 20 gives 1 against 146
- [ ] Read the cstat 0.02 sweep against 0.05; another rerun if it still gains calls at a fixed control count
- [ ] Compare the deltaPSI distribution of the control-control events against K700E's, and set the threshold from it
- [ ] Measure what `--allow-clipping` recovers. `read_outcomes.txt` cannot say, since rMATS increments `CLIPPED` only when it rejects a read for clipping, so with the flag on the count is 0 by construction in all 61 libraries. It needs one prep without the flag, or a count of soft clipped alignments in a BAM
- [ ] Run rMATS `--paired-stats` on the 3 against 3 sub-contrasts as a plate diagnostic, keeping the pooled test as the primary, and compare against the unpaired run
- [ ] Carry `replicate` as a blocking factor wherever a model has a design matrix
- [ ] State the rMATS annotation bias wherever its numbers appear in the report
- [ ] Report the intersection of the chr10 and chr6a hit sets as the headline
- [ ] Re-read the P363P demotion against the 1709 event control-control floor
- [ ] Ask the lab for the delivery vector sequence, add it as a contig, and carry per library editor and pegRNA expression as a covariate
- [ ] Report the expression side with `glmTreat` at log2 0.585, so the counts are comparable with the single cell figures rather than with the plain FDR cut
- [ ] One `--statoff` run over all 54 libraries, so the per library inclusion and skipping counts feed a beta-binomial model carrying pool, allele fraction and condition
- [ ] Dose response on the RNA allele fraction, which is testable within K666R alone: 3.0 to 15.4 percent in one population
- [ ] Candidate cryptic junction enumeration, with decoys
- [ ] LeafCutter clustering and differential test, `--min_samples_per_intron 2`
- [ ] LeafCutter2 NMD annotation
- [ ] PAPA, for alternative last exons and intronic polyadenylation
- [ ] Intronic coverage ratio, as the intron retention stand-in
- [ ] Grouped test by consequence, and per condition exploratory tests. Nonsense is one condition, so that group is its own contrast and must not be reported as a group
- [ ] Read G241ter as loss of function against the missense change of function: a missense whose events overlap it heavily is acting by losing activity rather than by shifting 3' splice site choice
- [ ] Check the direction of SF3B1 poison exon inclusion in G241ter, where autoregulation should push output up. First locate the annotated poison exon in the GTF and confirm whether rMATS enumerates it at all; the low-PSI SF3B1 events currently in the tables are removed by the PSI floor and are flat when the floor is lifted
- [ ] Test low-inclusion events on a ratio rather than an absolute dPSI. A poison exon at PSI 0.003 cannot reach |dPSI| 0.1 however much it changes, so the current call rule cannot see autoregulation whatever the read threshold is
- [ ] Check hits against `config/sf3b1_literature_misspliced_genes.csv`
- [ ] Scale effect sizes by editing efficiency
- [ ] Report

## Next round

Six questions from the lab, and one that decides how the other five are read, which goes first. Each section says what is answerable, what is not, and what the answer would rest on.

### Citing published data

Any report reading a published dataset opens with the citation and a link to the paper and to the accession, before any figure.

### Metadata provenance

Two tables arrived in the umbrella repository, plattlab/platt_sf3b1_prime_editing, on 2026-08-24, `data/paired_lfc_results.tsv` and `data/mixscape_fraction_and_editing_efficiency.tsv`, both from the wet lab with no provenance beyond a shared link. They will change, so anything computed from them has to say which version it was computed from.

- [ ] Read both tables through one loader that records the umbrella repository commit and the sha256 of each file, and prints both in every report header beside the render date
- [ ] Pin the umbrella commit rather than tracking its tip, and treat a changed hash as a reason to rerun
- [ ] Keep the derivation in this repository. `config/metadata_total_rnaseq.csv` stays the library level annotation; the two new tables are joined to it by variant, not merged into it

### Cross-table checks

The positions agree everywhere. Every one of the 16 edited conditions has an `id` in the fitness table encoding a chr2 position, and all 16 match `config/conditions.tsv` exactly. The alleles look opposite because the fitness table writes them on the SF3B1 coding strand, so K700E is `A>G` there against `T>C` here, and all 16 are exact reverse complements, which is an independent confirmation of the coordinate chain.

The useful part is P363P. The fitness table places it at chr2:197408397 A>C, which is chr2:197408397 T>G on the genome and is the corrected position, not the 197408043 the original metadata csv carried.

Names still need mapping. The nonsense variant is `G241ter` here and `G241*` in both new tables. The intergenic controls are `chr10` and `chr6a` here, which resolve to `intergenic_chr10_118418112` and `intergenic_chr6_130585787` in the fitness table. The mixscape table names its two `chr4` and `chr6a`, so the single cell screen used chr4 where the bulk used chr10, and only `chr6a` is shared between the two experiments.

The single cell side is gene level, not probe level, and its variant coverage does not match ours. `d6_mixscape_ko_only_de_full.tsv` carries 12301 gene symbols over 15 perturbations, including `R318*` and `R387W`, which are not in this experiment, and excluding N626D and both synonymous conditions, so the synonymous controls have no single cell counterpart at day 6. Some symbols are deprecated, `DEPRECATED_ERP29` among them, which will not join against GENCODE without work.

- [ ] Write the variant name mapping as a checked-in table, not as a `gsub` inside a report
- [ ] Confirm with the lab that the screen's `chr4` and the bulk's `chr10` are different intergenic sites, and decide whether a control that differs between the two experiments can carry a cross-assay comparison at all
- [ ] Decide what `NTC` in the single cell object pools, since a control of a different pair is not the same baseline as the bulk one
- [ ] Add the coordinate cross-check to the test suite: positions against the fitness table ids, alleles as reverse complements
- [ ] Resolve the deprecated gene symbols on the single cell side before any bulk against single cell join, the same way `resolve_gene_list.py` already does for the literature list

### 0. K700E in a heterozygous background

HAP1 is haploid, and the RNA confirms the edited cells carry one allele and it is the edited one. The alternative fraction at each condition's own edit site, over libraries with at least 20 reads there, tracks the day 6 editing efficiency one to one: median ratio 1.015, A1076V 54.6 percent RNA against 54.3 percent cells, K700E 39.2 against 35.3, K666R 10.6 against 10.6. G241ter is the one departure, 3.0 against 28.8, which is the nonsense mediated decay prediction from the genotype QC section.

Every SF3B1 hotspot mutation in cancer is heterozygous: the gene is essential, the mutations are change of function, and the published phenotype is always a mutant allele acting alongside a wild type one. Here there is no wild type allele, so effect sizes are not on the same scale as any published one and anything requiring wild type SF3B1 to be present cannot appear at all. The single cell screen is HAP1 too, so the heterozygous check has to come from public data.

- [ ] Report the allele fraction against editing efficiency figure as a result, since it is the evidence for hemizygosity and it is already computed
- [ ] Reanalyse a public heterozygous K700E dataset through this pipeline rather than comparing against published call sets. Tang and Brooks 2020, Nat Commun 11:1438, is nanopore full length cDNA from CLL patients with and without SF3B1 mutation, where the CLL hotspot is K700E and the samples are heterozygous primary cells
- [ ] Alsafadi 2016, Nat Commun 7:10615, is uveal melanoma tumours and cell lines carrying R625 and K666 mutations, short read, and it is the source of the 10 to 30 nt cryptic 3 prime site description this pipeline is built around. K666R and N626D are in our panel, so it is the matched comparison for those two rather than for K700E
- [ ] Find the isogenic knock-in short read sets, K562 and Nalm-6 from the Darman 2015 line of work, and check whether raw data is deposited or only supplementary tables. Those knock-ins are heterozygous, which is the property that matters here; K562 is also near triploid and that has to be said wherever it is used
- [ ] State the hemizygosity caveat wherever a HAP1 effect size is compared with a published one, in the reports and not only here
- [ ] Ask the lab whether a heterozygous knock-in is worth making for K700E alone

### Editing efficiency, what it now is

The `editing_eff` column in `config/metadata_total_rnaseq.csv` is the day 6 `editing` value from the screen, per replicate, and the condition mean reproduces the screen number exactly. The new table adds the time course: editing rises steeply between days for the tolerated variants, A1076V going 30.5, 54.3, 79.1 percent at days 4, 6 and 9, so only day 6 is the right one for this experiment. It also adds transduction efficiency, `pos`, which runs 44 to 74 percent for most variants and 10 to 23 percent for the three nonsense ones; `cor_editing` is `editing` divided by the transduction fraction and comes out at 180.9 percent for G241ter at day 6, so it cannot be used as a dose variable as it stands.

What it takes away is the reading of editing efficiency as a technical covariate. For G241ter, G330ter and R318ter the editing efficiency falls over time, 29.0 to 28.8 to 13.5 percent for G241ter, while it rises for everything else, and their transduction efficiency is a third of everyone else's from day 4 onward. Edited cells are being selected against, so editing efficiency at day 6 is partly an outcome of the variant's fitness cost, and regressing a phenotype on it removes part of the phenotype.

- [ ] Keep the raw day 6 `editing` as the dose variable, and say why `cor_editing` is not used
- [ ] Report the day 4 to day 9 editing trajectory per variant beside the fitness trajectory
- [ ] Use the RNA allele fraction as the second, independent dose measure. It agrees with the metadata everywhere except G241ter, and the disagreement there is interpretable
- [ ] Treat any efficiency adjusted result as a range between adjusted and unadjusted rather than as one number, because the adjustment is partly collinear with the phenotype

### 1. Editing efficiency behind the DEG against splicing correlation

The dose section of `integration.html` has the marginal correlations against efficiency and the matched efficiency pairs. It does not have the correlation the question asks about.

- [ ] Report the Spearman between DEG count and splicing event count across the 16 edited conditions, with a bootstrap interval, so the correlation being explained is stated before it is explained
- [ ] Partial Spearman of that pair given day 6 editing efficiency, beside the two marginals, and repeat with RNA allele fraction as the dose variable
- [ ] Repeat on effect sizes rather than counts: median |dPSI| over called events, median |log2FC| over called genes. A count confounds effect size with power
- [ ] Run the same correlations against sequencing depth and against the number of features tested per side, which move both counts for reasons unrelated to the edit
- [ ] Draw the per variant residuals from the efficiency fit, since which variants sit off the line is the readable part
- [ ] State the ceiling in the report: dose and variant identity are collinear, one efficiency per variant, and efficiency is partly set by fitness. A partial correlation removes the part of the ranking monotone in efficiency and decides nothing about mechanism

### 2. Splicing event number and class against fitness

Fitness is no longer two labels; it is a log fold change against day 2 at six timepoints in triplicate, with per variant standard errors and depletion thresholds against three separate control classes. The binary annotation in `config/metadata_total_rnaseq.csv` does not reproduce from it: W658C is annotated neutral at both days and has `lfc_mean` of -2.32 at day 19, depleted against all three thresholds; A1076V, K666R, N626D and R739G are annotated neutral and are flagged depleted against the intergenic threshold; K741E, L747W and T358A are annotated neutral at day 9 and detrimental at day 19, which the trajectories support.

- [ ] Replace the binary fitness annotation with the day 19 `lfc_mean`, and keep the label only as a coarse grouping for figures. Ask the lab which version the annotation came from before overwriting it
- [ ] Regress splicing event count and DEG count on continuous day 19 fitness, over the 16 edited conditions, with `lfc_se` carried rather than discarded
- [ ] Use the day 6 fitness value as well, since day 6 is when the RNA was taken and day 19 is 13 days of selection later. If the two give different answers, that difference is the survivorship point
- [ ] Test the event class composition against fitness. A3SS share is the pre-specified single number and the rest of the composition is exploratory
- [ ] Adjust for editing efficiency, and report adjusted and unadjusted, for the collinearity reason above
- [ ] Read G241ter separately. It is one condition, one mechanism, the strongest phenotype and a depleting one, and it is the point most likely to carry any correlation on its own
- [ ] Check whether the fitness table's 96 variants overlap the panel enough to place our 16 in the full distribution, which is a better statement than a 16 point regression

### 3. Literature comparison, against Alsafadi 2016 at event level

`config/sf3b1_literature_misspliced_genes.csv` carries a name, citations, the mutant and the cancer type, with no coordinates and no event classes, so it gives a hit rate per edit, which is still unreported, and no more. The event level comparison comes from public processed data instead. E-MTAB-4097 is Alsafadi 2016: 74 primary uveal melanomas, 100 bp paired end, first strand, TopHat 2.0.6, hg19, with one `<sample>.junctions.bed` per tumour on the BioStudies FTP and an SDRF mapping sample to genotype and to file prefix, both fetchable without credentials.

In a TopHat junctions.bed, `chromStart` and `chromEnd` span the junction including its two anchor blocks, so the intron is `chromStart + blockSizes[0]` to `chromEnd - blockSizes[1]`, and column 5 is the supporting read count. Grouping by shared donor gives competing acceptors, and the ratio of their counts is a PSI comparable with the rMATS `IncLevel` for A3SS. One wild type sample has 251130 junctions, 39721 donors with more than one acceptor, and 4226 competing pairs 10 to 30 nt apart.

The genotypes are 58 wild type, 8 R625H, 4 R625C, and one each of R625G, R625L, K666M and K666T. We have no R625 in the bulk or in the 96 variant screen, and K666R against their K666M and K666T is 1 against 2, so the residue matched comparison has no power and the pooled one is the comparison to make: 16 mutant tumours against 58 wild type, read as one heterozygous cryptic acceptor signature, which rests on the 10 to 30 nt phenotype being shared across the hotspots as Alsafadi claims. The question that then becomes answerable is whether different hotspot residues converge on the same acceptors or only on the same class of event.

Their tumours are primary tissue with variable purity and stroma, and the junction counts are not depth normalised, so the per donor ratio is the unit rather than the counts.

#### Lifting hg19 to hg38

Their coordinates are hg19 and ours are GRCh38, and both use UCSC contig names, so the join needs a liftover. `hg19ToHg38.over.chain.gz` is on the UCSC golden path, and liftOver goes in its own environment file rather than into `ucsc.yaml`, since an environment is a rerun trigger. Lift the two splice sites separately, as 1 bp features carrying the junction id, and reassemble, since lifting the intron as one interval can succeed while its internal structure changes.

- [ ] Add a `liftover.yaml` environment and a rule fetching the chain file, with its own checksum row
- [ ] Fetch the 74 junction files and the SDRF, and record their md5 the same way as the cluster inputs
- [ ] Parse the anchors rather than the outer coordinates. A test with a hand-written BED12 row and its known intron pins that arithmetic
- [ ] Lift donor and acceptor as separate 1 bp records, and drop a junction unless both land on the same contig and the same strand
- [ ] Recompute the donor to acceptor distance after lifting and require it to match the hg19 value
- [ ] Recompute the spacing between competing acceptors after lifting, since the signature is 10 to 30 nt and an offset of a few bases would move events in and out of the window
- [ ] Run the lifted acceptors through the AG check `acceptor_windows.py` already does, which verifies the liftover independently and reuses code that exists
- [ ] Report the number of junctions dropped at each step. A junction that failed to lift is missing, not absent from the tumour
- [ ] Pool the 16 mutants against the 58 wild types, per competing acceptor pair, and test the usage ratio
- [ ] Ask whether the acceptors gained in the pooled tumours are the ones gained in K700E, W658C and K741E, our three strongest edits
- [ ] Report the hit rate per edit over the 62 gene literature list as the secondary, gene level table
- [ ] State the three differences the comparison carries: HAP1 against primary tumour, hemizygous against heterozygous, and different residues

### 4. Missplicing similarity against DEG and cNMF similarity

Jaccard on called sets is driven by set size, which is driven by power, so the correlation matrices are primary.

- [ ] Build a variant by variant splicing similarity: correlation of dPSI over the events tested in both contrasts, with Jaccard on called sets as the secondary. The fixed event set from ADR 0008 is what makes the first well defined
- [ ] Build the same on expression: correlation of log2FC over genes tested in both, Jaccard on DEG sets secondary
- [ ] Compare the two matrices with a Mantel test, permuting variant labels
- [ ] Check the ordering against `splicing_event_overlaps_across_edits.html`, which draws the same structure as UpSet panels

#### The cNMF programmes as a weak third matrix

The outputs sit in the screen's own output tree under `output_notebooks/cnmf_module_analysis_d4d6d9/cnmf/`: `top_genes.k_15.dt_0_35.tsv` is 100 genes by 15 programmes, `spectra_scores.k_15.dt_0_35.tsv` is 15 programmes by 12259 genes, and `usage.k_15.dt_0_35.tsv` is 88443 cells by 15 programmes with the day in the barcode suffix. `program_i` in the usage and spectra files is column `i+1` of the top genes file, checked by comparing the highest scoring genes of each. The parameters that produced them are not the ones in the checked-in config, which carries `density_threshold: 2.0` and `consensus_k: null` while the filenames carry k=15 and dt=0.35, so cite the filenames.

Most of the 15 programmes are generic cell states: 6 is S phase (UHRF1, E2F1, WDR76), 7 is G2/M (TOP2A, KIF23, CDK1), 4 is replication-dependent histones (H1-2, H4C3, H2AC12), 8 is the integrated stress response (PSAT1, TRIB3, MTHFD2), 5 is SREBP and cholesterol (SCD, HMGCS1), 14 is mitochondrial content, and 15 is heat shock (HSPA1B, DNAJB1). Measured at day 6 over the 83 guides with at least 100 cells, the between-variant spread in mean programme usage runs from 0.9 to 3.7 times the sampling noise and sits between 1.1 and 1.8 for ten of the fifteen. Programme 8 is the exception at 3.7 and it tracks fitness, Spearman -0.55 against the day 19 log fold change, while programme 4 gives +0.39 against day 6 fitness and programme 6 +0.35 against day 19. So the programmes that separate the variants separate them in the order fitness already does, which is why this is a diagnostic rather than a third similarity matrix.

Four things limit that measurement and belong in the report beside it. The cells are `moi == 1` with a tested guide assignment, not the mixscape perturbed subset, so unedited cells carrying a guide dilute any variant effect and the spread is a lower bound. The noise floor treats each cell's usage as an independent draw with the pooled per-cell standard deviation, ignoring batch structure within day 6 and assuming the per-variant distributions differ in mean and not in shape. The factorisation was fitted over d4, d6 and d9 together and only day 6 is used here, so a programme whose usage is mostly a day effect looks flat within day 6 and is not flat overall. And the unit is the guide, not the variant: two guides for one variant are two rows, and the 83 include the intergenic controls.

- [ ] Add a `cnmf_programmes` rule pulling the three tables with the same commit and hash stamping as `variant_metadata`
- [ ] Repeat the spread and fitness correlation on the mixscape perturbed cells before concluding anything from it
- [ ] Put the programme usage against fitness panel in the report, with all four limits above stated next to it
- [ ] Test our called misspliced genes and our bulk DEGs for enrichment in each programme's spectra, which is the gene level question and does not depend on the usage matrix
- [ ] Read the result against the survivorship claim in the single cell README, that at late timepoints bulk carries a death signature single cell DE does not. Our bulk is day 6, so day 6 is the comparison

### 5. Splicing from the single cell data

The assay is 10x Flex, fixed RNA profiling, not 3 prime capture: the whitelist is `737K-fixed-rna-profiling.txt` and the panel is `metadata/gene_probes_v1.txt`. Counting was done with `cyto workflow gex`, not Cell Ranger, whatever the project README says, so there is no alignment step and no BAM, and junction reads do not exist without recounting from the fastq the screen holds.

What does exist is better than a BAM for this purpose. The panel is 54580 probes of 50 nt over 19068 genes, three probes for most genes, and `output/gex_d{4,6,9,9_old}/metadata/features.tsv` has one row per probe, so `counts/output.filt.h5ad` is a probe level count matrix and the combined object the lab points at is the gene level summary built downstream. A probe whose 50 nt target spans an exon junction only ligates when that junction is used, so its count relative to the other probes of the same gene is a usage ratio, which is what PSI is.

Two consequences. There is a splicing readout here, restricted to whatever junctions the panel happens to cross. And the gene level counts are not clean expression: a variant that changes splicing under a probe changes that gene's Flex count without changing its expression, so part of the single cell DE is missplicing read as downregulation. SF3B1 itself has one probe in the panel, so the poison exon and autoregulation are not measurable on this side.

- [ ] Map the 54580 probe 50-mers to GRCh38 and count how many split across an intron. If that number is small, question 5 is answered no and the rest of this section does not run. Do this first
- [ ] Intersect the junction spanning probes with the rMATS event set and report how many called events any probe can see. That count is the honest scope of the question
- [ ] Pull the probe level h5ad per day plus the cell to variant assignment, and pseudobulk probe counts by variant and day
- [ ] For each testable event, compare the junction probe against the other probes of the same gene, mutant against `NTC`, and read the result as direction agreement with the bulk dPSI
- [ ] Quantify the confound in the other direction: for genes where a probe is affected, compare the single cell log fold change computed from all probes against the one computed from unaffected probes only. That is the size of the missplicing contribution to the existing DE tables
- [ ] Redo the bulk against single cell DEG concordance on the current bulk data, keeping the perturbed subset and the all cell version as separate comparisons, and recording which day is matched against day 6 bulk
- [ ] Write the ADR for the single cell integration: which day, which cell subset, which effect size, probe level or gene level, and what a disagreement between the two assays is allowed to mean

### Splicing thresholds, and whether rMATS reruns

What is configured now: cstat 0.05, FDR 0.05, |dPSI| 0.1, `min_reads_per_replicate` 20, `psi_floor` 0.05. On A3SS that returns 363 K700E calls and 0 in the control against control contrast, which is a defensible setting and the most conservative corner of the sweep.

`psi_floor` is the near-constitutive filter. `rmats_event_stats.py` takes each event's PSI across all 53 libraries and records the 5th and 95th percentiles; `variable_events` then drops any event whose 95th percentile is below the floor or whose 5th percentile is above 1 minus the floor, since neither carries a splicing difference to find and at PSI 0.99 a three read wobble moves dPSI past any cutoff on no biology. 0.05 is the protocol's value; the departure is that it is decided once over every library rather than inside each comparison, which took the control from 6 A3SS calls to 33 while K700E went from 177 to 231. ADR 0008.

The earlier conclusion that cstat 0.05 needs no rerun was drawn from the all-class total, which is dominated by MXE and SE. On A3SS alone it does not hold. K700E A3SS calls against control A3SS calls, at floor 0.05 and |dPSI| 0.1:

```
reads    cstat 0.01     cstat 0.02     cstat 0.05     cstat 0.1
   40     482 /   8      418 /   7      278 /   0      142 /  0
   20     774 /  36      606 /  11      363 /   0      185 /  0
   10    1167 / 174      885 /  61      480 /   1      242 /  0
    5    1674 / 417     1259 / 179      687 /  20      353 /  5
```

Read as yield at a given empirical false discovery rate, the frontier is 363 calls at 0 percent, 480 at 0.2 percent, 606 at 1.8 percent, 687 at 2.9 percent and 774 at 4.7 percent. cstat 0.01 is not on the useful part of it: head to head at 20 reads it returns 774 calls against 36 controls where 0.02 returns 606 against 11, so it buys 168 calls by taking the false rate from 1.8 to 4.7 percent; at 40 reads the two sit at the same 1.7 percent, and at 10 and 5 reads it is 14.9 and 24.9 percent against 6.9 and 14.2.

The reason is what cstat is. It is not a p value cutoff, it is the null: rMATS tests whether |dPSI| exceeds cstat, so it is an effect size threshold inside the likelihood ratio test, and it and the |dPSI| filter are the same control applied twice. At 20 reads on A3SS, moving |dPSI| from 0.05 to 0.1 removes 0 percent of the calls at cstat 0.1, 5 percent at 0.05, 28 percent at 0.02, 39 percent at 0.01 and 52 percent at the rMATS default. At cstat 0.1 the filter is a no-op; below that, more of the reporting threshold is enforced by a cut on a point estimate, which carries no error control.

So the real choice is two settings. cstat 0.05 as configured gives 363 A3SS calls with 0 in the control and a |dPSI| filter that removes 5 percent; cstat 0.02 gives 606 with 11 in the control, 1.8 percent, and leans on the point estimate filter for 28 percent of them. Prefer moving cstat over dropping the read threshold: twenty reads per replicate is a statement about whether an event is measured well enough to have a PSI at all, while cstat is a statistical choice, and loosening the second is easier to defend.

The dPSI cutoff is not what controls the false rate here. At cstat 0.02, 20 reads and floor 0.05, moving |dPSI| from 0.1 to 0.05 takes A3SS from 606 calls to 839 and leaves the control at 11, so 233 calls are spent on a cutoff that buys no false discovery control at that setting. The argument for keeping 0.1 is comparability with Uguen 2026 and most of the SF3B1 rMATS literature, which report at FDR 0.05 and |dPSI| 0.1.

- [ ] Decide between cstat 0.05 as configured and cstat 0.02, both at 20 reads, |dPSI| 0.1 and floor 0.05. 363 A3SS calls at a measured 0 percent against 606 at 1.8 percent. Do not go below 0.02
- [ ] If 0.02: rerun the 17 production contrasts. Post jobs only, over the kept prep output, so no BAM is read again
- [ ] Report the A3SS count as the headline and keep the all-class total secondary, since the two disagree about which setting is best and the experiment is about 3 prime splice site choice
- [ ] Amend ADR 0007: the sweep is complete over 17 contrasts, the class-specific frontier is the basis for the choice, and the all-class total is recorded as the reason the first reading was wrong
- [ ] Decide the dPSI cutoff explicitly. Keep 0.1 for comparability with the published work, or drop to 0.05 and report both; do not leave it as a filter assumed to be controlling something it is not
- [ ] Refresh the whole local `results/` copy before reading any other number off it. Two calibration tables were 8 days stale and nothing said so
- [ ] Delete or ignore `results/splicing/rmats/uniform/` and `merged/`. Both hold 13 directories named for the old pairwise contrasts, `A1076V_vs_chr10` and the like, from before the controls were pooled in ADR 0002. They read as current and are not

### Tang and Brooks 2020, what its supplement holds

Tang et al. 2020, Nat Commun 11:1438, https://www.nature.com/articles/s41467-020-15171-6: nanopore full length cDNA from CLL patients with and without SF3B1 mutation, analysed with FLAIR, where the hotspot is K700E and the samples are heterozygous primary cells.

Supplementary Data 10 is Source Data, one sheet per figure panel rather than a call set, and the event counts are small. `Fig3a` is 38 events with the donor, the canonical acceptor, the alternative acceptor, a short read dPSI, a long read dPSI and a median junction coverage, which is the competing acceptor geometry with both technologies on the same events; 17 of the 38 shifts fall in 10 to 30 nt and five run past 2 kb, so the set has to be filtered on the shift before use. `Fig3b` looks like 73895 CLL events and is not: 73882 rows are the GENCODE v24 background of annotated distal acceptors and 13 are CLL, whose distances run from 16 to 76 nt with a median of 27. `Fig4b` is 38549 retained intron coordinates with a PSI per sample, `Fig4c` is 70 retained introns with a dPSI, and `Fig4f` is 67 sequences 50 bp either side of an acceptor, directly comparable with the logos in `cryptic_acceptor_logos.html`. Retained introns are the paper's headline result and RI is enriched 1.5 fold in our K700E calls, so `Fig4b` and `Fig4c` are the parts with enough rows to carry a comparison.

GENCODE v24 is GRCh38, so this dataset needs no liftover; that step is for Alsafadi alone. These are CLL patient samples, so the reads are unlikely to be openly deposited and the supplement is probably the ceiling, sizing the comparison to 38 3 prime splice site events and 70 retained introns.

- [ ] Read the `Source` column of Fig3b and use the 13 CLL rows, not the 73895
- [ ] Filter Fig3a on the shift before calling it a cryptic acceptor set
- [ ] Read the data availability statement and record what it says, so the ceiling is a fact rather than an assumption
- [ ] Check whether Supplementary Data 3 to 9 carry fuller tables than the Source Data does
- [ ] Compare their retained intron direction against ours, which is the claim with enough events on both sides
- [ ] Confirm the assembly from the methods rather than inferring it from GENCODE v24

### Reports and rules still to build

- [ ] `flex_splicing.Rmd`, question 5, staged. The first rule maps the 54580 probes to GRCh38 and counts how many cross an intron near a called event; the rest is built only if that number is usable
- [ ] Report the expression side with `glmTreat` at log2 0.585 beside the plain FDR count. A config change and a panel in `edger_dge.Rmd`, not a new report

### Reports without the BAMs

Snakemake does not reach back past the tables. `snakemake -n --rerun-triggers mtime` for `splicing_rmats.html`, `integration.html`, `alignment_qc.html` and `cryptic_acceptor_logos.html`, in a tree with no BAM and no fastq, plans five jobs: the four reports and `edger_dge`. An intermediate that is gone is pruned as long as the file the report reads is there, so the exposure is the tables rather than the BAMs. ADR 0027 settled where they live: the durable subtrees are written to the durable root, `make publish` is gone, and every report reads durable inputs only, which `tests/test_durable_paths.py` asserts.

- [ ] Optional. `splicing_rmats.Rmd`, `integration.Rmd` and `splicing_event_overlaps_across_edits.Rmd` read the raw MATS files and apply the filters and the FDR recomputation in R, so each render reads 26M rows. Two derived tables would carry what they draw: one row per called event across contrasts, a few thousand rows, and the PSI per library and gene behind the distance figures, about a million. That would cut the render from tens of minutes to seconds and take the raw MATS files off the durable root, at the cost of rewriting the load chunk of three reports

### Structure arm

Since 2026-11-26 the HEAT repeats are those of Cretu et al. 2016, Supplemental Data S1, and the hotspot region is H4 to H7, residues 606 to 758 (ADR 0051). The readings below were written with the earlier HEAT 4-8 groups.

`sf3b1_structure.html`, ADR 0029. Each edit placed in the RNA-free core 5IFE and in each RNA-bound entry, 9K1R and 6FF7, against the branch point adenosine, the RNA and the SF3b partners, with the numbering checked against UniProt at every modelled residue and the adenosine found from the pocket geometry. A1076V and A1190E line the pocket and are middling on every readout; in 9K1R the HEAT 4-8 edits are 3 to 11 A from the intron, and distance to the intron ranks the edits by effect while distance to the adenosine ranks them the other way. SUGP1 is in neither entry.

- [ ] A pairwise table exists, and no deposited entry with RNA puts anything between G915 and A1076 (12 entries scanned by hand, closest midpoint 13.2 A in 8I0R). That scan is not in the workflow; decide whether it should be
- [ ] A SUGP1 interface distance, from Zhang et al. 2023's model if it is deposited; not from a predicted complex
- [ ] Decide whether the E902K table from Seiler et al. 2018 (49 junctions, six tumours, downstream shifts of 30 to 4500 nt) is worth a section; it does not describe a 10 to 30 nt phenomenon

### Cohort sharing arm

The sharing analysis compares splice site sets on coordinates alone: our 13 edits, UVM (Alsafadi), CLL (Tang), the Seiler bladder junctions, and 17 TCGA mutation groups from the SplAdder quantification served by OncoSplicing, lifted from GRCh37 with 69097 of 69098 sites landing. Eleven of the 17 TCGA groups rest on one or two carriers and call two to three times more events than the twelve carrier breast group, which is noise rather than biology. SplAdder covers 32 of the 33 TCGA cohorts and lacks leukaemia, so the two K700E and one K666N carriers there are absent from this arm. ADR 0033 and ADR 0034.

- [ ] UpSet panels per class, which were asked for and are not built
- [ ] Run the styler over `cohort_sharing.py`, `spladder_events.py` and `class_fingerprint.py`
- [ ] Exercise the SplAdder rules end to end. The nine PSI matrices were placed into `resources/` by hand after a direct download, so `spladder_psi`, `spladder_events` and `spladder_liftover` have never run from a clean tree. `cohort_sharing` and `cohort_report` have, on 2026-09-07
- [ ] Decide what happens to the class fingerprint work. `class_fingerprint.py` and its four tables are still built and its section is out of the report; either it earns a place or the rule goes

### Sample embedding arm

ADR 0035. The unit is the sample: every TCGA tumour of the nine SplAdder cohorts, every uveal tumour, the six CLL samples and the 54 HAP1 libraries as standardized PSI deviations from their own cohort's wild type, on the events the edits call and SplAdder quantifies. Carriers are every single missense SF3B1 mutator, at any residue. `sample_embedding.py`, `spladder_catalogue.py`, `embedding_power.py`, rules `spladder_catalogue`, `spladder_catalogue_liftover`, `sample_embedding`, `embedding_power`, tables under `resources/literature/embedding/`, and the section "Every sample on the shared events" of the cohort report.

The universe is smaller than the calls: of 885 A3SS events called in any edit after the flanking exon deduplication, 166 are in the SplAdder catalogue, 21 of 349 A5SS, 413 of 3769 SE and 152 of 404 RI, since SplAdder carries the events its graph saw in TCGA and a cryptic acceptor of a HAP1 clone is often not among them.

Read on 2026-09-08: the hotspot carriers of breast (K700E), uveal (R625, both sources) and skin follow the HEAT 4-8 edits as a block at rank correlation AUC 0.99 to 1.00 with both nulls cleared, are flat against T358A, G915R, G241ter and the synonymous edits, and move against A1076V (AUC 0.21). Bladder E902K follows A708V (0.89) and none of the HEAT 9-12 edits. The edits inside the HEAT 4-8 block are not told apart.

- [ ] The quantification floor: at 0.8 the acceptor universe is 47 of 166 events, at 0.5 it would be 69, since half the cryptic acceptors are quantified in under 37 percent of the TCGA tumours. The scores skip missing events and the PCA fills them with the baseline, so 0.5 is defensible
- [ ] Repeat the run on the cluster; the tables under `resources/literature/embedding/` were staged from a laptop run of the same script and parameters and marked up to date with `--touch`
- [ ] On the laptop the literature rules need `--config priority_only=false`, as `make euler FULL=1` passes it: with the default the MATS inputs cover the four priority edits and the controls, and the sharing panels show four edits. The staged cluster tables cover all sixteen
- [ ] The uveal and CLL samples are projected on a fraction of the universe. Whether the uveal junction files can supply the exon skipping and retained intron classes is the same open item as in the sharing arm; retained intron cannot come from junction counts
- [ ] The OncoSplicing read count matrices would give a per sample depth filter like the 20 reads per replicate used here. Not downloaded; the PSI matrices carry no depth and an event is quantified or NA
- [ ] Run the styler over the three new scripts and the report section once the numbers are read
