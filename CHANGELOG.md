# Changelog

## 2026-09-09

### Fixed

- The assembled figures page linked its PNGs by repository path, which pandoc resolves against the output directory, so the four figures were missing from the html. save_figure returns the path relative to the page and knitr's existence check, which resolves from the repository root instead, is off
- slurm/08_reports_incremental.sh rejected every plan that had priority_only=false in it. Under pipefail, grep -q exits at the first match and the printf feeding it is killed by SIGPIPE, so the pipeline returned 141 on a match. The guards read the plan from a herestring; test_no_guard_pipes_into_grep_q forbids the pattern in every sbatch script. Job 13370671 exited there before any report was built

## 2026-09-08

### Assembled figures

- assembled_figures.Rmd draws figures 3 and 4 and a supplement to each at A4 width and the print theme, lowercase panel tags, and writes each as PDF, SVG and PNG under results/reports/figures; the page shows the PNG with a caption and links to the vector files
- figures.R holds the panels: perturbed fraction against gDNA editing, DE genes up and down, screen against bulk concordance, the five event classes drawn, called events per class on a pseudo-log axis and their share, cropped rmats2sashimiplot rasters, the literature heatmap with per edit bubbles, cohort sharing, the Jaccard matrix, the acceptor shift direction, and the distances to the RNA and PHF5A in 9K1R. Arms that are off pass an empty path and get a placeholder
- qc-report.yaml gains svglite and ggrastr
- The cohort report's sample distance section is rewritten: the Alsafadi block was support, not biology, since those tumours carry 20 of the 319 events and read as zero elsewhere. Distances are now computed on the 194 events quantified in the five TCGA cohorts with at least ten carriers, as the distance to the K700E mean per cohort, a carrier heatmap with cohort, residue and K700E annotations and legends, and the carrier MDS; cohort_distances.R holds the helpers
- README cut to the diagrams and the essentials; docs on the cluster and openBIS reduced to a paragraph or two, with paths, hostnames, quotas and personal names removed from docs/ and the ADRs

### Every sample on the shared splicing events

- sample_embedding.py places every TCGA tumour, uveal tumour, CLL sample and HAP1 library on the splicing events the edits call and SplAdder quantifies, as standardized PSI deviations from each cohort's own wild type, ADR 0035
- spladder_catalogue.py writes every SplAdder event of four classes as six boundaries for the liftover; the coordinate conventions were measured before being coded and are re-measured at run time, per source, class and strand
- Carriers are every single missense SF3B1 mutator of TCGA, at any residue; truncations and double mutants are other SF3B1 and leave the baseline without joining a group
- Three readouts: an uncentred PCA fitted on every sample, on the tumours alone and on the HAP1 libraries alone; a rank correlation, a cosine and a signature score per sample and edit; and per mutation group and edit the AUC of carriers against wild type with a label permutation null and a sign flip null. The rank correlation is the headline, since a few cryptic acceptors moved by many standard deviations dominate a cosine
- embedding_power.py plants a fraction of an edit's pattern into random wild type tumours and measures recovery across strengths, group sizes and cohorts
- Outcome on the laptop: the breast K700E, uveal R625 and skin R625 carriers follow the HEAT 4-8 edits as a block at rank correlation AUC 0.99 to 1.00 with both nulls cleared, sit flat against T358A, G915R and G241ter, and move against A1076V; bladder E902K follows A708V and none of the HEAT 9-12 edits
- cohort_sharing.py rewritten: every pair is compared inside the intersection of the two pipelines' universes against a hypergeometric null, replacing the shifted null that called every pair with one shared site significant. The edits enter with all four classes from the MATS tables, the TCGA groups through the lifted catalogue with their quantified universe, the uveal set split by residue, and the CLL call set of 337 events; the Seiler junctions are out
- spladder_events.py keys events on the lifted catalogue and writes each cohort's universe; the per-cohort site BED and its liftover are gone
- The report's embedding panels label every edit, carry one legend, and name the cohort prime editing; the distance and deviation heat maps annotate K700E and HEAT 4-8 as yes or no, cut the tree into clusters with a composition table, and carry legend units; a score distribution panel and the other SF3B1 reference group show what the saturated AUCs rest on
- "allele" in the mutation catalogue section is now "variant"; "this project" is "prime editing" throughout the report and the tables
- The cohort report gains the embedding panels, a symmetric cosine distance heatmap and a deviation heatmap with cohort, mutation and status annotated, the AUC matrices, the nearest edit and nearest group tables, and the recovery curves
- ADR 0033 and ADR 0034 written for the SpliceSeq fingerprint and the SplAdder sharing arm of 2026-09-07, which the scripts already cited
- slurm/04 asks for structure_all beside the other arms, so the index on Euler links the two structure reports
- slurm/08_reports_incremental.sh builds the same targets as 04 with nothing forced, refuses a plan without priority_only=false, and exits at once when the tree is up to date

## 2026-09-07

### Published cohorts

- xlsx.py holds the spreadsheet reader the published supplements share; tang_supplement.py imports it and seiler_supplement.py is the second caller
- seiler_supplement.py reads Seiler et al. 2018, Cell Rep 23:282-296: 302 SF3B1 calls in 268 patients with the tumour type and the residue, and the competing acceptor pairs of all eight junction comparisons, ADR 0032
- A pair is two junctions sharing a donor, not a row the table flags as alternative 3 prime: a junction carries several class flags because it has several canonical partners, and every flagged row has to yield a donor-sharing partner or the rule fails
- Coordinates stay GRCh37 with no liftover, since only direction and shift distance are read and neither depends on the assembly
- acceptor_direction_profile.py puts every source on one scale: the fraction of gained acceptors sitting upstream, with a Wilson interval, and Fisher tests without scipy
- The HEAT 4-8 edits gain upstream in 82 percent of 403 window pairs, uveal melanoma 71 percent at R625 and 68 at K666, CLL 88 percent at K700E; E902K goes the other way at 33 percent of 49 pairs against 50 percent for the four other splicing factors of the same pipeline
- Seven of the 16 edited residues are mutated in no patient of the pan-cancer catalogue, and where a residue is mutated the allele often differs: all 17 calls at K700 are K to E, none of the 8 at K666 is K to R
- Only patients with a single SF3B1 call are read, 241 of 268, since one stomach tumour carries five scattered missense changes
- uv_cll_comparison is renamed cohort_comparison and gains a pan-cancer section; the rule, the report index, the README and three slurm scripts move with it

### Structure

- sf3b1_mutant_shift.py superposes a mutant entry on the wild type 9K1R on the shared SF3B1 C-alpha atoms, Kabsch in mmcif.py, and writes every residue and nucleotide's displacement, every SF3B1 residue's and every edit's distance to the intron and to the tract in both entries, and the tract exit angle; the mutant has to match UniProt everywhere but the declared substitution, the wild type branch point has to sit in the pocket of the mutant too, and the RMSD has to stay under a ceiling, ADR 0031
- The branch point is searched for in the wild type only: A36 and A38 of the construct both lie within 4 A of K1071 and the search flips between them, while PHF5A Y36 stacks on A36 alone
- K700E (9K1W) superposes at 0.91 A over 808 residues and R625H (9K1Y) at 1.02; the branch point moves under 0.5 A; the tract moves 1.7 to 7.9 A and its exit turns 44 degrees in K700E, 24 in R625H, over the last three tract steps
- In K700E the tract leaves K700, T703 and I704 and gains E783 and R828 in HEAT 6 to 8; K741 keeps its contact and K666 comes closer; in R625H the same end moves onto the HEAT 4 face around K666 instead
- sf3b1_mutant_structures.html reads only the PDB files, UniProt and the conditions table, so it renders on a laptop

## 2026-09-04

### Answers to the follow-up questions of 2026-09-03

- docs/answers/2026-09-03-follow-up.md carries the prose per question and points at the report section that holds each figure
- README analysis and rule diagrams carry the new rules and the screen arm; config/reports.tsv descriptions name the new sections

### Splicing

- acceptor_direction.py: every called A3SS event by direction of the gained acceptor, shift, window, and annotation status of the gained and lost sites; the lost site's annotation rate is checked as a coordinate convention guard, ADR 0028
- junction_stats.py keeps competing acceptors downstream of the major one as well, with a direction column; alignment_qc draws the downstream usage beside the upstream one
- Inside the 10 to 30 nt window the HEAT 4-8 edits gain upstream in 76 to 88 percent of events; G915R has 10 window events, 9 downstream, A1076V 3, all downstream; no test on those counts
- logo_information.py: a bits logo's height is biased upward by about (K-1)/(2 n ln 2) per position, so the edits with the fewest events drew the tallest logos; the observed totals rank at Spearman -0.93 against the window count, ADR 0024
- No edit's acceptor logo clears a leave-one-out pooled null at its own window count; K666R is the smallest at q 0.21
- Rarefaction to 12 windows takes the Spearman against the window count from -0.93 to -0.36; the Miller-Madow correction alone undercorrects at that n
- Per position null at each edit's own base composition; outside the AG the positions clearing it run with the window count at 0.78, which is a power ranking and the report says so
- event_sharing.py: Jaccard, its own size ceiling, and the overlap coefficient per pair of edits, against a null drawn at each edit's observed size, ADR 0025
- 57 of 105 pooled pairs share more than two lists of their sizes give; the tree separates K700E, K741E, W658C, L747W, R739G, K666R and N626D, cophenetic 0.97
- The overlap coefficient says that block is nested: K666R's 126 events are 93 percent inside K700E's 947
- Rarefying both lists to the smaller one is not done and is recorded as wrong here, since it discards the events that could have been shared
- acceptor_rmats_overlap.py: 86 percent of the acceptors rMATS calls are also a junction level pair, and 75 percent of the 25924 junction level pairs sit on an acceptor rMATS tested as A3SS, ADR 0026
- The STAR against rMATS coordinate offset is measured per strand rather than assumed, 0 on the plus strand and 2 on the minus, and the script refuses when no offset wins

### Structure

- mmcif.py reads mmCIF atoms and chains with no structure library; sf3b1_structure.py places each edit against the branch point adenosine, the RNA and the SF3b partners in the RNA-free core 5IFE and in each RNA-bound entry, 9K1R and 6FF7, with the residue identity at every modelled position checked against UniProt O75533 and the adenosine found from the pocket geometry rather than typed in, ADR 0029
- A1076V and A1190E line the adenosine pocket at 7.0 and 7.4 A in 9K1R and are middling on every readout; K700E, K741E and N626D contact the intron at 3 to 4 A and K666R and W658C line it, so distance to the intron ranks the edits by effect (Spearman -0.54 to -0.60) and distance to the adenosine ranks them the other way
- The same HEAT 4-8 edits are 34 to 47 A from RNA in 6FF7, which models 48 nucleotides around the branch point and none of the intron upstream, against 3 to 11 A in 9K1R, which models that face; the report shows both entries rather than one
- Every pair of edits carries the distance from the midpoint between them to the nearest RNA: G915R and A1076V face each other across 26 A with no modelled RNA between them in either entry
- acceptor_tract.py measures the polypyrimidine tract under the acceptor each contrast disturbs against the acceptors it tests and leaves alone, as a test of the mechanism Zhang et al. 2025 report, with two backgrounds and a label permutation, ADR 0031
- The prediction fails: the tract deficit is generic, -0.17 for the truncation G241ter over 427 events and -0.03 for K700E over 363, and the largest values sit on the contrasts with the fewest calls
- Section 6 of the structure report now says in the text that correlating an edit's distance to the RNA with its event count is close to circular, since the near-RNA edits are the published hotspots
- sf3b1_structure.html asks nine questions in order, from sequence position to which edits face each other, joined to this run's readouts; sf3b1_pymol.py writes the colouring as a PyMOL script per RNA-bound entry and the report exports a print figure
- The UniProt entry is committed under config at entry version 227, and the two mmCIFs are fetched pinned by the checksum of the decompressed file

### Expression and the screen

- Neither the DE gene count nor the splicing event count tracks editing efficiency, Spearman 0.25 and 0.07 against the gDNA number over 16 edits
- The RNA allele fraction is reported beside the gDNA efficiency; they agree except at G241ter, 29 percent of the DNA and 3 percent of the RNA
- Sequencing depth sits beside both, since the event count tracks it at 0.39
- rho against the bulk tracks the size of the edit's response, 0.82 against its DE gene count, and not how much was edited
- Variant clustering on the responsive gene set, both platforms; the closest pairs are the HEAT 4-8 residues on each
- gene_concordance.py writes the responsive set's log fold changes on both platforms, so the clustering is not rebuilt in the report

### Single cell

- cnmf_provenance.py checks what the top gene table is ranked on: the z-scored spectra, in order, for all 15 programs at depth 30, where the raw loadings share at most 15 of the top 30, ADR 0016
- The same rule pins the column to program mapping in order rather than in count, and checks the usage rows sum to 1

### Layout

- check_hollow_directories.py refuses a run when a directory output on scratch exists with no file inside, which is what the purge leaves; slurm/07 runs it before planning, and test_directory_outputs keeps its pattern list equal to the directory() outputs in the rules
- STAR index rules declare SAindex as their output rather than the directory: the purge had emptied both index directories on 2026-08-29 and left them, so Snakemake saw them as present and every first pass failed on a missing genome
- slurm/07_full_rerun_durable.sh runs the whole workflow from the fastq download under the split layout, refuses a config whose durable root is the scratch root, and names an earlier run's durable subtrees left on scratch
- star_log_copy puts each STAR log under qc, so the two QC reports read project storage rather than the BAM directories
- Outputs split across scratch and project storage by a `durable_paths` list in config, resolved by one `results()` function in the Snakefile; `make publish` and `publish_dir` are gone, ADR 0027
- Durable: expression, qc, single_cell, reports, hub, splicing/rmats, and the logs. Scratch: BAMs, coverage, rMATS prep
- test_durable_paths formats the whole plan against a separate durable root and checks every output resolved to the filesystem its subtree names, and that every named subtree is produced
- A dry run with no BAM and no fastq present plans the four main reports as five jobs and no alignment, so the exposure to the purge was the tables, not the BAMs

### Reports

- correlations.R holds spearman_or_na, partial_spearman, a permutation p and the editing dose; cnmf_programs.Rmd and cryptic_acceptor_logos.Rmd stopped carrying their own copies
- square moved into theme.R, where five reports had defined it


## 2026-09-02

### Literature comparison

- CLL acceptors were matched on the far site of each pair, which is not the cryptic one, and reported 0 shared; matching the near site gives 4 of 17, ADR 0023
- The two acceptors of a CLL event are named by distance to the donor, not by the sheet's headers; both are in GENCODE on 27 of the 35 pairs
- Supplementary Data 3 downloaded and parsed, the 337 event call set with per-sample PSI
- Supplementary Data 2 downloaded and parsed, 326699 isoform models giving the 157949 acceptors the CLL long reads detected
- Detection of gained acceptors in CLL tested against the acceptors rMATS tested and did not call: 10.4 against 13.9 percent, Fisher p 0.92
- Residue matched test on UV, exact over the 120 relabellings of the 2 K666 tumours, p 0.758
- K700E against the other edits on CLL detection, odds ratio 0.96
- Shifted null run per edit as well as pooled; K700E supplies 136 of the 154 pooled acceptors, so the pooled row was close to that one edit
- Acceptor comparisons keyed on strand as well as contig and base
- xlsx cells placed by their reference, since a row omits its empty cells
- SDRF genotype counts in config corrected to 14 R625 and 2 K666
- uv_cll_comparison.Rmd and cnmf_programs.Rmd both defaulted their cryptic acceptor param to the pre-stringency copy, not the configured/ one the rule passes
- test_report_defaults asserts every path an Rmd declares is the path its rule passes, resolved by snakemake rather than read off the expressions
- slurm/06_literature_report_only.sh builds the report without snakemake, for when the plan reaches back to purged alignment inputs
- test_report_params also checks that an sbatch render passes every param, since an omitted one silently takes the Rmd default
- slurm/05_literature_rerun.sh submits this arm alone, forcing cll_events, whose script changed while its input and output paths did not
- That script names acceptor_sites.tsv and literature_genes.tsv before planning, since scratch is purged at 15 days and the plan's way of reporting them gone is a few hundred alignment jobs

## 2026-08-28

### Single cell

- cNMF report rule stopped passing a palette the rewritten report does not take
- conditions.R dropped from its inputs, no longer sourced there
- severity renamed pc1_score, the name stated an interpretation as a definition
- Scree and PC1 against PC2, so the components are shown rather than asserted
- PC1 loadings tabled, so the contrast behind the name stays visible
- Clearing the gene set null does not make an agreement program specific, said so
- Concordance matrix ordered along the protein, Spearman rho in every cell
- PC1 called the edit's overall bulk response, rho 0.88, 0.71, 0.65, ADR 0022

### Reports

- index.html over the reports the run builds, grouped by config/reports.tsv
- cryptic_acceptors renamed cryptic_acceptor_logos, after what it shows
- splicing_sharing renamed splicing_event_overlaps_across_edits
- Correlation axes and legends name Spearman rho, not Spearman
- Units on the axes that had none, in questions, integration and splicing_rmats
- Section headers and figure titles are nouns
- Ternary dropped from the integration report
- control against control named where the tile grid divides by it
- The literature gene list identified where it is used
- Events per edit sized by the edit count, its labels were colliding

### Tests

- Render params checked against the Rmd YAML that has to declare them
- build_reports_index covered, including a metadata row no rule writes

## 2026-08-27

### Single cell

- cNMF report cut to three figures and a null, ADR 0020
- Expression matched random gene sets as the transfer null
- Screen against bulk asked again with the severity axis removed
- mixscape perturbed subset out of every bulk comparison
- Every figure carries its own defect above it
- Circular marker sets named as such, in the file and in ADR 0016
- Gene level concordance, screen against bulk, ADR 0021
- Every screen edit against every bulk edit, the mismatched pairs as the null
- Direction agreement among the genes both platforms called
- Screen differential expression tables read and checksummed at last

### Docs

- README says the test suite runs in CI, with a link

## 2026-08-26

### Reports

- rmarkdown output path built from an existing directory, tested
- normalizePath left it relative until the first render
- Uveal SDRF read past its duplicate column names
- genome_tracks dropped, the sashimi report replaces it
- UCSC coverage link per drawn event, over the deployed hub
- Calibration headers are nouns, its cstat panels squared
- Square panels through the cNMF report

### Splicing

- Acceptor logos on both scales, bits and percent
- Real offsets back on the logo x axis
- Jensen-Shannon distance between acceptor profiles, ADR 0015
- Rarefied to a common window count, seed recorded
- Composition corrected distance and the resampling floor beside it

### Single cell

- cNMF programs named from marker sets, ADR 0016
- Program gene sets scored in the bulk libraries
- Screen effect against bulk effect, and both against the cryptic count
- Report split into screen quality and bulk recovery
- Screen and bulk variant names joined through a table

### Published data

- literature_comparison renamed uv_cll_comparison, ADR 0017
- UV and CLL named on every axis, genotypes as SF3B1(R625H)
- Shared acceptors against a position-shifted null
- Signed rank on the UV pairs, Mann-Whitney on the shared ones
- 128 of 154 acceptors shared with UV, none with CLL

### Reports, third pass

- programme renamed program throughout, files and columns included
- Program short name in the fitness, bulk effect and splicing tables
- Pooled logos dropped from the cryptic report
- Section headers and plot titles are nouns
- Shared acceptors counted once per acceptor, not per UV pair
- Percent shared beside the count
- Jittered points under the UV dPSI boxplot
- CLL marked as read from Supplementary Data 10, not reanalysed
- UV genotypes sourced to the E-MTAB-4097 SDRF
- rho named as program effect against cryptic acceptor count

### Reports, second pass

- Selection funnel per edit, tested to called to in window
- Program genes as a dot plot, log2 fold change per edit
- Cryptic acceptors marked on the same genes
- UV, CLL and the comparisons are three separate parts
- Residue matched concordance, K666R against the K666 tumours
- Each test states what it tests, how, and the outcome
- Program usage defined where it is first used
- Intergenic controls grouped, not ranked among the edits
- mixscape effects centred on the subset mean, no controls in it

### Figures

- Figure heights computed from the panel count, not fixed
- panel_height and row_height in theme.R, tested
- Correlations return NA below four points
- The screen against bulk join fails loudly when it is empty

### Documentation

- Report prose cut 15 to 18 percent, pretense and tautology out
- ADR 0019, the cryptic arm at three threshold sets
- ADR 0018 records the screen's own analysis and who runs it
- ADR 0014 records the report set after the sashimi figures

### Environments

- liftover carries python, liftover_pairs.py runs in it
- liftover pin re-solved
- tracks-report and its pin removed with the Gviz report

## 2026-08-25

### Splicing

- Cryptic 3 prime acceptor rules and report
- Early A3SS events selected by shift
- Sequence logos against canonical and background
- AG rate guards the window coordinates
- getfasta -nameOnly, -name appends coordinates
- An empty sequence join now fails
- Full cstat sweep read on A3SS
- cstat below 0.02 rejected, ADR 0009

### Single cell

- Rules reading the cNMF screen outputs
- Program usage against sampling noise and fitness
- cNMF demoted to diagnostic, ADR 0011
- Both cell subsets reported, each biased
- Baseline md5 for every external input
- Warns on a changed upstream file

### Published data

- Uveal junctions, Alsafadi 2016 Nat Commun 7:10615
- Reanalysed from ArrayExpress E-MTAB-4097, hg19
- Competing acceptor pairs from TopHat output
- Splice sites lifted singly, spacing verified
- CLL events, Tang 2020 Nat Commun 11:1438
- Read from Supplementary Data 10, hg38
- GENCODE background separated from CLL rows
- Literature comparison report, ADR 0013

### Documentation

- Rules and analysis mermaids cover new arms
- make dry prints every shell command
- make slurm-dry replaces euler-dry, aliased

### Environments

- bedtools needs bioconda in utils.yaml
- Every dependency names its own channel
- Explicit pins for every rule env
- Every env solves with its declared channels

### Continuous integration

- Integration tests named one by one
- Slowest unit tests reported by duration

### Checks

- Static check on rule shell placeholders
- Catches a param renamed without its shell
- Optional arms planned in the suite

### Euler

- New 04 script runs everything
- Single cell paths in config.euler.yaml
- Metadata fetched at a pinned commit
- Metadata over https, ssh unreachable there
- A token is asked only when needed
- Pinned files land under their commit
- Report headers link the exact commit
- No lasting umbrella checkout on scratch
- Rules drop when their inputs are absent
- Array submission on again, ADR 0012
- Slurm plugin pinned at c3f5e584
- array-check now refuses on either defect
- Plugin install procedure documented in euler.md

### Elsewhere

- Metadata provenance stamped into report headers
- Published data cited before any figure
- Four new architecture decision records
