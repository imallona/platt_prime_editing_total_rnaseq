# Changelog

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
