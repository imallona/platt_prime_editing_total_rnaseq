# Changelog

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
