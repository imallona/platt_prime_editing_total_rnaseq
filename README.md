# SF3B1 prime editing, total RNA-seq

Splicing analysis of HAP1 populations carrying prime edits in SF3B1. 54 stranded, rRNA depleted libraries, day 6, 18 conditions in triplicate.

Three questions, in order of how well the data can answer them:

- do mutant SF3B1 alleles activate cryptic 3 prime splice sites, 10 to 30 nt upstream of the canonical acceptor
- do those introns tend to be last introns, which needs a 3 prime end readout rather than a junction one
- how the event class breakdown compares with the published SF3B1 studies, which all used rMATS-turbo

`docs/plan.md` holds the design and the to-do list. `docs/adr/` holds the decisions that are expensive to reverse. `docs/euler.md` is the cluster runbook. `docs/track_hub.md` covers serving the UCSC hub.

## Status

Run end to end on all 54 libraries: download, two-pass alignment, coverage tracks, the UCSC hub, IGV slices, allele fractions, rMATS and its reports, the gene count matrix, edgeR with camera, and the QC and integration reports.

Run on 2026-08-28: the cryptic acceptor sequence report, the single cell cNMF diagnostic, the gene level concordance and the reanalysis of E-MTAB-4097 and the CLL supplement.

Added on 2026-09-04, not yet run on the cluster: the logo information null, the event sharing between edits, the junction level acceptors against rMATS, the direction of the acceptor shift, the cNMF provenance check, the edits placed in three spliceosome structures, and the split of outputs across scratch and project storage. ADR 0024 to 0029.

Not written: LeafCutter and LeafCutter2, PAPA, the intronic coverage ratio, and candidate junction enumeration with decoys. Those are the dashed boxes below.

## Analysis

```mermaid
flowchart TB
  fastq[openBIS fastq<br/>one per run and lane] --> star[STAR two pass<br/>junctions pooled across all libraries]
  star --> bam[one BAM per library<br/>read group per sequencing pool]
  star --> sj[SJ.out.tab]
  star --> counts[ReadsPerGene.out.tab<br/>unique reads, per pool]

  bam --> tracks[stranded bigwigs<br/>UCSC hub, IGV slices]
  bam --> rmats[rMATS-turbo<br/>SE A5SS A3SS MXE RI]
  bam --> allele[allele fraction<br/>at the 16 edit sites]
  bam --> libqc[Picard, RSeQC<br/>rRNA, compartments, strandedness]

  sj --> junctions[competing acceptors<br/>annotation free]
  counts --> matrix[gene count matrix<br/>edgeR, camera]

  rmats --> contrast[each edit against<br/>the 6 intergenic libraries]
  contrast --> shared[shared events between edits<br/>Jaccard and overlap, clustered]
  matrix --> integrated[expression against splicing<br/>per edit and per gene, against editing dose]
  contrast --> integrated

  contrast --> cryptic[A3SS gaining the upstream acceptor<br/>10 to 30 nt, logo against its window count]
  cryptic --> compare[same acceptors in the published data?]
  junctions --> versus[junction level acceptors<br/>against rMATS A3SS, on coordinates]
  cryptic --> versus

  screen[single cell screen<br/>cNMF programs, per variant DE] --> concordance[screen against bulk<br/>per gene and per program, edits clustered]
  matrix --> concordance

  pdb[PDB 5IFE, 9K1R and 6FF7<br/>SF3b core, core with intron, Bact spliceosome] --> placement[each edit against the branch point A,<br/>the RNA and the SF3b partners]
  contrast --> placement
  pub[E-MTAB-4097 junction counts<br/>74 uveal melanomas, hg19] --> lifted[competing pairs, lifted to hg38] --> compare
  cll[CLL supplement<br/>38 acceptor events, hg38] --> compare
  pancan[Seiler 2018 supplement<br/>302 SF3B1 calls, 134 junctions, hg19] --> compare

  junctions --> q1{cryptic 3' acceptor?}
  contrast --> q1
  tracks --> q1
  cryptic --> q1
  rmats --> q2{intron retention?}
  cll --> q2
  matrix --> q3{SF3B1 level<br/>and poison exon}
  allele --> q3

  leaf[LeafCutter and LeafCutter2] --> q1
  papa[PAPA<br/>alternative last exon] --> q4{last intron?}
  sj --> leaf
  bam --> papa

  classDef todo stroke-dasharray: 5 3
  class leaf,papa todo
```

The cryptic branch is the one the thresholds were settled for. A3SS is 13.5 percent of the events tested and 38.3 percent of the K700E calls, and the control against control contrast returns none, so that class is where the signal is and where the call rule was tuned. ADR 0009.

## Rules

```mermaid
flowchart TB
  download_dataset --> fastq_lists
  fastq_lists --> star_pass1
  fastq_lists --> fastqc
  star_index_pass1 --> star_pass1
  star_pass1 --> filter_pass1_junctions --> star_index_pass2 --> star_pass2
  star_pass2 --> merge_bam --> index_bam
  star_pass2 --> star_log_copy --> collect_star_stats
  star_pass2 --> collect_junction_stats --> event_windows

  merge_bam --> star_signal --> bigwig --> ucsc_track_hub
  bigwig --> literature_gene_signal
  merge_bam --> igv_bam
  merge_bam --> allele_fraction
  merge_bam --> infer_strandedness
  merge_bam --> rnaseq_metrics
  merge_bam --> rmats_125nt_bam

  merge_bam --> rmats_prep
  rmats_125nt_bam --> rmats_prep
  rmats_prep --> rmats_event_set --> rmats_event_stats
  rmats_prep --> rmats_run
  rmats_event_set --> rmats_run
  rmats_event_stats --> collect_rmats
  rmats_run --> collect_rmats --> rmats_report
  rmats_manifest --> rmats_report
  rmats_run --> event_sharing --> rmats_sharing_report
  rmats_run --> rmats_sharing_report
  rmats_manifest --> rmats_sharing_report

  star_pass2 --> collect_gene_counts --> edger_dge
  expression_manifest --> edger_dge
  edger_dge --> integration_report
  rmats_run --> integration_report
  rmats_manifest --> integration_report
  edger_dge --> questions_report
  collect_rmats --> questions_report

  fastqc --> multiqc
  star_log_copy --> multiqc
  rnaseq_metrics --> multiqc
  infer_strandedness --> multiqc
  collect_star_stats --> qc_report
  collect_junction_stats --> qc_report
  allele_fraction --> qc_report
  literature_gene_signal --> qc_report
  collect_junction_stats --> acceptor_rmats_overlap --> qc_report
  cryptic_acceptor_sites --> acceptor_rmats_overlap
  rmats_run --> sashimi_events --> sashimi_plots --> sashimi_report
  event_windows --> sashimi_report
  merge_bam --> sashimi_plots

  rmats_run --> cryptic_acceptor_sites --> cryptic_acceptor_sequences
  rmats_event_stats --> cryptic_acceptor_sites
  genome_fasta --> cryptic_acceptor_sequences --> cryptic_acceptor_distances
  cryptic_acceptor_sequences --> cryptic_acceptor_information --> cryptic_acceptor_report
  rmats_run --> acceptor_direction --> cryptic_acceptor_report
  cryptic_acceptor_sequences --> cryptic_acceptor_report
  cryptic_acceptor_distances --> cryptic_acceptor_report

  fetch_umbrella_metadata --> cnmf_program_report
  single_cell_checksums --> cnmf_program_report
  sc_cell_annotations --> cnmf_usage --> cnmf_program_report
  cnmf_top_genes --> cnmf_program_labels --> cnmf_program_report
  collect_gene_counts --> program_bulk_scores --> cnmf_program_report
  gene_symbols --> program_bulk_scores
  cnmf_top_genes --> cnmf_provenance --> cnmf_program_report
  screen_de --> gene_concordance --> gene_concordance_report
  edger_dge --> gene_concordance
  allele_fraction --> gene_concordance_report
  allele_fraction --> integration_report

  uveal_sdrf --> uveal_junctions --> uveal_acceptor_pairs --> uveal_liftover
  liftover_chain --> uveal_liftover --> cohort_report
  cll_supplement --> cll_events --> acceptor_overlap --> cohort_report
  pancan_supplement --> pancan_tables --> acceptor_direction_profile --> cohort_report
  cryptic_acceptor_sites --> acceptor_overlap
  spladder_psi --> spladder_catalogue --> spladder_catalogue_liftover --> sample_embedding
  spladder_catalogue_liftover --> spladder_events --> cohort_sharing --> cohort_report
  rmats_run --> cohort_sharing
  rmats_run --> sample_embedding --> embedding_power --> cohort_report
  sample_embedding --> cohort_report

  fetch_pdb_entry --> sf3b1_placement --> sf3b1_pymol --> sf3b1_structure_report
  sf3b1_placement --> sf3b1_structure_report
  collect_rmats --> sf3b1_structure_report
  acceptor_direction --> sf3b1_structure_report
  edger_dge --> sf3b1_structure_report
  fetch_pdb_entry --> sf3b1_mutant_shift --> sf3b1_mutant_structures_report
```

`star_log_copy`, `event_sharing`, `acceptor_rmats_overlap`, `cryptic_acceptor_information`, `acceptor_direction` and `cnmf_provenance` were added on 2026-09-04 for the follow-up questions in `docs/answers/`; each writes one or two small tables that a report reads, so the report never recomputes them. `star_log_copy` exists so the two QC reports read the STAR logs from project storage rather than from beside the BAMs, which ADR 0027 leaves on scratch.

The three arms added on 2026-08-25 are the last three blocks. `cryptic_acceptor_sites` selects the A3SS events whose gained acceptor is upstream and writes a window around each; `cryptic_acceptor_sequences` extracts the sequence and fails on the AG rate, which is what catches a coordinate or strand error. The single cell rules read the screen's own outputs and produce nothing the workflow can regenerate. The literature rules reanalyse E-MTAB-4097 from its junction counts and read the CLL supplement, both pinned by accession rather than by a call set someone published.

The two manifests are written from `config/samples.tsv` and `config/conditions.tsv`, which are their declared inputs. They carry the contrast definition, so a report reading a manifest older than the definition sees contrast names that no longer exist; ADR 0002 records what that broke.

## Contrasts and readouts

```mermaid
flowchart LR
  subgraph inputs [ ]
    libs["53 libraries<br/>18 conditions x 3 plates<br/>d6_C2_r3 excluded, ADR 0005"]
  end

  libs --> psi["PSI per event<br/>rMATS, annotated events"]
  libs --> counts["counts per gene<br/>STAR GeneCounts"]

  psi --> sp["each edit vs<br/>pooled intergenic"]
  counts --> ex["each edit vs<br/>pooled intergenic<br/>~ 0 + condition + plate"]

  psi --> bg["chr10 vs chr6a<br/>background"]
  counts --> bg

  sp --> read["significant events<br/>FDR and dPSI"]
  ex --> read2["DE genes<br/>FDR"]
  bg -.floor.-> read
  bg -.floor.-> read2

  read --> int["integration report"]
  read2 --> int
  int --> q1["which edits move which readout"]
  int --> q2["A3SS share:<br/>the SF3B1 signature"]
  int --> q3["per gene: logFC vs dPSI,<br/>direction and overlap"]

  classDef note fill:#f7f7f7,stroke:#999
  class bg note
```

Both readouts test the same contrasts, built once by `condition_contrasts()`, so the integration report joins them on the contrast name. The control against control contrast is not part of the analysis; it is the floor everything else is read against, because two independently edited populations with no SF3B1 change between them already differ by 310 significant A3SS events. What the two readouts are adjusted for differs: edgeR blocks on the preparation plate, rMATS has no covariate slot and cannot.

Downloads are jobs in this graph, not a separate stage: `align_all` alone plans 200 of them for the priority subset and the scheduler interleaves them with the alignments. The fastq are `temp()`, so each dataset is deleted once the alignments have read it and re-downloaded if a later run needs it. STAR reads the per-run files as a comma separated list, so no read is ever stored twice. `rmats_125nt_bam` runs only for the eight libraries carrying 150 nt reads; for the other 46 the merged BAM is already the 125 nt set.

## Inputs

`config/metadata_total_rnaseq.csv` is the wet lab and facility annotation, one row per library, a snapshot of the lab Dropbox folder named in `docs/plan.md`.

`config/samples.tsv` and `config/conditions.tsv` are derived from it by `make samples` and committed, because the Snakefile parses them before any rule can run. `make test` regenerates them into a temporary directory and fails if the committed copies differ.

`config/sf3b1_literature_misspliced_genes.csv` is the positive control gene set. `config/palette.tsv` gives one colour per category, shared by every report and the track hub.

## Running

```
make test              # unit suite and DAG checks
make test-integration  # end to end on a synthetic genome, needs STAR
```

Running these locally is optional. `.github/workflows/ci.yml` runs both suites, the linter and the non-ASCII check on every push and pull request, which is [continuous integration and delivery](https://en.wikipedia.org/wiki/CI/CD). Install what follows only to run the pipeline itself on data.

On Euler, one job for the whole run:

```
sbatch slurm/00_probe.sh          # once per cluster: can a batch job submit, where is TMPDIR
sbatch slurm/01_prototype.sh      # 24 library priority subset
sbatch slurm/02_full_run.sh       # all 54
sbatch slurm/03_splicing_rerun.sh # the splicing stage again, over existing BAMs
sbatch slurm/07_full_rerun_durable.sh # all 54 from the fastq, outputs split across scratch and project storage
sbatch slurm/08_reports_incremental.sh # every report and the index over existing BAMs, only what is missing
```

First time through, `docs/euler.md` covers the setup: `make openbis-login`, `make datasets`, `make euler-envs`. `make help` lists every target and knob, `make euler-dry` plans without submitting. The durable subtrees write straight to project storage, ADR 0027.

The priority subset is K700E, T358A, L747W and A1076V, the two synonymous conditions and the two intergenic controls, 24 of 54 libraries. `make FULL=1` runs all of them, which is what the results on the cluster come from.

## Outputs

- `results/align/merged/<sample>.bam` one BAM per library, a read group per pool, unmapped reads included
- `results/coverage/` stranded bigwigs, RPM, `coverage.bin_size` bp bins, and `results/hub/` the UCSC track hub. `docs/track_hub.md` covers serving it
- `results/igv/<sample>.bam` the merged BAM cut to the literature loci, for browsing without moving tens of GB
- `results/splicing/rmats/` event tables per contrast and read set, the event sharing between edits, and under `cryptic/` the acceptor windows, logos, their information null and the comparison against the junction level readout
- `results/splicing/rmats/tract/` the polypyrimidine tract under the acceptors each edit moves, against the ones it does not, ADR 0030
- `results/structure/` each edit placed against the branch point adenosine, the RNA and the SF3b partners in PDB 5IFE, 9K1R and 6FF7, every pair of edits with the RNA between them, and a PyMOL script per RNA-bound entry, plus the K700E (9K1W) and R625H (9K1Y) entries superposed on 9K1R: every residue and nucleotide's displacement and each edit's distance to the tract in both
- `results/reports/` `alignment_qc.html`, `multiqc.html`, `splicing_sashimi.html`, `splicing_rmats.html`, `splicing_event_overlaps_across_edits.html`, `splicing_calibration.html`, `cryptic_acceptor_logos.html`, `edger_dge.html`, `integration.html`, `questions.html`, `cnmf_programs.html`, `gene_concordance.html`, `cohort_comparison.html`, `sf3b1_structure.html`, `sf3b1_mutant_structures.html`

On the cluster the subtrees listed under `paths.durable_paths` are written to project storage and the rest to scratch, so every report is rebuildable after the 15 day purge. ADR 0027.

### IGV slices

`results/igv/` is the only output meant to be copied whole to a laptop, about 8 GB against tens of GB per merged BAM.

```
rsync -a --info=progress2 euler:/cluster/scratch/$USER/sf3b1/results/igv/ results/igv/
python workflow/scripts/build_igv_session.py
igv results/igv/session.xml
```

Tracks are coloured by condition and ordered along the protein. The attribute panel carries variant, consequence, fitness and editing efficiency. The literature loci and the 18 edit sites are regions of interest.

The default session covers all 54 libraries with the reads hidden, since three read tracks fill a screen. `snpThreshold` is 0.02, so an edit still reads off the coverage bar. For the reads:

```
python workflow/scripts/build_igv_session.py --alignments \
    --only K700E,G241ter,chr10,chr6a --session results/igv/session_reads.xml
```

Track ids are absolute paths, so moving `results/igv/` needs the script run again.

Each report splits into a `Main` section, the readouts worth reading first, and an `Accessory` one, the per library diagnostics behind them. In `edger_dge.html` the accessory section comes first, because the ARMOR pipeline it wraps runs in order and each step feeds the next.

## Caveats

Editing efficiency runs from 3 to 62 percent. These are mixed populations, so every effect size is diluted by the unedited fraction, by a different amount per condition.

Each condition is one edited population, so the variant effect and the population effect cannot be separated. chr10 against chr6a gives 1977 significant rMATS events and 0 differentially expressed genes with no SF3B1 change between them. Each edit is tested against both intergenic controls pooled rather than one at a time, and read against that contrast. ADR 0002 and ADR 0006.

Eight libraries were topped up in a second pool at 150 bp rather than 125 bp. Every rMATS contrast therefore runs twice, on all reads and on the 125 nt subset.

`d6_C2_r3` yielded 49.8M clusters against a median of 113.6M, and 2 reads at its own edit site. It is excluded from every readout by `exclude_qc_flagged`, leaving I641I with two replicates. `alignment_qc.html` still draws it, marked. ADR 0005.
