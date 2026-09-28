# SF3B1 prime editing, total RNA-seq

Splicing analysis of HAP1 populations carrying prime edits in SF3B1. 54 stranded, rRNA depleted libraries, day 6, 18 conditions in triplicate. Part of the umbrella repository https://github.com/plattlab/platt_sf3b1_prime_editing, which holds the other SF3B1 prime editing analyses.

Three questions, in order of how well the data can answer them:

- do mutant SF3B1 alleles activate cryptic 3 prime splice sites, 10 to 30 nt upstream of the canonical acceptor
- do those introns tend to be last introns, which needs a 3 prime end readout rather than a junction one
- how the event class breakdown compares with the published SF3B1 studies, which all used rMATS-turbo

`docs/plan.md` is the design and the to-do list, `docs/adr/` the decisions that are expensive to reverse, `docs/euler.md` the Slurm cluster, `docs/track_hub.md` the UCSC hub.

Part of the coding was automated with Claude Opus and Claude Fable (Anthropic) and reviewed by the authors.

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

The call rule was tuned on the A3SS branch, where the signal is and where the control against control contrast returns nothing. ADR 0009. Dashed boxes are not written.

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
  rmats_run --> significant_events --> library_psi --> expression_splicing --> expression_splicing_report
  significant_events --> event_consequence --> expression_splicing
  edger_dge --> expression_splicing
  acceptor_direction --> expression_splicing
  expression_splicing --> mofa --> mofa_report
  library_psi --> mofa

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
  download_genome --> cryptic_acceptor_sequences --> cryptic_acceptor_distances
  cryptic_acceptor_sequences --> cryptic_acceptor_information --> cryptic_acceptor_report
  rmats_run --> acceptor_direction --> cryptic_acceptor_report
  cryptic_acceptor_sequences --> cryptic_acceptor_report
  cryptic_acceptor_distances --> cryptic_acceptor_report

  fetch_umbrella_metadata --> cnmf_program_report
  single_cell_checksums --> cnmf_program_report
  sc_cell_annotations --> cnmf_usage --> cnmf_program_report
  cnmf_program_labels --> cnmf_program_report
  collect_gene_counts --> program_bulk_scores --> cnmf_program_report
  gene_symbols --> program_bulk_scores
  cnmf_provenance --> cnmf_program_report
  gene_concordance --> gene_concordance_report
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

  collect_rmats --> assembled_figures
  rmats_run --> assembled_figures
  edger_dge --> assembled_figures
  gene_concordance --> assembled_figures
  event_sharing --> assembled_figures
  acceptor_direction --> assembled_figures
  allele_fraction --> assembled_figures
  sashimi_plots --> assembled_figures
  cohort_sharing --> assembled_figures
  sf3b1_placement --> assembled_figures
```

Each report reads the tables the rules before it write and recomputes nothing. `assembled_figures` renders the manuscript figures to `results/reports/assembled_figures.html` and to PDF and SVG under `results/reports/figures/`. The single cell rules read the screen's own outputs, which this workflow cannot regenerate. The cohort rules reanalyse published data pinned by accession.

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

Both readouts test the same contrasts. The control against control contrast is the floor the others are read against.

## Inputs

`config/metadata_total_rnaseq.csv` is the library annotation; `make samples` derives `config/samples.tsv` and `config/conditions.tsv` from it. `config/sf3b1_literature_misspliced_genes.csv` is the positive control gene set, compiled by Melanie. `config/palette.tsv` is the colour scheme. The fastq come from openBIS, `docs/openbis.md`; the single cell inputs are named in `config/config.euler.yaml`.

## Running

```
make test              # unit suite and DAG checks
make test-integration  # end to end on a synthetic genome, needs STAR
```

CI runs both on every push.

On a Slurm cluster one batch job drives the run: `sbatch slurm/00_probe.sh` once, then `sbatch slurm/01_prototype.sh` for the 24 library priority subset or `sbatch slurm/07_full_rerun_durable.sh` for all 54. `sbatch slurm/08_reports_incremental.sh` rebuilds the missing reports. `make help` lists the targets. `docs/euler.md` has the rest.

## Outputs

- `results/align/merged/` one BAM per library, a read group per pool
- `results/coverage/` stranded bigwigs, `results/hub/` the UCSC hub, `results/igv/` the BAMs cut to the literature loci
- `results/splicing/rmats/` event tables per contrast and read set, sharing between edits, `cryptic/` acceptor windows and logos
- `results/expression/` gene counts and edgeR results
- `results/structure/` each edit placed in PDB 5IFE, 9K1R and 6FF7
- `results/reports/` one html per report, `figures/` the manuscript figures as pdf and svg

Published behind the lab password on bs-platt03: the reports at http://platt-bioinfo.ethz.ch/reports/sf3b1/, synced from the Euler render, and the edit Sankey ladder at http://platt-bioinfo.ethz.ch/reports/sf3b1_sankey/index.html, which no rule writes. The ladder is the ADR 0038 Sankey, built by hand from the tables of 2026-09-11. `variant_figure_4_sankey` inside the reports is now the split Sankey of ADR 0040.

## Caveats

Editing efficiency runs from 3 to 62 percent, so every effect size is diluted by the unedited fraction, by a different amount per condition. Each condition is one edited population, so variant and population effects cannot be separated; the two intergenic controls differ by 1977 rMATS events with no SF3B1 change between them, and each edit is tested against both pooled. ADR 0002 and 0006. Eight libraries were topped up at 150 bp, so every rMATS contrast also runs on the 125 nt subset. `d6_C2_r3` is excluded for low yield, ADR 0005.
