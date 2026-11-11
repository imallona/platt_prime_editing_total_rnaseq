# SF3B1 prime editing, total RNA-seq

Splicing in HAP1 populations with SF3B1 prime edits: 54 stranded, rRNA depleted libraries, day 6, 18 conditions in triplicate. Umbrella: https://github.com/plattlab/platt_sf3b1_prime_editing

Questions, best supported first:

- cryptic 3 prime splice sites 10 to 30 nt upstream of the acceptor
- last introns (needs a 3 prime end readout)
- event classes against published SF3B1 studies (rMATS-turbo)

Docs: `docs/adr/`, `docs/euler.md` (Slurm), `docs/track_hub.md`.

Code partly written with Claude Opus and Claude Fable (Anthropic), author reviewed.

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

rMATS thresholds: ADR 0009. Dashed boxes: not implemented.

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
  assembled_figures -.->|chunks| agreed_figures
```

- Reports only read upstream tables.
- `assembled_figures`: `results/reports/assembled_figures.html`, PDF, SVG in `results/reports/figures/`
- `agreed_figures`: the panels agreed with the assembler, `results/reports/agreed_figures.html`, files prefixed `agreed_` in `results/reports/figures/`. It runs the chunks of `assembled_figures.Rmd`, so both read the same tables.
- Screen outputs: external, not regenerated here.
- Cohort data: published, by accession.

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

Splicing and expression: same contrasts. Background: control against control.

## Inputs

- `config/metadata_total_rnaseq.csv`: library annotation; `make samples` derives `config/samples.tsv` and `config/conditions.tsv`
- `config/sf3b1_literature_misspliced_genes.csv`: positive control genes (Melanie)
- `config/palette.tsv`: colours
- `docs/openbis.md`: fastq download
- `config/config.euler.yaml`: single cell paths

## Running

```
make test              # unit suite and DAG checks
make test-integration  # end to end on a synthetic genome, needs STAR
```

CI runs both.

Slurm (`docs/euler.md`):

- `sbatch slurm/00_probe.sh`: once
- `sbatch slurm/01_prototype.sh`: 24 priority libraries
- `sbatch slurm/07_full_rerun_durable.sh`: all 54
- `sbatch slurm/08_reports_incremental.sh`: missing reports
- `sbatch slurm/10_render_figures.sh`: figures and index
- `make help`: targets

## Outputs

- `results/align/merged/`: BAM per library, read group per pool
- `results/coverage/`: stranded bigwigs
- `results/hub/`: UCSC hub
- `results/igv/`: literature loci BAMs
- `results/splicing/rmats/`: events per contrast and read set, sharing between edits; `cryptic/`: acceptor windows, logos
- `results/expression/`: gene counts, edgeR
- `results/structure/`: edits in PDB 5IFE, 9K1R and 6FF7
- `results/reports/`: html per report, MOFA per fit in `expression.mofa.fits` (`mofa.html`, `mofa_no_synonymous.html`); `figures/`: pdf, svg

bs-platt03, lab password:

- http://platt-bioinfo.ethz.ch/reports/sf3b1/ reports, synced from Euler
- http://platt-bioinfo.ethz.ch/reports/sf3b1_sankey/index.html Sankey ladder (ADR 0038), hand built from the tables of 2026-09-11
- `variant_figure_4_sankey`: split Sankey (ADR 0040)

## Caveats

- Editing efficiency 3 to 62 percent: effect sizes diluted, differently per condition.
- One population per condition: variant and population effects confounded (ADR 0002, 0006).
- Intergenic controls differ by 1977 rMATS events; edits tested against both pooled.
- Eight libraries have 150 bp reads; rMATS also run on the 125 nt subset.
- `d6_C2_r3` excluded, low yield (ADR 0005).
