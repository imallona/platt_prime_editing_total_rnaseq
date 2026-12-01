# The agreed figures from a results tree already on disk, for checking panels
# without rerunning the workflow. The Snakemake rule is the real path; this one
# sets the same parameters by hand, so a missing one draws a placeholder panel
# rather than failing. tests/test_render_figures_locally.py keeps the list equal
# to the Rmd's.
#
# The tree holds results/ and resources/ as a run writes them. The umbrella
# tables sit under resources/umbrella_metadata/<short sha>/, named by
# umbrella_metadata.commit of config/config.yaml.
#
# Rscript workflow/scripts/render_figures_locally.R \
#   --data /path/to/tree --out /path/to/output [--umbrella 872d6756]
#
# Then place the panels on their pages, from a directory Ghostscript can read
# (it refuses paths outside the working directory under its own sandbox):
#
# python workflow/scripts/assemble_page.py --layout config/figure_3_layout.tsv \
#   --panels <out>/figures/agreed_panels --page-mm 180 172.5 --out <out>/figure_3
#
# Page sizes: figure 3 180 x 172.5, figure 4 180 x 214,
# Extended Data 5 210 x 178.7, Extended Data 6 210 x 297.

option <- function(args, name, fallback = NULL) {
  hit <- which(args == name)
  if (length(hit) == 0) return(fallback)
  args[hit[1] + 1]
}

args <- commandArgs(trailingOnly = TRUE)
data_dir <- option(args, "--data")
out_dir <- option(args, "--out")
umbrella <- option(args, "--umbrella", "872d6756")
if (is.null(data_dir) || is.null(out_dir)) stop("--data and --out are required", call. = FALSE)
dir.create(file.path(out_dir, "figures"), recursive = TRUE, showWarnings = FALSE)

p <- function(...) {
  path <- file.path(data_dir, ...)
  if (!file.exists(path)) warning("missing input, the panel will be a placeholder: ", path,
                                  call. = FALSE)
  path
}
u <- function(name) p("resources/umbrella_metadata", umbrella, name)

rmarkdown::render(
  input = normalizePath("workflow/report/agreed_figures.Rmd"),
  output_file = "agreed_figures.html", output_dir = out_dir,
  knit_root_dir = getwd(),
  params = list(
    summary = p("results/splicing/rmats/rmats_summary.tsv"),
    rmats_dir = p("results/splicing/rmats"),
    event_stats = p("results/splicing/rmats/event_stats.tsv"),
    read_set = "all_reads",
    expression_dir = p("results/expression"),
    gene_counts = p("results/expression/gene_counts.tsv"),
    samples = "config/samples.tsv",
    conditions = "config/conditions.tsv",
    palette = "config/palette.tsv",
    literature = p("resources/reference/human_GRCh38_gencode/literature_genes.tsv"),
    mixscape = u("mixscape_fraction_and_editing_efficiency.tsv"),
    mixscape_day = 6,
    concordance_pairs = p("results/single_cell/gene_concordance_pairs.tsv"),
    concordance_signs = p("results/single_cell/gene_concordance_sign_pairs.tsv"),
    allele_fraction = p("results/qc/allele_fraction.tsv"),
    sharing_pairs = p("results/splicing/rmats/event_sharing_pairs.tsv"),
    direction = p("results/splicing/rmats/cryptic/configured/acceptor_direction_summary.tsv"),
    cryptic_windows = p("results/splicing/rmats/cryptic/configured/acceptor_windows.tsv"),
    cohort_pairs = p("resources/literature/cohort_sharing_pairs.tsv"),
    cohort_samples = p("resources/literature/embedding/samples.tsv"),
    cohort_sets = p("resources/literature/cohort_sharing_sets.tsv"),
    placement = p("results/structure/sf3b1_placement_9K1R.tsv"),
    background = p("results/structure/sf3b1_background_9K1R.tsv"),
    heat_repeats = "config/sf3b1_heat_repeats_cretu2016.tsv",
    calibration = p("results/splicing/rmats/rmats_calibration.tsv"),
    sashimi_dir = p("results/splicing/sashimi"),
    sashimi_events = p("results/splicing/sashimi/tracks/events.tsv"),
    sashimi_junctions = p("results/splicing/sashimi/tracks/junctions.tsv"),
    features = p("results/reports/edit_features.tsv"),
    library_psi = p("results/splicing/rmats/library_psi.tsv"),
    significant_events = p("results/splicing/rmats/significant_events.tsv"),
    event_consequence = p("results/splicing/rmats/event_consequence.tsv"),
    regulator_logfc = p("results/expression/expression_splicing/regulator_logfc.tsv"),
    fitness = u("paired_lfc_results.tsv"),
    amplicons = u("output_df_with_indel_ratio.tsv"),
    amplicon_day = "d6",
    min_amplicon_reads = 3000,
    cnmf_usage = p("results/single_cell/cnmf_usage_by_variant.tsv"),
    cnmf_labels = p("results/single_cell/cnmf_program_labels.tsv"),
    uniprot = "config/sf3b1_uniprot_O75533.json",
    background_contrast = "chr10_vs_chr6a",
    figure_dir = file.path(out_dir, "figures"),
    fdr = 0.05,
    min_delta_psi = 0.1,
    min_reads_per_replicate = 20,
    psi_floor = 0.05,
    min_mean_reads = 0,
    expression_fdr = 0.05,
    sharing_q = 0.05,
    min_shift_nt = 10,
    max_shift_nt = 30,
    heat_4_7 = "606-758",
    permutations = 10000,
    commit = "local render"))
