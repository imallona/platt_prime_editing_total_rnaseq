# Node order for the edit Sankey, written to config/sankey_node_order.tsv.
#
# Run by hand on a machine that has wompwomp (CRAN 0.99.0, MIT). It is not in
# workflow/envs/qc-report.yaml and not on conda-forge, so no rule runs this and
# the report reads the table it writes. Rerun it when the feature table gains an
# edit or a cNMF program is relabelled.
#
#   Rscript workflow/scripts/sankey_node_order.R \
#     results/reports/edit_features.tsv config/dropout_screen/variant_effects.tsv
#
# wompwomp::sort_to_uncross orders the levels inside each stage to cut the
# crossings between stages. Its tsp solver is randomised, so this searches a
# fixed range of seeds and keeps the best. Only the cNMF and splicing stages are
# written out: the screen days read detrimental over fit at every stage, which
# is the reading order of the figure and not the solver's to change, and the
# pre-mRNA distance bins are ordinal for the same reason.

library(wompwomp)

source("workflow/report/sankey.R")

SEEDS <- 1:20
FREE_STAGES <- c("cnmf_program_name", "splicing_profile")
# Ordinal, so pinned before scoring and left out of the written table.
FIXED_STAGES <- c("contact_bin")

args <- commandArgs(trailingOnly = TRUE)
features_path <- if (length(args) >= 1) args[1] else "results/reports/edit_features.tsv"
effects_path <- if (length(args) >= 2) args[2] else
  "config/dropout_screen/variant_effects.tsv"
out_path <- if (length(args) >= 3) args[3] else "config/sankey_node_order.tsv"

features <- sankey_day_calls(read.delim(features_path), effects_path)
days <- attr(features, "sankey_days")
# The stage order the figure draws, which is what the crossings are counted on.
tail_order <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else
  unname(SANKEY_TAIL_STAGES)
stages <- c(paste0("day_", days), tail_order)

data <- features[, c("edit", paste0("day_", days))]
data$contact_bin <- sankey_contact_bin(features)
data$cnmf_program_name <- sankey_program_name(features)
data$splicing_profile <- ifelse(is.na(features$splicing_profile), SANKEY_MISSING,
                                features$splicing_profile)
data$value <- 1

# The day stages stay in reading order whatever the solver returns, and
# compute_crossing_objective scores whatever factor order it is handed.
fix_days <- function(frame) {
  for (stage in paste0("day_", days)) {
    frame[[stage]] <- factor(as.character(frame[[stage]]),
                             levels = intersect(SANKEY_CALLS, frame[[stage]]))
  }
  frame$contact_bin <- factor(as.character(frame$contact_bin),
                              levels = intersect(SANKEY_CONTACT_BINS, frame$contact_bin))
  frame
}

crossings <- function(frame) {
  utils::capture.output(
    result <- compute_crossing_objective(fix_days(frame), cols = stages, wt = "value"))
  result$output_objective
}

best <- NULL
for (seed in SEEDS) {
  set.seed(seed)
  sorted <- suppressWarnings(sort_to_uncross(data, cols = stages, wt = "value",
                                             method = "tsp", column_method = "none"))
  if (is.null(best) || crossings(sorted) < crossings(best)) best <- sorted
}

plain <- data
for (stage in FREE_STAGES) plain[[stage]] <- factor(plain[[stage]])

rows <- do.call(rbind, lapply(FREE_STAGES, function(stage) {
  data.frame(stage = stage, level = levels(factor(best[[stage]])))
}))
rows$rank <- seq_len(nrow(rows))

header <- c(
  "# Node order per stage for the edit Sankey of the assembled figures.",
  "# Written by workflow/scripts/sankey_node_order.R, which is run by hand.",
  sprintf("# wompwomp %s, tsp solver, best of seeds %d to %d.",
          packageVersion("wompwomp"), min(SEEDS), max(SEEDS)),
  sprintf("# source: %s", features_path),
  sprintf("# crossings: %d here, %d in level order.", crossings(best), crossings(plain)),
  sprintf("# written: %s", format(Sys.Date())))
writeLines(c(header, paste(names(rows), collapse = "\t")), out_path)
write.table(rows, out_path, sep = "\t", quote = FALSE, row.names = FALSE,
            col.names = FALSE, append = TRUE)
cat(crossings(best), "crossings, was", crossings(plain), "\n")
