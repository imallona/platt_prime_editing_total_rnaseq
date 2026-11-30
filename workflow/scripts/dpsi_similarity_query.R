# Correlations behind figure 3h, for a number quoted in the text.
#
# Builds the same matrix the panel does, through dpsi_profiles() of
# similarity.R, and prints the median and the range over the pairs of a named
# group, over the pairs between two groups, and over every edit against a group.
# Run by hand; it is not a Snakemake rule.
#
# The profiles cover the events of library_psi.tsv, which holds the events
# called in at least two edits (ADR 0041), not every called event.
#
# Rscript workflow/scripts/dpsi_similarity_query.R \
#   --results /path/to/results \
#   --group 'k700e_like=N626D,W658C,K666R,K700E,R739G,K741E,L747W' \
#   --group 'poorly_characterised=K741E,R739G,L747W' \
#   --against L544P,P363P,G915R --pairs

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

report_dir <- file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])),
                        "..", "report")
if (!dir.exists(report_dir)) report_dir <- "workflow/report"
source(file.path(report_dir, "conditions.R"))
source(file.path(report_dir, "similarity.R"))

option <- function(args, name, fallback = NULL) {
  hit <- which(args == name)
  if (length(hit) == 0) return(fallback)
  args[hit[1] + 1]
}

options_all <- function(args, name) {
  args[which(args == name) + 1]
}

args <- commandArgs(trailingOnly = TRUE)
results <- option(args, "--results")
if (is.null(results)) stop("--results is required", call. = FALSE)
read_set <- option(args, "--read-set", "all_reads")
samples_path <- option(args, "--samples", "config/samples.tsv")
per_pair <- "--pairs" %in% args

groups <- lapply(options_all(args, "--group"), function(spec) {
  parts <- strsplit(spec, "=", fixed = TRUE)[[1]]
  if (length(parts) != 2) stop("a group reads name=A,B,C: ", spec, call. = FALSE)
  trimws(strsplit(parts[2], ",", fixed = TRUE)[[1]])
})
names(groups) <- vapply(options_all(args, "--group"),
                        function(spec) strsplit(spec, "=", fixed = TRUE)[[1]][1], character(1))
against <- unlist(strsplit(options_all(args, "--against"), ",", fixed = TRUE))

samples <- read_tsv(samples_path, show_col_types = FALSE)
events <- read_tsv(file.path(results, "splicing/rmats/significant_events.tsv"),
                   show_col_types = FALSE) %>%
  filter(read_set == !!read_set)
library_psi <- read_tsv(file.path(results, "splicing/rmats/library_psi.tsv"),
                        show_col_types = FALSE)
profiles <- dpsi_profiles(library_psi, samples, unique(events$key))
similarity <- suppressWarnings(cor(t(profiles), use = "pairwise.complete.obs"))

missing <- setdiff(c(unlist(groups), against), rownames(similarity))
if (length(missing) > 0) stop("not in the matrix: ", paste(missing, collapse = ", "), call. = FALSE)

complete_pairs <- function(values) {
  drawn <- !is.na(values)
  pairs <- combn(seq_len(nrow(values)), 2)
  apply(pairs, 2, function(i) sum(drawn[i[1], ] & drawn[i[2], ]))
}

counts <- complete_pairs(profiles)
cat(sprintf("%d edits, %d events called in at least two edits, %d to %d per pair\n\n",
            nrow(profiles), ncol(profiles), min(counts), max(counts)))

report <- function(label, values) {
  if (length(values) == 0) return(invisible(NULL))
  cat(sprintf("%-46s n = %3d   median %.2f   range %.2f to %.2f\n",
              label, length(values), median(values), min(values), max(values)))
  if (per_pair && !is.null(names(values))) {
    named <- sort(values, decreasing = TRUE)
    cat("    ", paste(sprintf("%s %.2f", names(named), named), collapse = ", "), "\n")
  }
}

for (name in names(groups)) {
  members <- groups[[name]]
  if (length(members) > 1) {
    block <- similarity[members, members]
    report(sprintf("within %s (%d edits)", name, length(members)), block[upper.tri(block)])
  }
}

if (length(groups) > 1) {
  for (pair in combn(names(groups), 2, simplify = FALSE)) {
    # One group inside another, such as the poorly characterised edits inside
    # the K700E-like ones, compares the rest of the larger against all of the
    # smaller rather than against nothing.
    a <- setdiff(groups[[pair[1]]], groups[[pair[2]]])
    b <- groups[[pair[2]]]
    if (length(a) == 0) {
      a <- groups[[pair[1]]]
      b <- setdiff(groups[[pair[2]]], groups[[pair[1]]])
    }
    report(sprintf("%s against %s", pair[1], pair[2]), as.vector(similarity[a, b]))
  }
}

for (edit in against) {
  for (name in names(groups)) {
    members <- setdiff(groups[[name]], edit)
    report(sprintf("%s against %s", edit, name), similarity[edit, members])
  }
}
