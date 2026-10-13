# Splicing against differential expression across edits: PLS axes and their
# robustness, same-gene consequence, splicing regulators and within-edit
# coupling, as tables for expression_splicing.Rmd. ADR 0041.
#
# Rscript expression_splicing.R --key=value ...
suppressPackageStartupMessages(library(edgeR))

argument <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), commandArgs(trailingOnly = TRUE), value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1]) else {
    if (is.null(default)) stop("missing --", name)
    default
  }
}
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(script_dir, "expression_splicing_functions.R"))

out_dir <- argument("output-dir")
de_fdr <- as.numeric(argument("de-fdr"))
min_edits <- as.integer(argument("min-edits"))
strict_edits <- as.integer(argument("sensitivity-min-edits"))
permutations <- as.integer(argument("permutations"))
bootstraps <- as.integer(argument("bootstraps"))
seed <- as.integer(argument("seed"))
axes <- seq_len(as.integer(argument("axes")))
background <- argument("background")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
write_tsv <- function(table, name) {
  utils::write.table(table, file.path(out_dir, name), sep = "\t", quote = FALSE,
                     row.names = FALSE)
}

# Inputs ------------------------------------------------------------------------------------

features <- utils::read.delim(argument("features"))
edits <- features$edit
synonymous <- edits[features$consequence == "synonymous"]
tables <- lapply(edits, function(edit) {
  utils::read.delim(file.path(argument("de-dir"),
                              sprintf("edger_dge_results_%s_vs_intergenic.tsv", edit)))
})
names(tables) <- edits
de <- de_matrices(tables)
log_cpm_mean <- stats::setNames(tables[[1]]$logCPM, tables[[1]]$gene_id)

samples <- utils::read.delim(argument("samples"))
samples <- samples[is.na(samples$qc_flag) | samples$qc_flag == "", ]
library_condition <- stats::setNames(samples$condition_id, samples$sample_id)

psi_long <- utils::read.delim(argument("library-psi"))
events <- utils::read.delim(argument("significant-events"))
events <- events[events$contrast != background, ]
event_info <- events[!duplicated(events$key), c("key", "event", "gene_id", "gene_name")]
recurrence <- tapply(events$contrast, events$key, function(c) length(unique(c)))

# Direct SF3B1 events: A3SS moved onto an upstream acceptor inside the cryptic
# window in at least one edit (acceptor_direction.py, ADR 0028).
direction <- utils::read.delim(argument("direction-events"))
direction <- direction[direction$direction == "upstream" &
                         direction$in_window %in% c(TRUE, "True"), ]
a3ss <- events[events$event == "A3SS", ]
direct_keys <- unique(a3ss$key[paste(a3ss$contrast, a3ss$event_id) %in%
                                  paste(direction$contrast, direction$event_id)])

allele <- utils::read.delim(argument("allele-fraction"))
allele <- allele[allele$own_site %in% c(TRUE, "True"), ]
fraction <- tapply(allele$alt_fraction, allele$sample_condition, mean)

# Views ---------------------------------------------------------------------------------------

recurrent_genes <- rownames(de$fdr)[rowSums(de$fdr < de_fdr) >= min_edits]
x_raw <- t(de$log_fc[recurrent_genes, edits])
y_raw <- t(delta_psi_matrix(psi_long, library_condition, edits))
x <- zscore(x_raw)
y <- zscore(y_raw)
message(nrow(x), " edits, ", ncol(x), " genes, ", ncol(y), " events")

# PLS ------------------------------------------------------------------------------------------

fit <- pls_fit(x, y)
permutation <- pls_permutation(x, y, permutations, seed)
bootstrap <- pls_bootstrap(x, y, fit, axes, bootstraps, seed)
loo <- pls_leave_one_out(x_raw, y_raw, fit, axes)

axes_table <- data.frame(analysis = "main", axis = seq_along(fit$d), singular_value = fit$d,
                         share = fit$share, permutation_p = permutation$p,
                         score_r = sapply(seq_along(fit$d), function(a)
                           stats::cor(fit$x_scores[, a], fit$y_scores[, a])),
                         genes = ncol(x), events = ncol(y), edits = nrow(x))

# Sensitivity: per edited allele, a stricter recurrence, no synonymous edits,
# and splicing restricted to the direct or to the indirect events.
sensitivity <- list(
  per_allele = list(x_raw = per_allele(x_raw, fraction), y_raw = per_allele(y_raw, fraction)),
  recurrence_3 = list(
    x_raw = x_raw[, colnames(x_raw) %in% rownames(de$fdr)[rowSums(de$fdr < de_fdr) >= strict_edits]],
    y_raw = y_raw[, colnames(y_raw) %in% names(recurrence)[recurrence >= strict_edits]]),
  no_synonymous = list(x_raw = x_raw[!rownames(x_raw) %in% synonymous, ],
                       y_raw = y_raw[!rownames(y_raw) %in% synonymous, ]),
  direct_events = list(x_raw = x_raw, y_raw = y_raw[, colnames(y_raw) %in% direct_keys]),
  indirect_events = list(x_raw = x_raw, y_raw = y_raw[, !colnames(y_raw) %in% direct_keys]))
sensitivity_rows <- list()
agreement_rows <- list()
for (name in names(sensitivity)) {
  xs <- zscore(sensitivity[[name]]$x_raw)
  ys <- zscore(sensitivity[[name]]$y_raw)
  other <- pls_fit(xs, ys)
  p <- pls_permutation(xs, ys, max(1000, permutations %/% 5), seed)$p
  sensitivity_rows[[name]] <- data.frame(
    analysis = name, axis = seq_along(other$d), singular_value = other$d, share = other$share,
    permutation_p = p, score_r = sapply(seq_along(other$d), function(a)
      stats::cor(other$x_scores[, a], other$y_scores[, a])),
    genes = ncol(xs), events = ncol(ys), edits = nrow(xs))
  common_edits <- intersect(rownames(fit$x_scores), rownames(other$x_scores))
  agreement_rows[[name]] <- data.frame(
    analysis = name, axis = axes,
    gene_salience_r = salience_agreement(fit, other, axes),
    edit_score_r = sapply(axes, function(a) max(abs(stats::cor(
      fit$x_scores[common_edits, a], other$x_scores[common_edits, axes])))))
}
write_tsv(rbind(axes_table, do.call(rbind, sensitivity_rows)), "pls_axes.tsv")
write_tsv(do.call(rbind, agreement_rows), "pls_agreement.tsv")
write_tsv(data.frame(axis = rep(seq_along(permutation$observed), each = nrow(permutation$null)),
                     singular_value = as.vector(permutation$null)), "pls_null.tsv")
scores <- data.frame(edit = rownames(x), fit$x_scores[, axes, drop = FALSE],
                     fit$y_scores[, axes, drop = FALSE])
colnames(scores) <- c("edit", paste0("expression_", axes), paste0("splicing_", axes))
write_tsv(scores, "pls_scores.tsv")
write_tsv(data.frame(edit = rownames(loo), loo), "pls_leave_one_out.tsv")

gene_table <- data.frame(gene_id = colnames(x), gene_name = de$gene_name[colnames(x)],
                         salience = fit$u[, axes, drop = FALSE], ratio = bootstrap$u,
                         log_cpm = log_cpm_mean[colnames(x)])
write_tsv(gene_table, "pls_genes.tsv")
event_table <- data.frame(event_info[match(colnames(y), event_info$key), ],
                          direct = colnames(y) %in% direct_keys,
                          edits_called = as.vector(recurrence[colnames(y)]),
                          salience = fit$v[, axes, drop = FALSE], ratio = bootstrap$v)
write_tsv(event_table, "pls_events.tsv")
write_tsv(data.frame(edit = rownames(x), x_raw[, c(head(order(-abs(bootstrap$u[, 1])), 25),
                                                   head(order(-abs(bootstrap$u[, 2])), 25))],
                     check.names = FALSE), "pls_top_gene_logfc.tsv")
write_tsv(data.frame(edit = rownames(y), y_raw[, c(head(order(-abs(bootstrap$v[, 1])), 25),
                                                   head(order(-abs(bootstrap$v[, 2])), 25))],
                     check.names = FALSE), "pls_top_event_dpsi.tsv")

# Same-gene consequence -----------------------------------------------------------------------

consequence <- utils::read.delim(argument("consequence"))
consequence <- consequence[consequence$contrast != background, ]
cis <- cis_groups(consequence, de$log_fc, de$fdr, de_fdr)
tests <- cis_tests(cis)
write_tsv(cis, "cis_genes.tsv")
write_tsv(tests$per_edit, "cis_tests.tsv")
write_tsv(tests$pooled, "cis_pooled.tsv")
write_tsv(cis_share(cis, de$fdr, de$log_fc, de_fdr), "cis_share.tsv")
write_tsv(as.data.frame(table(consequence = consequence$consequence, event = consequence$event)),
          "consequence_counts.tsv")

# Splicing regulators ----------------------------------------------------------------------------

gene_sets <- readRDS(argument("gene-sets"))$geneSets
regulator_symbols <- unique(unlist(gene_sets[c("GOBP_RNA_SPLICING", "REACTOME_MRNA_SPLICING")]))
regulators <- names(de$gene_name)[de$gene_name %in% regulator_symbols]
expressed <- rownames(de$log_fc)
enrichment <- list()
for (edit in edits) {
  spliced <- unique(events$gene_id[events$contrast == paste0(edit, "_vs_intergenic")])
  if (length(spliced) >= 5) {
    enrichment[[paste(edit, "spliced")]] <- cbind(
      edit = edit, flagged_set = "spliced genes",
      matched_enrichment(expressed, spliced, regulators, log_cpm_mean))
  }
  de_genes <- expressed[de$fdr[, edit] < de_fdr]
  if (length(de_genes) >= 5) {
    enrichment[[paste(edit, "de")]] <- cbind(
      edit = edit, flagged_set = "DE genes",
      matched_enrichment(expressed, de_genes, regulators, log_cpm_mean))
  }
}
for (a in axes) {
  axis_genes <- colnames(x)[abs(bootstrap$u[, a]) > 3]
  enrichment[[paste("axis", a, "genes")]] <- cbind(
    edit = paste("axis", a), flagged_set = "axis genes, |bootstrap ratio| > 3",
    matched_enrichment(colnames(x), axis_genes, regulators, log_cpm_mean))
  event_genes <- unique(event_table$gene_id)
  axis_events <- unique(event_table$gene_id[abs(bootstrap$v[, a]) > 3])
  enrichment[[paste("axis", a, "events")]] <- cbind(
    edit = paste("axis", a), flagged_set = "genes of axis events, |bootstrap ratio| > 3",
    matched_enrichment(event_genes[event_genes %in% names(log_cpm_mean)],
                       axis_events, regulators, log_cpm_mean))
}
enrichment_table <- do.call(rbind, enrichment)
enrichment_table$fdr <- stats::p.adjust(enrichment_table$p, "BH")
write_tsv(enrichment_table, "regulator_enrichment.tsv")

autoregulation <- consequence[consequence$gene_id %in% regulators, ]
autoregulation$edit <- sub("_vs_.*$", "", autoregulation$contrast)
autoregulation <- autoregulation[autoregulation$edit %in% edits, ]
autoregulation$logFC <- de$log_fc[cbind(autoregulation$gene_id, autoregulation$edit)]
autoregulation$de_fdr <- de$fdr[cbind(autoregulation$gene_id, autoregulation$edit)]
autoregulation <- autoregulation[!is.na(autoregulation$de_fdr) & autoregulation$de_fdr < de_fdr, ]
write_tsv(autoregulation[order(autoregulation$gene_name, autoregulation$edit),
                         c("edit", "gene_name", "event", "delta_psi", "consequence",
                           "toward_nonproductive", "logFC", "de_fdr")], "regulator_autoregulation.tsv")
regulator_profile <- de$log_fc[regulators[regulators %in% rownames(de$log_fc)], edits]
write_tsv(data.frame(gene_name = de$gene_name[rownames(regulator_profile)],
                     round(regulator_profile, 3), check.names = FALSE),
          "regulator_logfc.tsv")

# Within-edit coupling --------------------------------------------------------------------------

modules <- expression_modules(t(x_raw))
module_genes <- split(names(modules)[!is.na(modules)], modules[!is.na(modules)])
counts <- utils::read.delim(argument("counts"), row.names = 1, check.names = FALSE)
psi <- tapply(psi_long$psi, list(psi_long$key, psi_long$sample_id), mean)
libraries <- intersect(intersect(colnames(counts), colnames(psi)), names(library_condition))
dge <- calcNormFactors(DGEList(counts[, libraries]))
library_log_cpm <- cpm(dge, log = TRUE, prior.count = 2)
# TMM logCPM per library for MOFA: the recurrent DE genes, with the number of
# edits each is DE in so the MOFA script can apply a stricter rule. ADR 0043.
mofa_genes <- colnames(x)[colnames(x) %in% rownames(library_log_cpm)]
write_tsv(data.frame(gene_id = mofa_genes, gene_name = de$gene_name[mofa_genes],
                     regulator = mofa_genes %in% regulators,
                     n_edits = rowSums(de$fdr[mofa_genes, , drop = FALSE] < de_fdr),
                     round(library_log_cpm[mofa_genes, ], 4), check.names = FALSE),
          "library_logcpm.tsv")
# The edits each of those genes is DE in, for a MOFA fit over a subset of the
# edits. ADR 0047.
de_calls <- which(de$fdr[mofa_genes, , drop = FALSE] < de_fdr, arr.ind = TRUE)
write_tsv(data.frame(gene_id = mofa_genes[de_calls[, "row"]],
                     edit = colnames(de$fdr)[de_calls[, "col"]]), "library_de_calls.tsv")
z <- t(scale(t(library_log_cpm[unlist(module_genes), ])))
module_scores <- t(sapply(module_genes, function(g) colMeans(z[g, , drop = FALSE])))
condition <- factor(library_condition[libraries])
expressed_libraries <- library_log_cpm[rowMeans(library_log_cpm) > 2, ]
residual <- t(apply(expressed_libraries, 1, function(v) stats::resid(stats::lm(v ~ condition))))
technical <- stats::prcomp(t(residual))$x[, 1:2]
dose <- stats::setNames(rep(0, length(libraries)), libraries)
matched <- allele$sample_id %in% libraries
dose[allele$sample_id[matched]] <- allele$alt_fraction[matched]
covariates <- data.frame(
  condition = condition,
  pool = factor(stats::setNames(samples$pools, samples$sample_id)[libraries]),
  depth = log10(dge$samples$lib.size), technical_1 = technical[, 1],
  technical_2 = technical[, 2], dose = dose)
within <- within_edit(module_scores, psi[colnames(y), libraries, drop = FALSE], covariates)
within$fdr <- stats::p.adjust(within$p, "BH")
write_tsv(within, "within_edit.tsv")
write_tsv(data.frame(gene_id = names(modules)[!is.na(modules)],
                     gene_name = de$gene_name[names(modules)[!is.na(modules)]],
                     module = modules[!is.na(modules)]), "modules.tsv")
write_tsv(data.frame(
  pairs = nrow(within), below_05 = mean(within$p < 0.05), below_01 = mean(within$p < 0.01),
  pi0 = min(1, mean(within$p > 0.5) / 0.5), bh_below_0.1 = sum(within$fdr < 0.1),
  residual_df = stats::median(within$df),
  technical_1_share = summary(stats::prcomp(t(residual)))$importance[2, 1]), "within_summary.tsv")
message("done")
