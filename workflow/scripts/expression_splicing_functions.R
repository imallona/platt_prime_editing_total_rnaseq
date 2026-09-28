# Splicing against differential expression across edits. ADR 0041.
#
# Sourced by expression_splicing.R and by tests/test_expression_splicing.py.
# Base R and stats only; edgeR is loaded by the caller for the library logCPM.

# Views ----------------------------------------------------------------------------------

# Gene by edit logFC and FDR from the edgeR tables, over the genes every table has.
de_matrices <- function(tables) {
  genes <- Reduce(intersect, lapply(tables, `[[`, "gene_id"))
  pick <- function(column) {
    out <- sapply(tables, function(t) t[[column]][match(genes, t$gene_id)])
    dimnames(out) <- list(genes, names(tables))
    out
  }
  list(log_fc = pick("logFC"), fdr = pick("FDR"),
       gene_name = setNames(tables[[1]]$gene_name[match(genes, tables[[1]]$gene_id)], genes))
}

# Edit by event dPSI from per-library PSI: the mean over the edit's libraries
# minus the mean over the control libraries. Events missing in any edit are
# dropped, since PLS needs complete rows.
delta_psi_matrix <- function(psi_long, library_condition, edits) {
  psi <- tapply(psi_long$psi, list(psi_long$key, psi_long$sample_id), mean)
  libraries <- intersect(colnames(psi), names(library_condition))
  psi <- psi[, libraries, drop = FALSE]
  controls <- libraries[!library_condition[libraries] %in% edits]
  if (!length(controls)) stop("no control libraries in the PSI table")
  control_mean <- rowMeans(psi[, controls, drop = FALSE], na.rm = TRUE)
  delta <- sapply(edits, function(edit) {
    mine <- libraries[library_condition[libraries] == edit]
    if (!length(mine)) return(rep(NA_real_, nrow(psi)))
    rowMeans(psi[, mine, drop = FALSE], na.rm = TRUE) - control_mean
  })
  rownames(delta) <- rownames(psi)
  delta[rowSums(!is.finite(delta)) == 0, , drop = FALSE]
}

# Columns constant across edits carry nothing and cannot be z-scored.
zscore <- function(m) {
  keep <- apply(m, 2, function(v) stats::sd(v) > 0)
  scale(m[, keep, drop = FALSE])
}

# PLS correlation ----------------------------------------------------------------------------
#
# The SVD of X'Y/(n - 1). With n edits far below the variable counts, X'Y =
# Vx (Dx Ux' Uy Dy) Vy' from the thin SVDs of each view, so an n by n core gives
# the singular values, and the saliences map back through Vx and Vy.

thin_svd <- function(m) svd(m, nu = min(dim(m)), nv = min(dim(m)))

pls_core <- function(sx, sy, rows_y = seq_len(nrow(sy$u))) {
  n <- nrow(sx$u)
  core <- (sx$d * t(sx$u)) %*% (sy$u[rows_y, , drop = FALSE] %*% diag(sy$d, length(sy$d)))
  svd(core / (n - 1))
}

pls_fit <- function(x, y) {
  sx <- thin_svd(x)
  sy <- thin_svd(y)
  core <- pls_core(sx, sy)
  u <- sx$v %*% core$u
  v <- sy$v %*% core$v
  dimnames(u) <- list(colnames(x), NULL)
  dimnames(v) <- list(colnames(y), NULL)
  list(d = core$d, u = u, v = v, x_scores = x %*% u, y_scores = y %*% v,
       share = core$d^2 / sum(core$d^2))
}

# Each singular value against the same rank over permutations of Y's rows, which
# breaks the pairing of edits between the views and keeps each view's structure.
pls_permutation <- function(x, y, draws, seed = 1) {
  set.seed(seed)
  sx <- thin_svd(x)
  sy <- thin_svd(y)
  observed <- pls_core(sx, sy)$d
  null <- t(replicate(draws, pls_core(sx, sy, sample(nrow(y)))$d))
  list(observed = observed, null = null,
       p = (colSums(null >= rep(observed, each = draws)) + 1) / (draws + 1))
}

# Saliences over their bootstrap standard deviation. A resample's axis is
# flipped to agree in sign with the full fit, since an SVD's signs are arbitrary.
pls_bootstrap <- function(x, y, fit, axes, draws, seed = 1) {
  set.seed(seed)
  boot_u <- array(NA_real_, c(draws, ncol(x), length(axes)))
  boot_v <- array(NA_real_, c(draws, ncol(y), length(axes)))
  for (draw in seq_len(draws)) {
    rows <- sample(nrow(x), replace = TRUE)
    b <- pls_fit(x[rows, , drop = FALSE], y[rows, , drop = FALSE])
    for (i in seq_along(axes)) {
      a <- axes[i]
      flip <- sign(sum(b$u[, a] * fit$u[, a]))
      if (flip == 0) flip <- 1
      boot_u[draw, , i] <- flip * b$u[, a]
      boot_v[draw, , i] <- flip * b$v[, a]
    }
  }
  ratio <- function(salience, boot) {
    out <- sapply(seq_along(axes), function(i) salience[, axes[i]] / apply(boot[, , i], 2, stats::sd))
    matrix(out, ncol = length(axes), dimnames = list(rownames(salience), paste0("axis_", axes)))
  }
  list(u = ratio(fit$u, boot_u), v = ratio(fit$v, boot_v))
}

# For each left-out edit, the largest |correlation| of each full-fit gene
# salience with the refitted ones: 1 means the axis is found without that edit.
pls_leave_one_out <- function(x_raw, y_raw, fit, axes) {
  out <- t(sapply(seq_len(nrow(x_raw)), function(drop) {
    x <- zscore(x_raw[-drop, , drop = FALSE])
    y <- zscore(y_raw[-drop, , drop = FALSE])
    refit <- pls_fit(x, y)
    common <- intersect(rownames(fit$u), rownames(refit$u))
    sapply(axes, function(a) max(abs(stats::cor(fit$u[common, a], refit$u[common, axes]))))
  }))
  matrix(out, ncol = length(axes), dimnames = list(rownames(x_raw), paste0("axis_", axes)))
}

# How far another analysis finds the same axes: best |r| of gene saliences over
# its first axes, on the genes both kept.
salience_agreement <- function(fit, other, axes) {
  common <- intersect(rownames(fit$u), rownames(other$u))
  sapply(axes, function(a) max(abs(stats::cor(fit$u[common, a],
                                                other$u[common, seq_len(max(axes))]))))
}

# Each edit's rows divided by its RNA allele fraction: effects per edited allele.
per_allele <- function(m, fraction) {
  per_row <- as.vector(fraction[rownames(m)])
  if (any(is.na(per_row) | per_row <= 0)) stop("an edit has no positive allele fraction")
  # A vector of nrow(m) recycles down the columns, so row i is divided by per_row[i].
  m / per_row
}

# Same-gene consequence ---------------------------------------------------------------------
#
# One row per edit and gene with a significant event: the gene's logFC and the
# consequence group of its strongest event. Groups: toward a premature stop
# (frameshift or retained intron, moved toward the non-productive form), away
# from it, in frame, outside CDS.
cis_groups <- function(consequence, log_fc, fdr, de_fdr) {
  consequence <- consequence[consequence$gene_id %in% rownames(log_fc), ]
  consequence$edit <- sub("_vs_.*$", "", consequence$contrast)
  consequence <- consequence[consequence$edit %in% colnames(log_fc), ]
  toward <- consequence$toward_nonproductive %in% c(TRUE, "True", "TRUE")
  away <- consequence$toward_nonproductive %in% c(FALSE, "False", "FALSE")
  consequence$group <- ifelse(
    consequence$consequence == "outside CDS", "outside CDS",
    ifelse(consequence$consequence == "in frame", "in frame",
           ifelse(toward, "toward premature stop",
                  ifelse(away, "away from premature stop", "premature stop, form unclear"))))
  consequence <- consequence[order(-abs(consequence$delta_psi)), ]
  one <- consequence[!duplicated(paste(consequence$edit, consequence$gene_id)), ]
  one$logFC <- log_fc[cbind(one$gene_id, one$edit)]
  one$de <- fdr[cbind(one$gene_id, one$edit)] < de_fdr
  one
}

# logFC of the genes moved toward a premature stop against those with an in
# frame event, per edit (Wilcoxon) and pooled with edit as a factor (lm).
cis_tests <- function(genes, min_genes = 5) {
  per_edit <- do.call(rbind, lapply(split(genes, genes$edit), function(one) {
    toward <- one$logFC[one$group == "toward premature stop"]
    frame <- one$logFC[one$group == "in frame"]
    test <- if (length(toward) >= min_genes && length(frame) >= min_genes) {
      stats::wilcox.test(toward, frame)$p.value
    } else NA_real_
    data.frame(edit = one$edit[1], toward = length(toward), in_frame = length(frame),
               median_toward = if (length(toward)) stats::median(toward) else NA_real_,
               median_in_frame = if (length(frame)) stats::median(frame) else NA_real_,
               p = test)
  }))
  per_edit$fdr <- stats::p.adjust(per_edit$p, "BH")
  compared <- c("toward premature stop", "away from premature stop")
  pooled_data <- genes[genes$group %in% c("in frame", compared), ]
  pooled_data$group <- factor(pooled_data$group, c("in frame", compared))
  fit <- stats::lm(logFC ~ group + edit, data = pooled_data)
  coefficients <- summary(fit)$coefficients
  pooled <- do.call(rbind, lapply(compared, function(group) {
    row <- paste0("group", group)
    if (!row %in% rownames(coefficients)) return(NULL)
    data.frame(comparison = paste(group, "minus in frame"),
               difference = coefficients[row, "Estimate"],
               se = coefficients[row, "Std. Error"], p = coefficients[row, "Pr(>|t|)"],
               genes = sum(pooled_data$group == group),
               in_frame_genes = sum(pooled_data$group == "in frame"))
  }))
  list(per_edit = per_edit, pooled = pooled)
}

# Share of each edit's down-regulated DE genes carrying an event moved toward a
# premature stop in the same gene.
cis_share <- function(genes, fdr, log_fc, de_fdr) {
  do.call(rbind, lapply(colnames(log_fc), function(edit) {
    down <- rownames(log_fc)[fdr[, edit] < de_fdr & log_fc[, edit] < 0]
    toward <- genes$gene_id[genes$edit == edit & genes$group == "toward premature stop"]
    data.frame(edit = edit, down_genes = length(down), with_premature_stop = sum(down %in% toward),
               share = if (length(down)) mean(down %in% toward) else NA_real_)
  }))
}

# Splicing regulators --------------------------------------------------------------------
#
# Over-representation of a gene set among flagged genes, within expression
# deciles of the universe (Cochran-Mantel-Haenszel), so a set of highly
# expressed genes is not called enriched for being easy to detect.
matched_enrichment <- function(universe, flagged, members, log_cpm, bins = 10) {
  universe <- unique(universe)
  decile <- stats::setNames(dplyr_ntile(log_cpm[universe], bins), universe)
  is_member <- factor(universe %in% members, c(TRUE, FALSE))
  is_flagged <- factor(universe %in% flagged, c(TRUE, FALSE))
  strata <- table(is_member, is_flagged, decile)
  strata <- strata[, , apply(strata, 3, function(s) all(dim(s) == 2) && sum(s) > 1), drop = FALSE]
  test <- tryCatch(stats::mantelhaen.test(strata, exact = FALSE), error = function(e) NULL)
  data.frame(universe = length(universe), flagged = sum(universe %in% flagged),
             members = sum(universe %in% members),
             both = sum(universe %in% flagged & universe %in% members),
             odds_ratio = if (is.null(test)) NA_real_ else unname(test$estimate),
             p = if (is.null(test)) NA_real_ else test$p.value)
}

dplyr_ntile <- function(x, n) {
  ranks <- rank(x, ties.method = "first", na.last = "keep")
  floor(n * (ranks - 1) / sum(!is.na(x))) + 1
}

# Within-edit coupling -------------------------------------------------------------------
#
# Genes grouped by their logFC profile across edits (average linkage on
# 1 - Pearson, cut at `cut`), clusters below min_genes dropped.
expression_modules <- function(profile, cut = 0.5, min_genes = 15) {
  tree <- stats::hclust(stats::as.dist(1 - stats::cor(t(profile))), method = "average")
  cluster <- stats::cutree(tree, h = cut)
  sizes <- table(cluster)
  kept <- as.integer(names(sizes)[sizes >= min_genes])
  module <- ifelse(cluster %in% kept, paste0("M", match(cluster, kept)), NA_character_)
  stats::setNames(module, rownames(profile))
}

# Partial correlation of two vectors given a design, with the residual df of the
# design: after removing condition means a cor.test on n - 2 df is anti-conservative.
partial_test <- function(a, b, design) {
  q <- qr(design)
  ra <- as.vector(qr.resid(q, a))
  rb <- as.vector(qr.resid(q, b))
  r <- stats::cor(ra, rb)
  df <- length(a) - q$rank - 1
  c(r = r, p = 2 * stats::pt(-abs(r * sqrt(df / (1 - r^2))), df), df = df)
}

# Every module score against every event's PSI over the libraries, given the
# library covariates (a data frame with a `condition` column).
within_edit <- function(scores, psi, covariates) {
  do.call(rbind, lapply(rownames(psi), function(key) {
    value <- psi[key, ]
    keep <- is.finite(value)
    design <- stats::model.matrix(~ ., data = covariates[keep, , drop = FALSE])
    tests <- t(apply(scores[, keep, drop = FALSE], 1, partial_test, b = value[keep],
                     design = design))
    data.frame(module = rownames(scores), key = key, r = tests[, "r"], p = tests[, "p"],
               df = tests[, "df"], libraries = sum(keep))
  }))
}
