# Edit by feature profiles from each readout, and the tests over their pairwise
# similarity, for questions.Rmd and the figures. Needs correlations.R and dplyr.

CONTROL_PREFIX <- "^(inter_|chr)"

# The edits the manuscript draft groups with K700E.
LIKE_K700E <- c("K700E", "K741E", "W658C", "A1190E", "K666R", "L747W")

# Mean per condition over the chosen libraries, minus the mean over the control
# conditions. `values` is features by library; returns edits by features.
condition_profiles <- function(values, samples, replicates = NULL) {
  if (!is.null(replicates)) samples <- samples[samples$replicate %in% replicates, ]
  samples <- samples[samples$sample_id %in% colnames(values), ]
  conditions <- split(samples$sample_id, samples$condition_id)
  means <- sapply(conditions, function(ids) rowMeans(values[, ids, drop = FALSE], na.rm = TRUE))
  controls <- unique(samples$condition_id[samples$group == "control"])
  profiles <- means - rowMeans(means[, controls, drop = FALSE], na.rm = TRUE)
  t(profiles[, setdiff(colnames(profiles), controls), drop = FALSE])
}

# Pearson r between the shifts of two edits that share no control library.
# A shift against the pooled controls carries the noise of the control mean
# in every edit, so two edits without an effect still correlate (r 0.33 with
# 3 libraries per edit and 6 controls). Here one edit of the pair is taken
# against the first control condition and the other against the second, and r
# is the mean over the two assignments, so edits without an effect have an
# expected r of 0. Needs exactly two control conditions; the diagonal is 1.
# `values` is features by library.
split_control_correlation <- function(values, samples, edits) {
  samples <- samples[samples$sample_id %in% colnames(values), ]
  libraries <- split(samples$sample_id, samples$condition_id)
  means <- sapply(libraries, function(ids) rowMeans(values[, ids, drop = FALSE], na.rm = TRUE))
  controls <- sort(unique(samples$condition_id[samples$group == "control"]))
  stopifnot(length(controls) == 2)
  against_first <- means[, edits, drop = FALSE] - means[, controls[1]]
  against_second <- means[, edits, drop = FALSE] - means[, controls[2]]
  similarity <- (cor(against_first, against_second, use = "pairwise.complete.obs") +
                   cor(against_second, against_first, use = "pairwise.complete.obs")) / 2
  diag(similarity) <- 1
  similarity
}

# Log2 counts per million per library, with a prior count scaled by library
# size as edgeR's cpm does. Library sizes are the total counts. `counts` has
# gene_id and one column per library.
library_log_cpm <- function(counts, prior_count = 2) {
  values <- as.matrix(counts[, setdiff(colnames(counts), "gene_id")])
  rownames(values) <- counts$gene_id
  sizes <- colSums(values)
  prior <- prior_count * sizes / mean(sizes)
  log2(t((t(values) + prior) / (sizes + 2 * prior)) * 1e6)
}

# Delta PSI per edit over the events any contrast called.
dpsi_profiles <- function(library_psi, samples, called_keys, replicates = NULL) {
  psi <- library_psi[library_psi$key %in% called_keys, ]
  wide <- tidyr::pivot_wider(psi[, c("key", "sample_id", "psi")],
                             names_from = sample_id, values_from = psi)
  values <- as.matrix(wide[, -1])
  rownames(values) <- wide$key
  condition_profiles(values, samples, replicates)
}

# Log CPM shift per edit over the chosen genes, from the per-library table.
logcpm_profiles <- function(library_logcpm, samples, genes, replicates = NULL) {
  rows <- library_logcpm[library_logcpm$gene_id %in% genes, ]
  values <- as.matrix(rows[, intersect(colnames(rows), samples$sample_id)])
  rownames(values) <- rows$gene_id
  condition_profiles(values, samples, replicates)
}

# edgeR log fold change per edit over the genes called in any contrast.
logfc_profiles <- function(dge, fdr) {
  dge$edit <- sub("_vs_.*$", "", dge$contrast)
  called <- unique(dge$gene_id[dge$FDR <= fdr])
  wide <- tidyr::pivot_wider(dge[dge$gene_id %in% called, c("edit", "gene_id", "logFC")],
                             names_from = gene_id, values_from = logFC)
  values <- as.matrix(wide[, -1])
  rownames(values) <- wide$edit
  values
}

# The two platforms over the responsive genes, from the concordance table.
responsive_profiles <- function(responsive) {
  one <- function(column) {
    wide <- tidyr::pivot_wider(responsive[, c("condition_id", "gene", column)],
                               names_from = gene, values_from = all_of(column))
    values <- as.matrix(wide[, -1])
    rownames(values) <- wide$condition_id
    values
  }
  list(bulk = one("bulk_lfc"), screen = one("screen_lfc"))
}

# Centred log ratio of mean program usage per variant against the controls.
usage_profiles <- function(usage, subset = "all_moi1", min_cells = 100) {
  usage <- usage[usage$subset == subset & usage$n_cells >= min_cells, ]
  wide <- tidyr::pivot_wider(usage[, c("variant", "program", "mean_usage")],
                             names_from = program, values_from = mean_usage)
  values <- log2(as.matrix(wide[, -1]) + 1e-4)
  rownames(values) <- sub("\\*$", "ter", wide$variant)
  clr <- values - rowMeans(values)
  controls <- grepl(CONTROL_PREFIX, rownames(clr))
  rise <- sweep(clr[!controls, , drop = FALSE], 2, colMeans(clr[controls, , drop = FALSE]))
  rise
}

# Pearson over the features two edits share; 1 minus it as the distance.
correlation_distance <- function(profiles) {
  1 - suppressWarnings(cor(t(profiles), use = "pairwise.complete.obs"))
}

# |s_i - s_j| over the labels, for a partial Mantel on severity.
difference_matrix <- function(values, labels) {
  out <- abs(outer(values, values, `-`))
  dimnames(out) <- list(labels, labels)
  out
}

upper_values <- function(matrix, labels) {
  matrix <- matrix[labels, labels]
  matrix[upper.tri(matrix)]
}

# Partial Mantel: rank the three upper triangles, regress x and y on z, and
# correlate the residuals; the null permutes the labels of y jointly.
partial_mantel_spearman <- function(labels, matrix_x, matrix_y, matrix_z, draws = 10000,
                                    seed = 1) {
  x <- rank(upper_values(matrix_x, labels))
  z <- rank(upper_values(matrix_z, labels))
  rx <- resid(lm(x ~ z))
  statistic <- function(y) cor(rx, resid(lm(rank(y) ~ z)))
  observed <- statistic(upper_values(matrix_y, labels))
  set.seed(seed)
  drawn <- replicate(draws, statistic(upper_values(matrix_y, sample(labels))))
  list(rho = observed, p_value = (1 + sum(abs(drawn) >= abs(observed))) / (draws + 1),
       n_pairs = length(x))
}

# The Mantel rho with each label left out, to show what one edit carries.
mantel_leave_one_out <- function(labels, matrix_x, matrix_y, draws = 2000) {
  dplyr::bind_rows(lapply(labels, function(left_out) {
    kept <- setdiff(labels, left_out)
    test <- mantel_spearman(kept, matrix_x, matrix_y, draws = draws)
    dplyr::tibble(left_out = left_out, rho = test$rho, p_value = test$p_value)
  }))
}

# Share of edits whose nearest neighbour is the same in both distances, against
# the labels of the second distance permuted.
nearest_neighbour_agreement <- function(labels, distance_x, distance_y, draws = 10000,
                                        seed = 1) {
  nearest <- function(distance) {
    distance <- distance[labels, labels]
    diag(distance) <- Inf
    labels[apply(distance, 1, which.min)]
  }
  x <- nearest(distance_x)
  agreement <- function(permuted) {
    y <- distance_y[permuted, permuted]
    dimnames(y) <- list(labels, labels)
    mean(x == nearest(y))
  }
  observed <- agreement(labels)
  set.seed(seed)
  drawn <- replicate(draws, agreement(sample(labels)))
  list(share = observed, expected = 1 / (length(labels) - 1),
       p_value = (1 + sum(drawn >= observed)) / (draws + 1), n = length(labels))
}

# PERMANOVA (Anderson 2001): pseudo F of a grouping on a distance matrix,
# against the group labels permuted.
permanova <- function(distance, groups, draws = 10000, seed = 1) {
  d2 <- as.matrix(distance) ^ 2
  n <- nrow(d2)
  total <- sum(d2[upper.tri(d2)]) / n
  pseudo_f <- function(g) {
    within <- sum(sapply(split(seq_len(n), g), function(members) {
      sum(d2[members, members][upper.tri(d2[members, members])]) / length(members)
    }))
    ((total - within) / (length(unique(g)) - 1)) / (within / (n - length(unique(g))))
  }
  observed <- pseudo_f(groups)
  set.seed(seed)
  drawn <- replicate(draws, pseudo_f(sample(groups)))
  list(f = observed, p_value = (1 + sum(drawn >= observed)) / (draws + 1),
       groups = length(unique(groups)), n = n)
}

# Mean distance between libraries of different edits over the mean between
# libraries of the same edit, against the edit labels permuted over libraries.
separation_ratio <- function(distance, condition, draws = 10000, seed = 1) {
  distance <- as.matrix(distance)
  pairs <- upper.tri(distance)
  ratio <- function(labels) {
    same <- outer(labels, labels, `==`)[pairs]
    mean(distance[pairs][!same]) / mean(distance[pairs][same])
  }
  observed <- ratio(condition)
  set.seed(seed)
  drawn <- replicate(draws, ratio(sample(condition)))
  list(ratio = observed, p_value = (1 + sum(drawn >= observed)) / (draws + 1))
}
