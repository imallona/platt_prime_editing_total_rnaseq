spearman_or_na <- function(x, y, minimum = 4) {
  if (sum(stats::complete.cases(x, y)) < minimum) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman", use = "complete.obs"))
}

partial_spearman <- function(x, y, z, minimum = 6) {
  ok <- stats::complete.cases(x, y, z)
  if (sum(ok) < minimum) return(NA_real_)
  rz <- rank(z[ok])
  cor(resid(lm(rank(x[ok]) ~ rz)), resid(lm(rank(y[ok]) ~ rz)))
}

spearman_permutation_p <- function(x, y, draws = 10000, seed = 1) {
  ok <- stats::complete.cases(x, y)
  if (sum(ok) < 4) return(NA_real_)
  x <- x[ok]
  y <- y[ok]
  observed <- abs(spearman_or_na(x, y))
  set.seed(seed)
  drawn <- replicate(draws, abs(suppressWarnings(
    cor(x, sample(y), method = "spearman"))))
  (1 + sum(drawn >= observed)) / (draws + 1)
}

editing_dose <- function(samples, allele_fraction) {
  gdna <- samples %>%
    dplyr::group_by(condition_id) %>%
    dplyr::summarise(
      libraries = dplyr::n(),
      gdna_editing = mean(as.numeric(editing_eff), na.rm = TRUE),
      gdna_editing_min = min(as.numeric(editing_eff), na.rm = TRUE),
      gdna_editing_max = max(as.numeric(editing_eff), na.rm = TRUE),
      depth = mean(as.numeric(pf_clusters), na.rm = TRUE),
      .groups = "drop")

  rna <- allele_fraction %>%
    dplyr::filter(own_site, sample_id %in% samples$sample_id) %>%
    dplyr::group_by(condition_id = sample_condition) %>%
    dplyr::summarise(
      rna_allele_fraction = 100 * mean(alt_fraction, na.rm = TRUE),
      rna_allele_fraction_min = 100 * min(alt_fraction, na.rm = TRUE),
      rna_allele_fraction_max = 100 * max(alt_fraction, na.rm = TRUE),
      .groups = "drop")

  dplyr::left_join(gdna, rna, by = "condition_id")
}

dose_correlations <- function(table, effects, doses, covariate = "depth",
                              draws = 10000, seed = 1) {
  rows <- list()
  for (effect in effects) {
    for (dose in doses) {
      rows[[length(rows) + 1]] <- data.frame(
        effect = effect,
        dose = dose,
        n = sum(stats::complete.cases(table[[effect]], table[[dose]])),
        rho = spearman_or_na(table[[effect]], table[[dose]]),
        rho_given_depth = partial_spearman(table[[effect]], table[[dose]],
                                           table[[covariate]]),
        p_permutation = spearman_permutation_p(table[[effect]], table[[dose]],
                                               draws = draws, seed = seed))
    }
  }
  do.call(rbind, rows)
}

partial_spearman_permutation_p <- function(x, y, z, draws = 10000, seed = 1, minimum = 6) {
  ok <- stats::complete.cases(x, y, z)
  if (sum(ok) < minimum) return(NA_real_)
  rx <- rank(x[ok])
  ry <- rank(y[ok])
  rz <- rank(z[ok])
  design <- cbind(1, rz)
  hat <- design %*% solve(crossprod(design), t(design))
  x_residual <- as.vector(rx - hat %*% rx)
  y_fitted <- as.vector(hat %*% ry)
  y_residual <- ry - y_fitted
  observed <- abs(cor(x_residual, y_residual))
  set.seed(seed)
  drawn <- replicate(draws, {
    permuted <- y_fitted + sample(y_residual)
    abs(cor(x_residual, as.vector(permuted - hat %*% permuted)))
  })
  (1 + sum(drawn >= observed, na.rm = TRUE)) / (draws + 1)
}

mantel_spearman <- function(labels, matrix_x, matrix_y, draws = 10000, seed = 1,
                            minimum_pairs = 4) {
  matrix_x <- matrix_x[labels, labels]
  matrix_y <- matrix_y[labels, labels]
  upper <- upper.tri(matrix_x)
  x <- matrix_x[upper]
  y <- matrix_y[upper]
  ok <- stats::complete.cases(x, y)
  if (sum(ok) < minimum_pairs) {
    return(list(rho = NA_real_, p_value = NA_real_, n_pairs = sum(ok)))
  }
  observed <- suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
  set.seed(seed)
  drawn <- replicate(draws, {
    permuted <- sample(labels)
    yp <- matrix_y[permuted, permuted][upper]
    suppressWarnings(cor(x[ok], yp[ok], method = "spearman"))
  })
  p_value <- (1 + sum(abs(drawn) >= abs(observed), na.rm = TRUE)) / (draws + 1)
  list(rho = observed, p_value = p_value, n_pairs = sum(ok))
}
