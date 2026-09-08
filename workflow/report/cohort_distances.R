# Sourced by cohort_comparison.Rmd for the sample distance panels. `values` is a
# matrix of standardized deviations, events as rows and samples as columns.

# Events quantified in at least `min_quantified` of the samples of every cohort
# in `cohorts`. `sample_cohorts` is a named vector, sample id to cohort.
common_events <- function(values, sample_cohorts, cohorts, min_quantified) {
  quantified <- sapply(cohorts, function(cohort) {
    ids <- names(sample_cohorts)[sample_cohorts == cohort]
    rowMeans(!is.na(values[, ids, drop = FALSE]))
  })
  rownames(values)[rowSums(quantified >= min_quantified) == length(cohorts)]
}

# A missing deviation is read as 0, the wild type median, which pulls a sample
# towards the baseline rather than towards any edit.
zero_missing <- function(values) {
  values[is.na(values)] <- 0
  values
}

# Cosine distance between the columns: 0 same direction, 1 orthogonal, 2 opposite.
cosine_distance <- function(values) {
  values <- zero_missing(values)
  unit <- sweep(values, 2, sqrt(colSums(values^2)), "/")
  distance <- 1 - crossprod(unit)
  (distance + t(distance)) / 2
}

# Cosine distance from every column to one reference vector over the same rows.
cosine_to <- function(values, reference) {
  values <- zero_missing(values)
  1 - as.vector(crossprod(values, reference)) /
    (sqrt(colSums(values^2)) * sqrt(sum(reference^2)))
}

p_label <- function(p) {
  ifelse(p < 0.001, sprintf("p = %.0e", p), sprintf("p = %.3f", p))
}
