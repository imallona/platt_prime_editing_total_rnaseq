# Library distance heatmaps, shared by the splicing and the expression reports
# so a distance figure reads the same way in both. Sourced after palette.R.

# Annotation bars on the distance heatmaps. Kept apart from the event and
# condition palettes so a colour never means two things in the same figure.
annotation_colours <- list(
  group = c(edited = "#882255", control = "#88CCEE"),
  consequence = c(missense = "#CC6677", nonsense = "#AA4499",
                  synonymous = "#44AA99", intergenic = "#DDDDDD"),
  fitness_day19 = c(neutral = "#EEEEEE", detrimental = "#332288"),
  read_length = c(`125 nt` = "#EEEEEE", `125 + 150 nt` = "#332288"),
  editing = c(none = "#F7F7F7", low = "#C7E9C0", mid = "#74C476",
              high = "#238B45"))

viridis_ramp <- function(palette_table, n) {
  stops <- palette_scope(palette_table, "ramp")
  stops <- stops[grep("^viridis_", names(stops))]
  stops <- stops[order(as.numeric(sub("viridis_", "", names(stops))))]
  colorRampPalette(unname(stops))(n)
}

# Distances pile up in the middle: on this data 41 percent of pairs fall in the
# lowest fifth of the range, so an evenly spaced ramp spends a fifth of its
# colours on them and the replicate blocks wash out. One break per quantile
# gives every colour the same number of cells, which is what makes close and
# far separable by eye.
quantile_breaks <- function(distances, n) {
  off <- distances[upper.tri(distances)]
  edges <- unique(quantile(off, probs = seq(0, 1, length.out = n + 1),
                           na.rm = TRUE))
  # Heavy ties can collapse the edges; fall back to even spacing.
  if (length(edges) < 3) {
    edges <- seq(min(off, na.rm = TRUE), max(off, na.rm = TRUE),
                 length.out = n + 1)
  }
  edges
}

# Quartile ticks for the colour scale. pheatmap has no legend title and draws
# the labels inside the panel, so a unit appended here is clipped when it runs
# to two lines. The unit goes in the panel title instead; `unit` is kept for a
# short one and is empty by default.
quantile_legend <- function(distances, unit = "") {
  off <- distances[upper.tri(distances)]
  at <- quantile(off, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
  labels <- sprintf("%.3g", at)
  if (nzchar(unit)) {
    labels[length(labels)] <- paste0(labels[length(labels)], "\n\n", unit)
  }
  setNames(unname(at), labels)
}

# The metadata bars, in the row order of the distance matrix. sample_id stays
# the key until the caller renames rows and columns together: renaming first
# leaves unmatched labels as NA rownames, which pheatmap sees as an all NA
# annotation and tries to bin as continuous.
distance_bars <- function(samples, ids) {
  bars <- samples %>%
    filter(sample_id %in% ids) %>%
    mutate(read_length = ifelse(topped_up, "125 + 150 nt", "125 nt"),
           editing = cut(editing_eff, c(-1, 0, 35, 45, 100),
                         labels = c("none", "low", "mid", "high"))) %>%
    select(sample_id, group, consequence, fitness_day19, read_length, editing) %>%
    as.data.frame()
  rownames(bars) <- bars$sample_id
  bars[ids, setdiff(names(bars), "sample_id"), drop = FALSE]
}

# The library id alone says nothing on an axis, so it carries its edit.
distance_labels <- function(samples, ids) {
  readable <- samples %>%
    mutate(label = paste0(sample_id, " (", condition_id, ") ",
                          ifelse(topped_up, "125+150", "125")))
  labels <- readable$label[match(ids, readable$sample_id)]
  stopifnot(!any(is.na(labels)))
  labels
}

# Root mean square logCPM difference over the `top` most variable genes, the
# same genes for every pair. Euclidean up to the constant, so classical MDS on
# it concentrates variation in the leading dimensions and the percentages on the
# axes mean what they usually mean.
common_logfc_distance <- function(logcpm, top) {
  centred <- logcpm - rowMeans(logcpm)
  variable <- order(rowSums(centred^2), decreasing = TRUE)
  chosen <- logcpm[head(variable, min(top, nrow(logcpm))), , drop = FALSE]
  # dist() takes the differences directly. Expanding the square as
  # colSums(x^2) + colSums(y^2) - 2 x'y is faster and loses the low bits to
  # cancellation: two identical libraries came out 3e-8 apart rather than 0,
  # and the same cancellation puts small negatives on the diagonal, whose
  # square root is NaN.
  dist(t(chosen)) / sqrt(nrow(chosen))
}

# The leading log fold change between each pair of libraries: the root mean
# square of their largest per gene logCPM differences, over `top` genes chosen
# separately for each pair.
#
# Pairwise gene selection makes this strongly non-euclidean: every pair takes
# its own largest differences, so all pairs carry a similar offset and the
# double centred matrix has many near equal eigenvalues. An MDS of it puts a few
# percent on each axis. Use it for the heatmap, where only the ordering of
# distances matters, and common_logfc_distance for the MDS. Same definition plotMDS uses with
# gene.selection = "pairwise", computed here because the MDS object limma
# returns carries the double centred Gram matrix rather than the distances, and
# its diagonal is negative.
#
# It reads in log2 units, which is what makes it the expression counterpart of
# mean |dPSI| per gene: both are an average per gene difference.
leading_logfc_distance <- function(logcpm, top) {
  n <- ncol(logcpm)
  distances <- matrix(0, n, n,
                      dimnames = list(colnames(logcpm), colnames(logcpm)))
  for (i in seq_len(n - 1)) {
    for (j in seq(i + 1, n)) {
      delta <- abs(logcpm[, i] - logcpm[, j])
      largest <- head(sort(delta, decreasing = TRUE), min(top, length(delta)))
      distances[i, j] <- distances[j, i] <- sqrt(mean(largest^2))
    }
  }
  as.dist(distances)
}

# Classical multidimensional scaling of a distance matrix, with the share of
# variation each axis carries. Negative eigenvalues appear when the distance is
# not euclidean, as Spearman's is not; only the positive ones carry variation.
mds_points <- function(distances) {
  fit <- cmdscale(distances, k = 2, eig = TRUE)
  positive <- fit$eig[fit$eig > 0]
  tibble(sample_id = rownames(as.matrix(distances)),
         dim1 = fit$points[, 1], dim2 = fit$points[, 2],
         share1 = 100 * positive[1] / sum(positive),
         share2 = 100 * positive[2] / sum(positive))
}
