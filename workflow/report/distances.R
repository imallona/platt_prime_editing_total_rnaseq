annotation_colours <- function(palette_table) {
  ramp <- palette_scope(palette_table, "ramp")
  list(
    group = palette_scope(palette_table, "group"),
    consequence = palette_scope(palette_table, "consequence"),
    fitness_day19 = palette_scope(palette_table, "fitness"),
    read_length = palette_scope(palette_table, "read_length"),
    editing = setNames(
      colorRampPalette(c(ramp[["editing_low"]], ramp[["editing_high"]]))(4),
      c("none", "low", "mid", "high")))
}

viridis_ramp <- function(palette_table, n) {
  stops <- palette_scope(palette_table, "ramp")
  stops <- stops[grep("^viridis_", names(stops))]
  stops <- stops[order(as.numeric(sub("viridis_", "", names(stops))))]
  colorRampPalette(unname(stops))(n)
}

distance_breaks <- function(distances, n) {
  off <- distances[upper.tri(distances)]
  low <- min(off, na.rm = TRUE)
  high <- quantile(off, probs = 0.99, na.rm = TRUE)
  if (!is.finite(high) || high <= low) {
    high <- max(off, na.rm = TRUE)
  }
  edges <- seq(low, high, length.out = n + 1)
  edges[length(edges)] <- max(max(off, na.rm = TRUE), high)
  edges
}

distance_legend <- function(distances, unit = "") {
  off <- distances[upper.tri(distances)]
  edges <- distance_breaks(distances, 50)
  at <- seq(edges[1], edges[length(edges) - 1], length.out = 5)
  labels <- sprintf("%.3g", at)
  if (max(off, na.rm = TRUE) > at[length(at)]) {
    labels[length(labels)] <- paste0(labels[length(labels)], "+")
  }
  if (nzchar(unit)) {
    labels[length(labels)] <- paste0(labels[length(labels)], "\n\n", unit)
  }
  setNames(unname(at), labels)
}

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

distance_labels <- function(samples, ids) {
  readable <- samples %>%
    mutate(label = paste0(sample_id, " (", condition_id, ") ",
                          ifelse(topped_up, "125+150", "125")))
  labels <- readable$label[match(ids, readable$sample_id)]
  stopifnot(!any(is.na(labels)))
  labels
}

most_variable <- function(values, top) {
  centred <- values - rowMeans(values)
  chosen <- order(rowSums(centred^2), decreasing = TRUE)
  values[head(chosen, min(top, nrow(values))), , drop = FALSE]
}

common_logfc_distance <- function(logcpm, top) {
  chosen <- most_variable(logcpm, top)
  dist(t(chosen)) / sqrt(nrow(chosen))
}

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

mds_points <- function(distances) {
  fit <- cmdscale(distances, k = 2, eig = TRUE)
  positive <- fit$eig[fit$eig > 0]
  tibble(sample_id = rownames(as.matrix(distances)),
         dim1 = fit$points[, 1], dim2 = fit$points[, 2],
         share1 = 100 * positive[1] / sum(positive),
         share2 = 100 * positive[2] / sum(positive))
}
