# Figure N: the questions raised in review on 2026-09-11 about the HEAT 4-8
# hotspot and the general severity relationship, kept as one figure separate
# from figures 3 and 4 until its final number is decided. Sourced after
# theme.R, correlations.R, figures.R and figure4_panels.R for print_theme,
# font, minor_mm, pseudo_log, count_breaks, spearman_or_na, partial_spearman,
# partial_spearman_permutation_p, mantel_spearman and category_colours.

# A subtitle wrapped to fit a square panel a third of the page wide, never
# breaking inside "rho = 0.36" or "p < 0.001".
wrapped_subtitle <- function(...) {
  glued <- gsub(" ([=<]) ", "\x1f\\1\x1f", sprintf(...))
  gsub("\x1f", " ", paste(strwrap(glued, width = 42), collapse = "\n"))
}

# The residue span of one region ("HEAT 4-8" or "HEAT 9-12") from the repeat
# table sf3b1_heat_repeats.py writes.
heat_region_window <- function(repeats, region = "HEAT 4-8") {
  inside <- repeats[repeats$region == region, ]
  if (!nrow(inside)) stop("no repeat carries region ", region, call. = FALSE)
  c(start = min(inside$start), end = max(inside$end))
}

hd_group <- function(residue, window) {
  ifelse(residue >= window[["start"]] & residue <= window[["end"]],
         "HEAT 4-8", "outside HEAT 4-8")
}

# A ratio column that stays NA rather than dividing by zero.
share_column <- function(features, numerator, denominator) {
  ifelse(features[[denominator]] > 0,
         features[[numerator]] / features[[denominator]], NA_real_)
}

format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("< 0.001")
  sprintf("%.3f", p)
}

# "p = 0.046" or "p < 0.001".
p_label <- function(p) {
  value <- format_p(p)
  if (startsWith(value, "<")) paste("p", value) else paste("p =", value)
}

format_rho <- function(rho) if (is.na(rho)) "NA" else sprintf("%.2f", rho)

# One point per edit, split by HEAT 4-8 membership, a Wilcoxon rank-sum test
# between the two groups. Nonsense and synonymous edits are left out: a
# nonsense edit truncates the protein rather than acting at one position, and a
# synonymous edit calls too few events for a share to mean anything.
hd_group_test <- function(features, column, window,
                          exclude_consequence = c("nonsense", "synonymous")) {
  data <- features[!features$consequence %in% exclude_consequence &
                     !is.na(features[[column]]), ]
  data$group <- factor(hd_group(data$residue, window),
                       levels = c("HEAT 4-8", "outside HEAT 4-8"))
  test <- if (nlevels(droplevels(data$group)) == 2) {
    suppressWarnings(wilcox.test(data[[column]] ~ data$group))
  } else {
    list(p.value = NA_real_)
  }
  list(data = data, p_value = test$p.value, n = table(data$group))
}

# Neighbouring values in a group alternate left, centre and right, so close
# points stay apart without a random jitter.
spread_offsets <- function(group, value, step = 0.08) {
  offsets <- numeric(length(value))
  for (level in unique(group)) {
    rows <- which(group == level)
    by_value <- rows[order(value[rows])]
    offsets[by_value] <- (seq_along(by_value) %% 3 - 1) * step
  }
  offsets
}

# One boxplot and spread points over two groups, the edits named in a column
# beside each box, with the test result as a subtitle. `label` names the y
# axis, `percent` scales a fraction to 0-100 and `note` ends the subtitle.
hd_group_panel <- function(features, column, window, label, percent = TRUE,
                           note = NULL) {
  result <- hd_group_test(features, column, window)
  data <- result$data
  data$value <- (if (percent) 100 else 1) * data[[column]]
  data$x <- as.numeric(data$group) + spread_offsets(data$group, data$value)
  subtitle <- wrapped_subtitle("Wilcoxon rank-sum, n = %d and %d, %s%s",
                               result$n[["HEAT 4-8"]], result$n[["outside HEAT 4-8"]],
                               p_label(result$p_value),
                               if (is.null(note)) "" else paste0(". ", note))
  # side -1 puts the names left of the first box, +1 right of the second.
  name_column <- function(rows, side) {
    ggrepel::geom_text_repel(data = data[rows, ], aes(label = edit),
                             size = minor_mm, family = font, direction = "y",
                             nudge_x = side * 0.35, hjust = if (side < 0) 1 else 0,
                             xlim = if (side < 0) c(-Inf, 0.75) else c(2.25, Inf),
                             box.padding = 0.1, segment.size = 0.2,
                             segment.colour = "grey60", min.segment.length = 0,
                             max.overlaps = Inf, seed = 1)
  }
  inside <- data$group == "HEAT 4-8"
  ggplot(data, aes(x, value)) +
    geom_boxplot(aes(x = as.numeric(group), group = group), outlier.shape = NA,
                 width = 0.45, colour = "grey45", fill = NA, linewidth = 0.3) +
    geom_point(aes(colour = category), size = 1.4) +
    name_column(inside, -1) +
    name_column(!inside, 1) +
    scale_x_continuous(breaks = 1:2, labels = levels(data$group), limits = c(0.1, 2.9),
                       expand = c(0, 0)) +
    scale_colour_manual(values = category_colours, name = "category", guide = "none") +
    labs(x = NULL, y = label, subtitle = subtitle) +
    fig4_theme + square
}

# HEAT 4-8 residues call proportionally more A3SS events than the rest of the
# protein (excluding G241ter and the synonymous edits, see hd_group_test).
panel_hd_a3ss_share <- function(features, window) {
  features$a3ss_share <- share_column(features, "events_a3ss", "events_total")
  hd_group_panel(features, "a3ss_share", window,
                 "A3SS share of called\nsplicing events (%)")
}

# Upstream against downstream gains inside the 10 to 30 nt window, per edit,
# from the acceptor direction summary. Over all shift distances the split mixes
# alternative exons with cryptic acceptors (ADR 0028), so only the window
# counts are used. An edit under `min_window_events` gets no share.
window_direction_shares <- function(features, direction, min_window_events = 5) {
  counts <- data.frame(edit = sub("_vs_.*$", "", direction$contrast),
                       window_upstream = direction$window_upstream,
                       window_downstream = direction$window_downstream)
  data <- merge(features, counts, by = "edit", all.x = TRUE)
  data$window_events <- data$window_upstream + data$window_downstream
  data$window_upstream_share <- ifelse(
    !is.na(data$window_events) & data$window_events >= min_window_events,
    data$window_upstream / data$window_events, NA_real_)
  data
}

# The same split for the direction of the window shift, with the edits under
# the floor and the HEAT 9-12 edit's own counts written in the subtitle.
panel_hd_window_upstream <- function(features, direction, window,
                                     min_window_events = 5, heat_9_12_edit = "G915R") {
  data <- window_direction_shares(features, direction, min_window_events)
  tested <- !data$consequence %in% c("nonsense", "synonymous")
  left_out <- sort(data$edit[tested & is.na(data$window_upstream_share)])
  named <- data[data$edit == heat_9_12_edit, ]
  note <- paste(c(
    if (nrow(named) && !is.na(named$window_events))
      sprintf("%s (HEAT 9-12) %d up, %d down", heat_9_12_edit,
              named$window_upstream, named$window_downstream),
    if (length(left_out))
      sprintf("under %d window events, left out: %s", min_window_events,
              paste(left_out, collapse = ", "))), collapse = "; ")
  hd_group_panel(data, "window_upstream_share", window,
                 "window A3SS calls gaining\nthe upstream acceptor (%)",
                 note = if (nzchar(note)) note else NULL)
}

# A symmetric edit by edit matrix from a pair table, diagonal 1.
pair_matrix <- function(edit_a, edit_b, value, edits) {
  matrix <- diag(1, length(edits), length(edits))
  dimnames(matrix) <- list(edits, edits)
  keep <- edit_a %in% edits & edit_b %in% edits
  matrix[cbind(edit_a[keep], edit_b[keep])] <- value[keep]
  matrix[cbind(edit_b[keep], edit_a[keep])] <- value[keep]
  matrix
}

# Jaccard of the called splicing events, pooled over classes (event == "all").
splicing_jaccard_matrix <- function(sharing, edits) {
  pairs <- sharing[sharing$event == "all", ]
  pair_matrix(pairs$edit_a, pairs$edit_b, pairs$jaccard, edits)
}

# Jaccard of the DE genes of two edits, NA when neither calls any.
de_jaccard_matrix <- function(dge, edits, fdr = 0.05) {
  called <- dge[dge$FDR <= fdr & dge$condition_id %in% edits, ]
  sets <- split(called$gene_id, factor(called$condition_id, levels = edits))
  matrix <- diag(1, length(edits), length(edits))
  dimnames(matrix) <- list(edits, edits)
  for (a in edits) for (b in edits) {
    either <- union(sets[[a]], sets[[b]])
    matrix[a, b] <- if (length(either)) length(intersect(sets[[a]], sets[[b]])) /
      length(either) else NA_real_
  }
  matrix
}

# Do two edits that call the same splicing events also call the same DE genes?
# Both from the bulk run. A Mantel test, because pairs that share an edit are
# not independent draws.
panel_splicing_expression_similarity <- function(sharing, dge, edits, fdr = 0.05,
                                                  n_permutations = 10000) {
  splicing <- splicing_jaccard_matrix(sharing, edits)
  expression <- de_jaccard_matrix(dge, edits, fdr)
  test <- mantel_spearman(edits, splicing, expression, draws = n_permutations)
  pairs <- t(combn(edits, 2))
  data <- data.frame(edit_a = pairs[, 1], edit_b = pairs[, 2],
                     splicing_jaccard = splicing[pairs], de_jaccard = expression[pairs])
  subtitle <- wrapped_subtitle("Mantel test, n = %d edits, %d pairs, rho = %s, %s",
                               length(edits), test$n_pairs, format_rho(test$rho),
                               p_label(test$p_value))
  ggplot(data, aes(splicing_jaccard, de_jaccard)) +
    geom_point(size = 1.3, colour = "grey20") +
    labs(x = "splicing events shared\n(Jaccard, called events)",
         y = "DE genes shared\n(Jaccard, DE genes)", subtitle = subtitle) +
    fig4_theme + square
}

# Among the HEAT 4-8 missense edits, splicing events called against the
# distance to the pre-mRNA (ADR 0029). The low-editing edits are marked by
# shape and the edits at the start of the second helix of HEAT 5, 6 and 7 by
# colour, since both were named when the question was asked.
panel_hd_structure_severity <- function(features, window, low_editing_pct = 15,
                                        helix_start = c("W658C", "K700E", "K741E"),
                                        n_permutations = 10000) {
  data <- features[features$consequence == "missense" &
                     hd_group(features$residue, window) == "HEAT 4-8" &
                     !is.na(features$structure_pre_mrna_a), ]
  data$low_editing <- data$editing_gdna_pct < low_editing_pct
  data$helix_start <- ifelse(data$edit %in% helix_start,
                             "second helix start, HEAT 5 to 7", "other HEAT 4-8")
  x <- data$structure_pre_mrna_a
  y <- data$events_total
  z <- data$editing_gdna_pct
  subtitle <- wrapped_subtitle(
    "rho = %s, %s with gDNA editing held fixed (permutation %s), n = %d. Triangles: gDNA editing under %d%%",
    format_rho(spearman_or_na(x, y)), format_rho(partial_spearman(x, y, z)),
    p_label(partial_spearman_permutation_p(x, y, z, draws = n_permutations)),
    nrow(data), low_editing_pct)
  ggplot(data, aes(structure_pre_mrna_a, events_total)) +
    geom_point(aes(shape = low_editing, colour = helix_start), size = 1.6) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             min.segment.length = 0, segment.size = 0.2,
                             segment.colour = "grey60", max.overlaps = Inf, seed = 1) +
    scale_y_continuous(trans = pseudo_log, breaks = count_breaks) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), guide = "none") +
    scale_colour_manual(values = c(`second helix start, HEAT 5 to 7` = "#b8336a",
                                   `other HEAT 4-8` = "grey30"), guide = "none") +
    labs(x = "distance to the pre-mRNA\n(nearest heavy atom, A)",
         y = "splicing events called\n(count, pseudo-log)", subtitle = subtitle) +
    fig4_theme + square
}

# Splicing events called against DE genes called, and against the fitness
# score, each with the raw Spearman and the partial Spearman that holds gDNA
# editing efficiency fixed, so the agreement is not just two readouts both
# tracking how well an edit took. The category legend sits on the fitness
# panel only, for the figure to collect under the grid.
panel_severity_agreement <- function(features, n_permutations = 10000) {
  data <- features[features$consequence != "synonymous", ]
  severity_subtitle <- function(response) {
    x <- data$events_total
    y <- data[[response]]
    z <- data$editing_gdna_pct
    wrapped_subtitle("rho = %s, %s with gDNA editing held fixed (permutation %s), n = %d",
                     format_rho(spearman_or_na(x, y)), format_rho(partial_spearman(x, y, z)),
                     p_label(partial_spearman_permutation_p(x, y, z, draws = n_permutations)),
                     sum(stats::complete.cases(x, y, z)))
  }
  events_axis <- scale_x_continuous(trans = pseudo_log, breaks = count_breaks)
  events_label <- "splicing events called\n(count, pseudo-log)"

  de_panel <- ggplot(data, aes(events_total, de_total)) +
    geom_point(aes(colour = category), size = 1.4) +
    events_axis +
    scale_y_continuous(trans = pseudo_log, breaks = count_breaks) +
    scale_colour_manual(values = category_colours, guide = "none") +
    labs(x = events_label, y = "DE genes called\n(count, pseudo-log)",
         subtitle = severity_subtitle("de_total")) +
    fig4_theme + square

  fitness_panel <- ggplot(data, aes(events_total, fitness_score_d19)) +
    geom_point(aes(colour = category), size = 1.4) +
    events_axis +
    scale_colour_manual(values = category_colours, name = "category",
                        guide = guide_legend(nrow = 1, override.aes = list(size = 2.2))) +
    labs(x = events_label,
         y = "fitness score, day 19\n(fraction of the stop codon drop)",
         subtitle = severity_subtitle("fitness_score_d19")) +
    fig4_theme + square

  list(de = de_panel, fitness = fitness_panel)
}
