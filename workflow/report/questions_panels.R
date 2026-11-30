# Square print panels and expression-aware tests for the questions of
# 2026-09-11 in questions.Rmd. Needs theme.R, correlations.R, dplyr, tidyr,
# ggplot2 and Matrix.

question_theme <- custom_theme +
  theme(text = element_text(size = minor_pt, family = font),
        axis.title = element_text(size = major_pt),
        plot.title = element_text(size = major_pt, hjust = 0),
        plot.subtitle = element_text(size = minor_pt, hjust = 0, colour = "grey25"),
        plot.title.position = "plot",
        legend.position = "bottom",
        legend.title = element_text(size = minor_pt),
        legend.text = element_text(size = minor_pt),
        legend.key.size = unit(0.5, "lines"),
        legend.margin = margin(0, 0, 0, 0),
        axis.line = element_line(linewidth = 0.25),
        axis.ticks = element_line(linewidth = 0.25),
        axis.ticks.length = unit(1.5, "pt"),
        plot.margin = margin(4, 8, 4, 4),
        aspect.ratio = 1)

# Wrapped to a panel about 60 mm wide, never breaking inside "rho = 0.36".
stat_subtitle <- function(...) {
  glued <- gsub(" ([=<]) ", "\x1f\\1\x1f", sprintf(...))
  gsub("\x1f", " ", paste(strwrap(glued, width = 44), collapse = "\n"))
}

format_p_value <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  sprintf("p = %.3f", p)
}

format_rho_value <- function(rho) if (is.na(rho)) "NA" else sprintf("%.2f", rho)

point_labels <- function(data, mapping) {
  ggrepel::geom_text_repel(data = data, mapping = mapping, size = minor_mm, family = font,
                           min.segment.length = 0, segment.size = 0.2,
                           segment.colour = "grey60", box.padding = 0.4,
                           point.padding = 0.25, force = 3, max.overlaps = Inf, seed = 1)
}

count_axis <- function(axis = c("x", "y")) {
  axis <- match.arg(axis)
  scale <- if (axis == "x") scale_x_continuous else scale_y_continuous
  scale(trans = scales::pseudo_log_trans(sigma = 1, base = 10),
        breaks = c(0, 10, 100, 1000, 10000), labels = scales::label_comma())
}

# Mixscape

panel_ko_editing <- function(ko_editing) {
  rho <- spearman_or_na(ko_editing$editing, ko_editing$ko_percent)
  ggplot(ko_editing, aes(editing, ko_percent)) +
    annotate("polygon", x = c(0, 100, 0), y = c(0, 100, 100), fill = "grey93") +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.25,
                colour = "grey50") +
    annotate("text", x = 4, y = 96, label = "more KO than edited cells", hjust = 0,
             vjust = 1, size = minor_mm, family = font, colour = "grey40") +
    geom_point(size = 1.2) +
    point_labels(ko_editing, aes(label = variant)) +
    scale_x_continuous(limits = c(0, 100), expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(0, 100), expand = expansion(mult = 0.02)) +
    labs(title = "KO fraction and editing",
         subtitle = stat_subtitle("Spearman rho = %s, n = %d", format_rho_value(rho),
                                  nrow(ko_editing)),
         x = "gDNA editing (%)", y = "cells labelled KO (%)") +
    question_theme
}

panel_threshold_shift <- function(settings_calls, from = "lab", to = "relaxed",
                                  label_shift = 10) {
  thresholds <- settings_calls %>%
    filter(setting %in% c(from, to)) %>%
    distinct(setting, min_de_genes, logfc_threshold)
  describe <- function(name) {
    row <- thresholds[thresholds$setting == name, ]
    sprintf("%s %d genes, logFC %s", name, as.integer(row$min_de_genes), row$logfc_threshold)
  }
  wide <- settings_calls %>%
    filter(setting %in% c(from, to)) %>%
    transmute(perturbation, setting, ko_percent = 100 * ko_fraction) %>%
    pivot_wider(names_from = setting, values_from = ko_percent) %>%
    filter(.data[[from]] > 0 | .data[[to]] > 0)
  moved <- wide %>% filter(abs(.data[[to]] - .data[[from]]) >= label_shift)
  limit <- max(c(wide[[from]], wide[[to]], 1), na.rm = TRUE)
  ggplot(wide, aes(.data[[from]], .data[[to]])) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.25,
                colour = "grey50") +
    geom_point(size = 1.2) +
    point_labels(moved, aes(label = perturbation)) +
    scale_x_continuous(limits = c(0, limit)) +
    scale_y_continuous(limits = c(0, limit)) +
    labs(title = "Threshold relaxation",
         subtitle = stat_subtitle("%s; %s; %d variants with KO cells, labelled if moved %d points",
                                  describe(from), describe(to), nrow(wide), label_shift),
         x = sprintf("cells labelled KO, %s (%%)", from),
         y = sprintf("cells labelled KO, %s (%%)", to)) +
    question_theme
}

effect_labels <- c(
  pertperm_z = "pertperm distance (z)",
  pertperm_z_per_edited = "pertperm distance per edited fraction (z)",
  screen_de_genes = "screen DE genes (count)",
  screen_de_per_edited = "screen DE genes per edited fraction (count)")

panel_effect_editing <- function(effects, measure) {
  data <- effects[!is.na(effects[[measure]]) & !is.na(effects$editing), ]
  if (nrow(data) < 3) return(NULL)
  rho <- spearman_or_na(data$editing, data[[measure]])
  counts <- grepl("screen_de", measure)
  ggplot(data, aes(editing, .data[[measure]])) +
    geom_point(size = 1.2) +
    point_labels(data, aes(label = variant)) +
    (if (counts) count_axis("y") else NULL) +
    labs(title = sub(" \\(.*$", "", effect_labels[[measure]]),
         subtitle = stat_subtitle("against editing, Spearman rho = %s, n = %d",
                                  format_rho_value(rho), nrow(data)),
         x = "gDNA editing (%)", y = effect_labels[[measure]]) +
    question_theme
}

panel_effect_bulk <- function(effects, features, measure, bulk = "de_total") {
  if (is.null(features)) return(NULL)
  bulk_labels <- c(de_total = "bulk DE genes (count)",
                   events_total = "bulk splicing events (count)")
  data <- effects %>%
    inner_join(select(features, variant = edit, all_of(bulk)), by = "variant") %>%
    filter(!is.na(.data[[measure]]), !is.na(.data[[bulk]]))
  if (nrow(data) < 3) return(NULL)
  rho <- spearman_or_na(data[[bulk]], data[[measure]])
  ggplot(data, aes(.data[[bulk]], .data[[measure]])) +
    geom_point(size = 1.2) +
    point_labels(data, aes(label = variant)) +
    count_axis("x") +
    (if (grepl("screen_de", measure)) count_axis("y") else NULL) +
    labs(title = sprintf("%s and bulk", sub(" \\(.*$", "", effect_labels[[measure]])),
         subtitle = stat_subtitle("Spearman rho = %s, n = %d", format_rho_value(rho),
                                  nrow(data)),
         x = bulk_labels[[bulk]], y = effect_labels[[measure]]) +
    question_theme
}

# Splicing class share and direction

panel_share_groups <- function(missense, p_value) {
  data <- missense %>% mutate(share = 100 * a3ss_share)
  ggplot(data, aes(group, share)) +
    geom_boxplot(outlier.shape = NA, width = 0.45, colour = "grey50", linewidth = 0.25) +
    geom_point(size = 1.2) +
    point_labels(data, aes(label = display_edit(edit))) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(title = "A3SS share by region",
         subtitle = stat_subtitle("Wilcoxon %s, n = %d and %d", format_p_value(p_value),
                                  sum(data$group == "HEAT 4-7"),
                                  sum(data$group != "HEAT 4-7")),
         x = NULL, y = "A3SS share of called events (%)") +
    question_theme
}

panel_window_direction <- function(missense, heat_window, min_events) {
  data <- missense %>%
    filter(window_total > 0) %>%
    mutate(share = 100 * window_upstream_share,
           enough = window_total >= min_events)
  ggplot(data, aes(residue, share)) +
    annotate("rect", xmin = heat_window[1], xmax = heat_window[2], ymin = -Inf,
             ymax = Inf, fill = "grey93") +
    annotate("text", x = mean(heat_window), y = 40, label = "HEAT 4-7",
             size = minor_mm, family = font, colour = "grey40") +
    geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.25, colour = "grey50") +
    geom_point(aes(size = window_total, shape = enough)) +
    point_labels(data, aes(label = display_edit(edit))) +
    scale_size_area(max_size = 3, name = "window events (count)") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                       labels = c(`TRUE` = sprintf("%d or more", min_events),
                                  `FALSE` = sprintf("under %d", min_events)),
                       name = NULL) +
    scale_y_continuous(limits = c(0, 106), breaks = seq(0, 100, 25)) +
    labs(title = "Upstream acceptor gain",
         subtitle = "A3SS gains 10 to 30 nt from the lost acceptor",
         x = "SF3B1 residue", y = "window gains upstream (%)") +
    question_theme +
    theme(legend.box = "vertical")
}

# Similarity and severity

panel_pair_similarity <- function(x, y, labels, title, x_label, y_label, mantel) {
  upper <- upper.tri(x[labels, labels])
  data <- tibble(x = x[labels, labels][upper], y = y[labels, labels][upper])
  ggplot(data, aes(x, y)) +
    geom_point(size = 1, alpha = 0.8) +
    labs(title = title,
         subtitle = stat_subtitle("Mantel rho = %s, %s; %d pairs",
                                  format_rho_value(mantel$rho), format_p_value(mantel$p_value),
                                  mantel$n_pairs),
         x = x_label, y = y_label) +
    question_theme
}

panel_distance_events <- function(heat_edits, helix_start, low_editing, partial) {
  data <- heat_edits %>%
    mutate(position = ifelse(edit %in% helix_start, "second helix start", "other"),
           editing_class = ifelse(edit %in% low_editing, "low editing", "editing above"))
  ggplot(data, aes(structure_pre_mrna_a, events_total)) +
    geom_point(aes(colour = position, shape = editing_class), size = 1.6) +
    point_labels(data, aes(label = display_edit(edit))) +
    count_axis("y") +
    scale_colour_manual(values = c(`second helix start` = "#7B3294", other = "grey35"),
                        name = NULL) +
    scale_shape_manual(values = c(`editing above` = 16, `low editing` = 1), name = NULL) +
    labs(title = "Distance to the pre-mRNA",
         subtitle = stat_subtitle("HEAT 4-7 edits, partial rho = %s with editing fixed, %s, n = %d",
                                  format_rho_value(partial$partial_rho),
                                  format_p_value(partial$permutation_p), partial$n),
         x = "nearest pre-mRNA atom (A)", y = "splicing events (count)") +
    question_theme +
    theme(legend.box = "vertical")
}

panel_counts <- function(edits, partial) {
  ggplot(edits, aes(events_total, de_total)) +
    geom_point(size = 1.2) +
    point_labels(edits, aes(label = display_edit(edit))) +
    count_axis("x") +
    count_axis("y") +
    labs(title = "Splicing events and DE genes",
         subtitle = stat_subtitle("partial rho = %s with editing fixed, %s, n = %d",
                                  format_rho_value(partial$partial_rho),
                                  format_p_value(partial$permutation_p), partial$n),
         x = "splicing events (count)", y = "DE genes (count)") +
    question_theme
}

panel_class_fitness <- function(by_class) {
  names <- c(events_se = "SE", events_a5ss = "A5SS", events_a3ss = "A3SS",
             events_mxe = "MXE", events_ri = "RI", cryptic_window_upstream = "window A3SS")
  data <- by_class %>%
    mutate(class = factor(names[comparison], levels = names),
           label = ifelse(holm_p < 0.001, "< 0.001", sprintf("%.3f", holm_p)))
  ggplot(data, aes(class, partial_rho)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_point(size = 1.4) +
    geom_text(aes(label = label), vjust = -1, size = minor_mm, family = font) +
    scale_y_continuous(limits = c(-1, 1.1), breaks = seq(-1, 1, 0.5)) +
    labs(title = "Splicing class and fitness",
         subtitle = "partial rho with editing fixed; labels, Holm p",
         x = NULL, y = "partial Spearman rho") +
    question_theme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Expression-matched comparisons; splicing and DE calls both rise with expression.

# One row per edit and gene: logCPM, DE call, spliced call, and the expression
# decile within that edit's tested genes.
expression_gene_table <- function(dge_edits, spliced_genes, fdr, bins = 10) {
  dge_edits %>%
    group_by(condition_id, gene_name) %>%
    summarise(log_cpm = max(logCPM), de = any(FDR < fdr), .groups = "drop") %>%
    left_join(spliced_genes %>% transmute(condition_id, gene_name = gene, spliced = TRUE),
              by = c("condition_id", "gene_name")) %>%
    mutate(spliced = !is.na(spliced)) %>%
    group_by(condition_id) %>%
    mutate(decile = dplyr::ntile(log_cpm, bins)) %>%
    ungroup()
}

# Spliced genes among DE genes, raw and within expression deciles.
stratified_overlap <- function(gene_table) {
  gene_table %>%
    group_by(condition_id) %>%
    group_modify(function(data, key) {
      raw <- fisher.test(table(factor(data$spliced, c(TRUE, FALSE)),
                               factor(data$de, c(TRUE, FALSE))))
      strata <- table(factor(data$spliced, c(TRUE, FALSE)), factor(data$de, c(TRUE, FALSE)),
                      data$decile)
      matched <- tryCatch(mantelhaen.test(strata), error = function(e) NULL)
      tibble(spliced_genes = sum(data$spliced), de_genes = sum(data$de),
             both = sum(data$spliced & data$de),
             odds_ratio = unname(raw$estimate),
             matched_odds_ratio = if (is.null(matched)) NA_real_ else unname(matched$estimate),
             matched_p = if (is.null(matched)) NA_real_ else matched$p.value)
    }) %>%
    ungroup() %>%
    rename(edit = condition_id)
}

# Spliced genes per gene set against the count expected from the splicing rate
# of each expression decile; Poisson upper tail, BH over the sets.
matched_set_enrichment <- function(universe, gene_sets, min_size = 10, max_size = 500) {
  rate <- ave(as.numeric(universe$spliced), universe$decile)
  index <- lapply(gene_sets, function(genes) {
    found <- match(unique(genes), universe$gene_name)
    found[!is.na(found)]
  })
  size <- lengths(index)
  keep <- size >= min_size & size <= max_size
  membership <- Matrix::sparseMatrix(i = rep(seq_len(sum(keep)), size[keep]),
                                     j = unlist(index[keep]), x = 1,
                                     dims = c(sum(keep), nrow(universe)))
  observed <- as.vector(membership %*% as.numeric(universe$spliced))
  expected <- as.vector(membership %*% rate)
  p <- ppois(observed - 1, expected, lower.tail = FALSE)
  tibble(set = names(gene_sets)[keep], size = size[keep], spliced = observed,
         expected = expected, p = p, fdr = p.adjust(p, "BH"))
}

# Within each expression decile: DE genes against spliced genes across edits
# (Spearman, permutation p), and the odds ratio of spliced among DE genes over
# all edits' genes in that decile.
bucket_agreement <- function(gene_table, draws = 10000) {
  counts <- gene_table %>%
    group_by(decile, condition_id) %>%
    summarise(de = sum(de), spliced = sum(spliced), .groups = "drop")
  pooled <- gene_table %>%
    group_by(decile) %>%
    summarise(median_log_cpm = median(log_cpm),
              odds_ratio = unname(fisher.test(table(factor(spliced, c(TRUE, FALSE)),
                                                    factor(de, c(TRUE, FALSE))))$estimate),
              .groups = "drop")
  counts %>%
    group_by(decile) %>%
    summarise(edits = n(), de_genes = sum(de), spliced_genes = sum(spliced),
              rho = spearman_or_na(de, spliced),
              permutation_p = spearman_permutation_p(de, spliced, draws = draws),
              .groups = "drop") %>%
    left_join(pooled, by = "decile")
}

panel_bucket_agreement <- function(buckets, alpha = 0.05) {
  data <- buckets %>%
    mutate(significant = factor(permutation_p < alpha, c(TRUE, FALSE)))
  ggplot(data, aes(decile, rho)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey50") +
    geom_point(aes(shape = significant), size = 1.6) +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), drop = FALSE,
                       labels = c(`TRUE` = sprintf("p < %s", alpha),
                                  `FALSE` = sprintf("p >= %s", alpha)),
                       name = "permutation") +
    scale_x_continuous(breaks = seq_len(max(data$decile))) +
    scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
    labs(title = "Agreement by expression level",
         subtitle = "DE against spliced genes across edits, per decile",
         x = "expression decile (1 lowest logCPM)", y = "Spearman rho") +
    question_theme
}

# For every edit pair: log2 of (shared genes + 1) over (expected shared + 1),
# the expectation summed over expression deciles of a common universe.
matched_pair_enrichment <- function(calls, decile) {
  edits <- colnames(calls)
  out <- matrix(0, length(edits), length(edits), dimnames = list(edits, edits))
  bin_rates <- apply(calls, 2, function(column) tapply(column, decile, mean))
  bin_sizes <- as.vector(table(decile))
  for (a in seq_along(edits)) {
    for (b in seq_along(edits)) {
      if (a >= b) next
      observed <- sum(calls[, a] & calls[, b])
      expected <- sum(bin_sizes * bin_rates[, a] * bin_rates[, b])
      out[a, b] <- out[b, a] <- log2((observed + 1) / (expected + 1))
    }
  }
  out
}

# Questions of 2026-10-14. Silhouette of the observed profiles with the band
# obtained from cells reassigned between variants.
panel_silhouette_null <- function(silhouette) {
  ggplot(silhouette, aes(k, observed)) +
    geom_ribbon(aes(ymin = null_q05, ymax = null_q95), fill = "grey85") +
    geom_line(aes(y = null_median), colour = "grey55", linewidth = 0.3, linetype = "22") +
    geom_line(linewidth = 0.4) +
    geom_point(size = 0.8) +
    facet_wrap(~ set, nrow = 1) +
    scale_x_continuous(breaks = scales::breaks_width(2)) +
    labs(x = "groups asked for (count)", y = "mean silhouette\n(0 to 1)",
         subtitle = stat_subtitle(paste("Grey band: 5th to 95th percentile over reassigned",
                                        "cells, which hold no difference between variants.",
                                        "Dashed: its median. A line above the band shows",
                                        "that the variants differ, and gives no number of",
                                        "groups."))) +
    question_theme + theme(aspect.ratio = NULL)
}

# Fraction of members retained by each cluster when cells are resampled within
# variant, with the same fraction for clusters of reassigned cells.
panel_bootstrap_jaccard <- function(bootstrap) {
  ggplot(bootstrap, aes(factor(k), mean_jaccard, colour = data)) +
    geom_hline(yintercept = 0.6, colour = "grey70", linewidth = 0.25, linetype = "22") +
    geom_point(aes(size = size), position = position_dodge(width = 0.5), alpha = 0.8) +
    facet_wrap(~ set, nrow = 1) +
    scale_colour_manual(values = c(observed = "#1b3b6f", null = "grey60")) +
    scale_size_area(max_size = 2.4) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "groups asked for (count)", y = "members kept\n(Jaccard, 0 to 1)",
         colour = NULL, size = "group size (variants)",
         subtitle = stat_subtitle("Dashed: 0.6, the conventional threshold for a stable cluster.")) +
    question_theme + theme(aspect.ratio = NULL)
}

# One point per edit pair: similarity in one readout against similarity in
# another, with the Mantel rho and its p in the subtitle.
panel_similarity_pairs <- function(distances, labels, pairs, mantel, like_k700e,
                                   labelled = 3) {
  # One point per pair of edits, in the order upper_values returns them.
  position <- which(upper.tri(matrix(0, length(labels), length(labels))), arr.ind = TRUE)
  first <- labels[position[, 1]]
  second <- labels[position[, 2]]
  class_of <- function(edit) ifelse(grepl("ter$", edit), "truncating",
                                    ifelse(edit %in% like_k700e, "K700E like", "other"))
  pair_class <- ifelse(class_of(first) == "K700E like" & class_of(second) == "K700E like",
                       "both K700E like",
                       ifelse(class_of(first) == "truncating" | class_of(second) == "truncating",
                              "one truncating", "other pairs"))
  similarity <- function(name) 1 - upper_values(distances[[name]], labels)
  data <- bind_rows(lapply(pairs, function(pair) {
    row <- mantel[mantel$x == pair[1] & mantel$y == pair[2], ]
    tibble(panel = sprintf("%s vs %s\nrho = %s, %s", pair[1], pair[2],
                           format_rho_value(row$rho[1]), format_p_value(row$p[1])),
           edits = paste(first, second, sep = " and "), pair_class = pair_class,
           x = similarity(pair[1]), y = similarity(pair[2]))
  }))
  data$pair_class <- factor(data$pair_class,
                            levels = c("both K700E like", "one truncating", "other pairs"))
  # The pairs alike in both readouts, and the two that disagree most.
  named <- data %>% group_by(panel) %>%
    filter(rank(-(x + y)) <= labelled | rank(-abs(x - y)) <= 2) %>% ungroup()
  ggplot(data, aes(x, y)) +
    geom_point(aes(colour = pair_class), size = 1) +
    point_labels(named, aes(label = edits)) +
    facet_wrap(~ panel, scales = "free", ncol = 2) +
    # The same hues as the category colours of figure 4, which separate in print
    # and in greyscale.
    scale_colour_manual(values = c(`both K700E like` = "#2f6fc0",
                                   `one truncating` = "#b8336a",
                                   `other pairs` = "grey75")) +
    labs(x = "correlation of the two profiles in the first readout",
         y = "correlation of the two profiles in the second readout",
         colour = NULL,
         subtitle = stat_subtitle(paste("One point per pair of edits,", nrow(position),
                                        "pairs over", length(labels), "edits. The three",
                                        "pairs alike in both readouts and the two that",
                                        "disagree most are named."))) +
    question_theme
}



# A worked example of the sequential rule over tree forks, with made up p
# values: the fork dividing the whole set is not called, so the called fork
# below it divides a side that was not itself shown to stand apart.
panel_sequential_example <- function() {
  nodes <- dplyr::tibble(
    x = c(1.5, 3.5, 5.5, 7.5, 2.5, 6.5, 4.5),
    y = c(1, 1, 1, 1, 2, 2, 3),
    left_x = c(1, 3, 5, 7, 1.5, 5.5, 2.5),
    left_y = c(0, 0, 0, 0, 1, 1, 2),
    right_x = c(2, 4, 6, 8, 3.5, 7.5, 6.5),
    right_y = c(0, 0, 0, 0, 1, 1, 2),
    status = c(rep("not called", 4), "called", "not called", "not called"))
  links <- dplyr::bind_rows(
    dplyr::tibble(x = nodes$left_x, xend = nodes$left_x, y = nodes$left_y,
                  yend = nodes$y, status = nodes$status),
    dplyr::tibble(x = nodes$right_x, xend = nodes$right_x, y = nodes$right_y,
                  yend = nodes$y, status = nodes$status),
    dplyr::tibble(x = nodes$left_x, xend = nodes$right_x, y = nodes$y,
                  yend = nodes$y, status = nodes$status))
  leaves <- dplyr::tibble(label = LETTERS[1:8], x = 1:8)
  marks <- dplyr::tibble(
    x = c(4.5, 2.5), y = c(3, 2),
    label = c("fork 1, p = 0.21, not called", "fork 2, p = 0.004, called"),
    status = c("not called", "called"))
  ggplot(links) +
    geom_segment(aes(x = x, xend = xend, y = y, yend = yend, colour = status),
                 linewidth = 0.4) +
    geom_point(data = marks, aes(x, y, colour = status), size = 1.4) +
    geom_text(data = marks, aes(x, y + 0.22, label = label, colour = status),
              size = 2.2, hjust = c(0.5, 0.1), family = font, show.legend = FALSE) +
    geom_text(data = leaves, aes(x, -0.25, label = label), size = 2.4, family = font) +
    scale_colour_manual(values = c(called = "grey10", `not called` = "grey65")) +
    scale_y_continuous(limits = c(-0.45, 3.5), expand = expansion(0, 0)) +
    scale_x_continuous(limits = c(0.5, 8.9), expand = expansion(0, 0)) +
    labs(x = NULL, y = NULL, colour = NULL,
         subtitle = stat_subtitle(paste("Eight variants, A to H, with made up p",
                                        "values. The height of a fork is the distance",
                                        "at which the two sides join.")))+
    question_theme +
    theme(aspect.ratio = NULL, axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text = element_blank(), panel.grid = element_blank())
}

# The variant profiles on their first four principal components, every pair in
# its own panel with its own axis titles, one column per set. Assembled with
# patchwork because a facet gives one pair of axis titles for the whole figure.
panel_profile_axes <- function(profile_matrix, sets, components = 4, labelled = 4,
                               spread = 3, pairs_with = NULL) {
  pairs <- utils::combn(seq_len(components), 2, simplify = FALSE)
  # pairs_with keeps only the pairs holding that component, which is enough to
  # show whether the points form separate clouds.
  if (!is.null(pairs_with)) pairs <- Filter(function(p) pairs_with %in% p, pairs)
  fits <- lapply(sets, function(set_name) {
    values <- profile_matrix(set_name)
    fitted <- prcomp(values, center = TRUE)
    list(scores = fitted$x, variant = rownames(values),
         fraction = fitted$sdev ^ 2 / sum(fitted$sdev ^ 2),
         distance = sqrt(rowSums(values ^ 2)))
  })
  names(fits) <- sets
  limits <- range(unlist(lapply(fits, `[[`, "distance")))

  far <- function(values) {
    deviation <- stats::mad(values)
    if (deviation == 0) return(rep(0, length(values)))
    abs(values - stats::median(values)) / deviation
  }
  one_panel <- function(set_name, pair, top_row) {
    fit <- fits[[set_name]]
    data <- dplyr::tibble(variant = fit$variant, x = fit$scores[, pair[1]],
                          y = fit$scores[, pair[2]], distance = fit$distance)
    named <- data %>% dplyr::mutate(reach = pmax(far(x), far(y))) %>%
      dplyr::filter(reach > spread) %>% dplyr::slice_max(reach, n = labelled)
    ggplot(data, aes(x, y)) +
      geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.25) +
      geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.25) +
      geom_point(aes(colour = distance), size = 0.7) +
      point_labels(named, aes(label = variant)) +
      scale_colour_gradient(low = "grey75", high = "grey10", limits = limits) +
      labs(x = sprintf("PC%d (%.0f%% of the variation)", pair[1],
                       100 * fit$fraction[pair[1]]),
           y = sprintf("PC%d (%.0f%%)", pair[2], 100 * fit$fraction[pair[2]]),
           colour = "distance from the control level",
           title = if (top_row) set_name else NULL) +
      question_theme +
      theme(aspect.ratio = 1, plot.title = element_text(size = minor_pt),
            axis.title = element_text(size = minor_pt),
            panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.3),
            axis.line = element_blank(), plot.margin = margin(5, 9, 5, 5))
  }
  panels <- unlist(lapply(seq_along(pairs), function(i) {
    lapply(sets, function(set_name) list(one_panel(set_name, pairs[[i]], i == 1)))
  }), recursive = FALSE)
  patchwork::wrap_plots(lapply(panels, `[[`, 1), ncol = length(sets)) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.key.width = unit(1.2, "lines"))
}

# Every variant as one point on the first component, in rows by class, so the
# empty interval before the truncating variants and the interleaving of the
# other classes are visible without reading a number.
panel_profile_order <- function(profile_matrix, sets, like_k700e, labelled = 3) {
  points <- dplyr::bind_rows(lapply(sets, function(set_name) {
    values <- profile_matrix(set_name)
    variant <- sub("\\|d[0-9]+$", "", rownames(values))
    position <- prcomp(values, center = TRUE)$x[, 1]
    truncating <- grepl("ter$", variant)
    flip <- if (any(truncating)) mean(position[truncating]) < mean(position) else
      mean(position[variant %in% like_k700e]) > mean(position)
    if (flip) position <- -position
    dplyr::tibble(set = set_name, label = rownames(values), variant = variant,
                  position = position,
                  class = ifelse(truncating, "truncating",
                                 ifelse(variant %in% like_k700e, "K700E like", "other")))
  }))
  points$set <- factor(points$set, levels = sets)
  points$class <- factor(points$class, levels = c("truncating", "other", "K700E like"))
  named <- points %>% dplyr::group_by(set, class) %>%
    dplyr::slice_max(abs(position), n = labelled) %>% dplyr::ungroup()
  ggplot(points, aes(position, class, colour = class)) +
    geom_point(size = 1.1, alpha = 0.85) +
    point_labels(named, aes(label = label)) +
    facet_wrap(~ set, ncol = 1, scales = "free_x") +
    scale_colour_manual(values = c(truncating = "grey10", other = "grey60",
                                   `K700E like` = "grey35"), guide = "none") +
    labs(x = "position on the first component (profile units)", y = NULL,
         subtitle = stat_subtitle(paste("One point per variant, or per variant and day on",
                                        "betas_gated. The sign is set so that the",
                                        "truncating variants have the highest values. The",
                                        "three extremes of each row are named.")))+
    question_theme + theme(aspect.ratio = NULL, panel.grid.major.y = element_line(
      colour = "grey92", linewidth = 0.25))
}

# Mean program usage of a named class against the other variants, one point per
# program, filled where the difference passes BH.
panel_class_programs <- function(class_programs) {
  data <- class_programs %>%
    dplyr::mutate(called = ifelse(bh < 0.05, "BH below 0.05", "not called"),
                  program = factor(program, levels = sort(unique(program),
                                                          decreasing = TRUE)))
  ggplot(data, aes(difference, program, colour = called)) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.25) +
    geom_point(size = 1.1) +
    facet_grid(class ~ set, scales = "free_x") +
    scale_colour_manual(values = c(`BH below 0.05` = "grey10", `not called` = "grey70")) +
    labs(x = "mean usage of the class minus the other variants (centred log ratio)",
         y = NULL, colour = NULL) +
    question_theme +
    theme(aspect.ratio = NULL, strip.text.y = element_text(angle = 0),
          panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.3),
          axis.line = element_blank())
}
