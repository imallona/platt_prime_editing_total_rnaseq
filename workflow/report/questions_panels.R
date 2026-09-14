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
    point_labels(data, aes(label = edit)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(title = "A3SS share by region",
         subtitle = stat_subtitle("Wilcoxon %s, n = %d and %d", format_p_value(p_value),
                                  sum(data$group == "HEAT 4-8"),
                                  sum(data$group != "HEAT 4-8")),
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
    annotate("text", x = mean(heat_window), y = 40, label = "HEAT 4-8",
             size = minor_mm, family = font, colour = "grey40") +
    geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.25, colour = "grey50") +
    geom_point(aes(size = window_total, shape = enough)) +
    point_labels(data, aes(label = edit)) +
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
    point_labels(data, aes(label = edit)) +
    count_axis("y") +
    scale_colour_manual(values = c(`second helix start` = "#7B3294", other = "grey35"),
                        name = NULL) +
    scale_shape_manual(values = c(`editing above` = 16, `low editing` = 1), name = NULL) +
    labs(title = "Distance to the pre-mRNA",
         subtitle = stat_subtitle("HEAT 4-8 edits, partial rho = %s with editing fixed, %s, n = %d",
                                  format_rho_value(partial$partial_rho),
                                  format_p_value(partial$permutation_p), partial$n),
         x = "nearest pre-mRNA atom (A)", y = "splicing events (count)") +
    question_theme +
    theme(legend.box = "vertical")
}

panel_counts <- function(edits, partial) {
  ggplot(edits, aes(events_total, de_total)) +
    geom_point(size = 1.2) +
    point_labels(edits, aes(label = edit)) +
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
    summarise(log_cpm = max(logCPM), de = any(FDR <= fdr), .groups = "drop") %>%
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
