# Mixscape challenge tables and panels for questions.Rmd (ADR 0037). Each takes
# data frames, NULL where a table is absent, and returns a tibble or a ggplot.
# Needs dplyr, tidyr and ggplot2 loaded.

# The screen writes a stop as "*", the bulk tables as "ter".
bulk_variant_name <- function(variant) sub("\\*$", "ter", variant)

challenge_placeholder <- function(message) {
  ggplot() +
    annotate("text", x = 0, y = 0, label = message, size = 3.5) +
    theme_void()
}

challenge_spearman <- function(x, y) {
  ok <- stats::complete.cases(x, y)
  rho <- if (sum(ok) >= 4) suppressWarnings(cor(x[ok], y[ok], method = "spearman")) else NA_real_
  tibble::tibble(n = sum(ok), rho = rho)
}

# Share of relabelled control cells called KO, per setting and fake size.
null_false_call_rate <- function(null_calls) {
  if (is.null(null_calls)) return(NULL)
  null_calls %>%
    group_by(setting, fake_size) %>%
    summarise(replicates = n(), fake_cells = median(n_fake),
              ko_percent_mean = 100 * mean(ko_fraction, na.rm = TRUE),
              ko_percent_max = 100 * max(ko_fraction, na.rm = TRUE),
              .groups = "drop")
}

panel_null_false_calls <- function(null_calls) {
  if (is.null(null_calls)) return(challenge_placeholder("mixscape challenge not run"))
  ggplot(null_calls, aes(setting, 100 * ko_fraction, colour = fake_size)) +
    geom_point(position = position_dodge(width = 0.5), size = 2) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(x = "mixscape setting", colour = "relabelled cells",
         y = "relabelled control cells called KO (%)")
}

# Editing and the stored KO percent per variant at one day, bulk naming.
editing_at_day <- function(mixscape_summary, day) {
  day_number <- as.numeric(sub("^d", "", day))
  mixscape_summary %>%
    filter(day == day_number) %>%
    transmute(variant = bulk_variant_name(variant), editing,
              lab_ko_percent = mixscape_percent)
}

settings_against_editing <- function(settings_calls, editing) {
  if (is.null(settings_calls)) return(NULL)
  settings_calls %>%
    mutate(variant = bulk_variant_name(perturbation)) %>%
    inner_join(editing, by = "variant") %>%
    group_by(setting) %>%
    summarise(challenge_spearman(editing, 100 * ko_fraction), .groups = "drop")
}

panel_settings_against_editing <- function(settings_calls, editing) {
  if (is.null(settings_calls)) return(challenge_placeholder("mixscape challenge not run"))
  data <- settings_calls %>%
    mutate(variant = bulk_variant_name(perturbation)) %>%
    inner_join(editing, by = "variant")
  labels <- settings_against_editing(settings_calls, editing) %>%
    mutate(label = sprintf("%s, rho = %.2f, n = %d", setting, rho, n))
  data$setting <- factor(data$setting, labels$setting, labels$label)
  ggplot(data, aes(editing, 100 * ko_fraction)) +
    geom_point(size = 1.8) +
    geom_text(aes(label = variant), size = 2.4, vjust = -0.8, check_overlap = TRUE) +
    facet_wrap(~ setting) +
    labs(x = "edited alleles in gDNA (%)", y = "cells called KO (%)")
}

# Effect sizes that do not go through the KO call, over all moi 1 cells, and
# each divided by the edited fraction: HAP1 is haploid, so gDNA editing is
# about the share of cells carrying the edit.
ko_free_effects <- function(editing, pertperm_stats = NULL, screen_de_padj = NULL,
                            day = "d6", fdr = 0.05) {
  effects <- editing %>% mutate(pertperm_z = NA_real_, pertperm_q = NA_real_,
                                screen_de_genes = NA_real_)
  if (!is.null(pertperm_stats)) {
    pertperm <- pertperm_stats %>%
      filter(cell_type == day) %>%
      transmute(variant = bulk_variant_name(perturbation), z = z_l2, q = qval_l2_sam)
    effects <- effects %>% left_join(pertperm, by = "variant") %>%
      mutate(pertperm_z = z, pertperm_q = q) %>% select(-z, -q)
  }
  if (!is.null(screen_de_padj)) {
    padj <- as.data.frame(screen_de_padj)[, -1, drop = FALSE]
    counts <- tibble::tibble(variant = bulk_variant_name(names(padj)),
                             genes = colSums(padj < fdr, na.rm = TRUE))
    effects <- effects %>% left_join(counts, by = "variant") %>%
      mutate(screen_de_genes = genes) %>% select(-genes)
  }
  effects %>% mutate(pertperm_z_per_edited = pertperm_z / (editing / 100),
                     screen_de_per_edited = screen_de_genes / (editing / 100))
}

effect_measures <- c(pertperm_z = "pertperm z (all moi 1 cells)",
                     screen_de_genes = "DE genes, all moi 1 cells (count)",
                     pertperm_z_per_edited = "pertperm z per edited fraction",
                     screen_de_per_edited = "DE genes per edited fraction (count)")

panel_effect_against_editing <- function(effects) {
  long <- effects %>%
    pivot_longer(c(pertperm_z, screen_de_genes), names_to = "measure",
                 values_to = "value") %>%
    filter(!is.na(value))
  if (!nrow(long)) return(challenge_placeholder("no KO-free effect size available"))
  long$measure <- factor(effect_measures[long$measure], effect_measures)
  ggplot(long, aes(editing, value)) +
    geom_point(size = 1.8) +
    geom_text(aes(label = variant), size = 2.4, vjust = -0.8, check_overlap = TRUE) +
    facet_wrap(~ measure, scales = "free_y") +
    labs(x = "edited alleles in gDNA (%)", y = "effect size (unit in the strip)")
}

# Spearman of each KO-free measure against editing, the stored KO percent, and
# the bulk counts. features needs edit, de_total and events_total.
effect_correlations <- function(effects, features = NULL) {
  data <- effects
  against <- c("editing", "lab_ko_percent")
  if (!is.null(features)) {
    data <- data %>% left_join(select(features, variant = edit, de_total, events_total),
                               by = "variant")
    against <- c(against, "de_total", "events_total")
  }
  rows <- list()
  for (measure in names(effect_measures)) {
    for (other in against) {
      rows[[length(rows) + 1]] <- tibble::tibble(measure = measure, against = other) %>%
        bind_cols(challenge_spearman(data[[measure]], data[[other]]))
    }
  }
  bind_rows(rows) %>% filter(n > 0)
}

panel_effect_against_bulk <- function(effects, features) {
  if (is.null(features)) return(challenge_placeholder("edit feature table not available"))
  long <- effects %>%
    inner_join(select(features, variant = edit, de_total, events_total), by = "variant") %>%
    pivot_longer(c(pertperm_z_per_edited, screen_de_per_edited), names_to = "measure",
                 values_to = "value") %>%
    pivot_longer(c(de_total, events_total), names_to = "bulk", values_to = "bulk_count") %>%
    filter(!is.na(value))
  if (!nrow(long)) return(challenge_placeholder("no KO-free effect size available"))
  long$measure <- factor(effect_measures[long$measure], effect_measures)
  long$bulk <- factor(long$bulk, c("de_total", "events_total"),
                      c("bulk DE genes (count)", "bulk splicing events (count)"))
  ggplot(long, aes(bulk_count, value)) +
    geom_point(size = 1.8) +
    scale_x_continuous(trans = "log1p", breaks = c(0, 10, 100, 1000, 5000)) +
    facet_grid(measure ~ bulk, scales = "free") +
    labs(x = "bulk count (log1p axis)", y = "screen effect per edited fraction")
}
