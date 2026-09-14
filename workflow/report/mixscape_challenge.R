# Mixscape challenge tables for questions.Rmd (ADR 0037); an absent table is NULL.
# Panels are in questions_panels.R. Needs dplyr and tidyr.

# The screen writes a stop as "*", the bulk tables as "ter".
bulk_variant_name <- function(variant) sub("\\*$", "ter", variant)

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
