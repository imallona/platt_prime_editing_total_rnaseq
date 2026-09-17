# Consistency checks the assembled figures run before drawing. Each stops
# with a message naming the disagreement, so a figure never shows a number
# another table contradicts. Sourced after figures.R for with_total_column.

# Figure 3 counts DE genes, splicing events and editing from the edgeR tables,
# rmats_summary and the sample sheet; edit_features.py counts the same tables
# for figure 4. Returns the two side by side, one row per edit.
check_figure_against_features <- function(per_edit, features, edit_levels) {
  both <- per_edit %>%
    transmute(condition_id, dge_up, dge_down, events, editing) %>%
    inner_join(features %>%
                 transmute(condition_id = edit, de_up, de_down, events_total,
                           editing_gdna_pct),
               by = "condition_id")
  stopifnot("every edit of figure 3 has a row in the feature table" =
              nrow(both) == length(edit_levels),
            "figure 3c and the feature table disagree on the DE genes of an edit" =
              all(both$dge_up == both$de_up & both$dge_down == both$de_down),
            "figure 3g and the feature table disagree on the splicing events of an edit" =
              all(both$events == both$events_total),
            "figure 3a and the feature table disagree on the gDNA editing of an edit" =
              all(abs(both$editing - both$editing_gdna_pct) < 1e-6))
  invisible(both)
}

# Figure 3g counts rmats_summary and 3j the MATS calls behind it: the Total
# column is the sum over the classes, and the two tables agree on every edit
# and on every class of it.
check_calls_against_summary <- function(grid_counts, calls, rows, edit_levels,
                                        class_levels) {
  with_total <- with_total_column(grid_counts, class_levels)
  class_sum <- with_total %>%
    filter(event != "Total") %>%
    group_by(condition_id) %>%
    summarise(class_sum = sum(n), .groups = "drop") %>%
    inner_join(with_total %>% filter(event == "Total"), by = "condition_id")
  stopifnot("the Total column differs from the sum over the classes" =
              nrow(class_sum) == length(rows) && all(class_sum$n == class_sum$class_sum))
  calls_per_edit <- calls %>% count(condition_id, name = "calls")
  stopifnot("the MATS calls and rmats_summary disagree on an edit's total" =
              all(with(inner_join(class_sum, calls_per_edit, by = "condition_id"),
                       n == calls)))
  class_agreement <- grid_counts %>%
    filter(condition_id %in% edit_levels) %>%
    group_by(condition_id, event = as.character(event)) %>%
    summarise(summary = sum(n_significant), .groups = "drop") %>%
    full_join(calls %>% count(condition_id, event, name = "mats"),
              by = c("condition_id", "event")) %>%
    mutate(across(c(summary, mats), ~ coalesce(as.numeric(.x), 0)))
  stopifnot("the MATS calls and rmats_summary disagree on a class of an edit" =
              all(class_agreement$summary == class_agreement$mats))
  invisible(class_agreement)
}

# The bars beside figure 3j count literature genes over the whole list, the
# pies in the row show a subset of them, and an edit without calls reads
# "no calls" rather than 0.
check_literature_counts <- function(literature_counts, pies_per_edit, literature_symbols) {
  against_pies <- left_join(literature_counts, pies_per_edit, by = "condition_id")
  stopifnot("an edit missplices more literature genes than the list holds" =
              all(is.na(literature_counts$genes) |
                    literature_counts$genes <= length(literature_symbols)),
            "an edit without calls must read no calls, not 0" =
              all(is.na(literature_counts$genes) == (literature_counts$events == 0)),
            "an edit's literature count is below the pies in its row" =
              all(is.na(against_pies$pies) | against_pies$genes >= against_pies$pies))
  invisible(against_pies)
}

# Figure 3i as numbers: a share within 0 and 1, no pair sharing more events
# than either side has, and the strip counting the same cohort events as
# the share.
check_cohort_recovery <- function(recovery, tested) {
  stopifnot("a cohort share falls outside 0 to 1" =
              all(is.na(recovery$recovered) | between(recovery$recovered, 0, 1)),
            "an edit and a cohort share more splicing events than one of them has" =
              all(recovery$shared <= pmin(recovery$edit_events, recovery$cohort_events)),
            "the strip and the share disagree on a cohort's splicing events" =
              all(recovery$cohort_events == unname(tested[recovery$cohort])))
  invisible(recovery)
}

# Panels drawn side by side share the rows of the first.
check_panel_rows <- function(panels, rows) {
  row_limits <- function(plot) ggplot_build(plot)$layout$panel_scales_y[[1]]$get_limits()
  for (name in names(panels)) {
    if (!identical(row_limits(panels[[name]]), rows)) {
      stop("panel ", name, " does not use the rows of g", call. = FALSE)
    }
  }
  invisible(names(panels))
}

# Every acceptor panel drawn is a called event of its edit and class, found by its
# coordinates in the MATS tables, and at least one junction read joins its
# exons.
check_track_event_called <- function(chosen) {
  if (is.null(chosen) || nrow(chosen) == 0) return(invisible(NULL))
  stopifnot("an acceptor panel shows an event that is not a called event" =
              all(!is.na(chosen$delta_psi)),
            "an acceptor panel shows an event whose exons no junction read joins" =
              all(!is.na(chosen$joined_reads) & chosen$joined_reads > 0))
  invisible(chosen)
}

# The Sankey's node order is stored in config, not solved at render time, so it
# goes stale when the feature table gains an edit or a cNMF program is
# relabelled. Every level the figure draws has to be in the table.
check_sankey_order <- function(features, order, effects_path) {
  with_days <- sankey_day_calls(features, effects_path)
  stopifnot("the screen table has no row for an edit of the feature table" =
              !any(is.na(with_days[[paste0("day_", attr(with_days, "sankey_days")[1])]])))
  drawn <- list(cnmf_program_name = sankey_program_name(features),
                splicing_profile = ifelse(is.na(features$splicing_profile),
                                          SANKEY_MISSING, features$splicing_profile))
  for (stage in names(drawn)) {
    missing <- setdiff(unique(drawn[[stage]]), order[[stage]])
    stopifnot("the stored sankey node order does not name every level drawn" =
                length(missing) == 0)
  }
  invisible(drawn)
}
