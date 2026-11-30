# Figure 3 panels on the HEAT 4-7 hotspot and on splicing against expression
# severity, with the statistics the captions report. Sourced after theme.R,
# correlations.R, figures.R and figure4_panels.R for print_theme, font,
# minor_mm, pseudo_log, count_breaks, spearman_or_na, partial_spearman and
# partial_spearman_permutation_p.

# The residue span of one region ("HEAT 4-7" or "HEAT 9-12") from the repeat
# table of Cretu et al. 2016, config/sf3b1_heat_repeats_cretu2016.tsv.
heat_region_window <- function(repeats, region = "HEAT 4-7") {
  inside <- repeats[repeats$region == region, ]
  if (!nrow(inside)) stop("no repeat carries region ", region, call. = FALSE)
  c(start = min(inside$start), end = max(inside$end))
}

hd_group <- function(residue, window) {
  ifelse(residue >= window[["start"]] & residue <= window[["end"]],
         "HEAT 4-7", "outside HEAT 4-7")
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

# One point per edit, split by HEAT 4-7 membership, a Wilcoxon rank-sum test
# between the two groups. Nonsense and synonymous edits are left out: a
# nonsense edit truncates the protein rather than acting at one position, and a
# synonymous edit calls too few events for a share to mean anything.
hd_group_test <- function(features, column, window,
                          exclude_consequence = c("nonsense", "synonymous")) {
  data <- features[!features$consequence %in% exclude_consequence &
                     !is.na(features[[column]]), ]
  data$group <- factor(hd_group(data$residue, window),
                       levels = c("HEAT 4-7", "outside HEAT 4-7"))
  test <- if (nlevels(droplevels(data$group)) == 2) {
    suppressWarnings(wilcox.test(data[[column]] ~ data$group))
  } else {
    list(p.value = NA_real_)
  }
  list(data = data, p_value = test$p.value, n = table(data$group))
}

# "Wilcoxon rank-sum, n = 8 and 5, p = 0.019", for a caption.
hd_group_text <- function(result) {
  sprintf("Wilcoxon rank-sum, n = %d and %d, %s", result$n[["HEAT 4-7"]],
          result$n[["outside HEAT 4-7"]], p_label(result$p_value))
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
# beside each box. `label` names the y axis and `percent` scales a fraction to
# 0-100.
hd_group_panel <- function(features, column, window, label, point_colour, percent = TRUE) {
  data <- hd_group_test(features, column, window)$data
  data$value <- (if (percent) 100 else 1) * data[[column]]
  # The groups sit 1.5 apart, so their labels clear each other.
  data$centre <- 1.5 * as.numeric(data$group) - 0.5
  data$x <- data$centre + spread_offsets(data$group, data$value)
  # side -1 puts the names left of the first box, +1 right of the second.
  name_column <- function(rows, side) {
    ggrepel::geom_text_repel(data = data[rows, ], aes(label = display_edit(edit)),
                             size = minor_mm, family = font, direction = "y",
                             nudge_x = side * 0.35, hjust = if (side < 0) 1 else 0,
                             xlim = if (side < 0) c(-0.9, 0.75) else c(2.75, 4.4),
                             box.padding = 0.1, segment.size = 0.2,
                             segment.colour = "grey60", min.segment.length = 0,
                             max.overlaps = Inf, seed = 1)
  }
  inside <- data$group == "HEAT 4-7"
  ggplot(data, aes(x, value)) +
    geom_boxplot(aes(x = centre, group = group), outlier.shape = NA,
                 width = 0.45, colour = "grey45", fill = NA, linewidth = 0.3) +
    geom_point(colour = point_colour, size = 1.4) +
    name_column(inside, -1) +
    name_column(!inside, 1) +
    scale_x_continuous(breaks = c(1, 2.5), labels = c("inside", "outside"),
                       limits = c(-0.9, 4.4), expand = c(0, 0)) +
    labs(x = "HEAT 4-7", y = label) +
    print_theme + square
}

# HEAT 4-7 residues call proportionally more A3SS events than the rest of the
# protein (excluding G241ter and the synonymous edits, see hd_group_test).
a3ss_share_features <- function(features) {
  features$a3ss_share <- share_column(features, "events_a3ss", "events_total")
  features
}

panel_hd_a3ss_share <- function(features, window, point_colour) {
  hd_group_panel(a3ss_share_features(features), "a3ss_share", window,
                 "A3SS fraction of called\nsplicing events (%)", point_colour)
}

# The A3SS fraction of each edit's calls and the upstream gains among its A3SS
# shifts of 10-30 nt, one row per edit along the protein, the HEAT 4-7 edits
# on a shaded band; a line per group at its median. An edit with too few events
# for a measure is written NA in that facet instead of leaving the row empty.
panel_hd_acceptors <- function(features, direction, window, order, point_colour,
                               min_window_events = 5, outside_colour = "grey45",
                               key_groups = c("HEAT 4-7", "outside HEAT 4-7"),
                               missing_colour = "grey45") {
  measures <- c(a3ss_share = "A3SS events of all\nthe edit's events",
                window_upstream_share = "Upstream gains of the\nA3SS shifts of 10-30 nt")
  fraction <- function(data, column) {
    tested <- hd_group_test(data, column, window)$data
    tibble(edit = tested$edit, group = tested$group, value = 100 * tested[[column]],
           measure = factor(measures[[column]], levels = measures))
  }
  data <- bind_rows(
    fraction(a3ss_share_features(features), "a3ss_share"),
    fraction(window_direction_shares(features, direction, min_window_events),
             "window_upstream_share"))
  rows <- rev(intersect(order, data$edit))
  data$edit <- factor(data$edit, levels = rows)
  absent <- tidyr::expand_grid(edit = factor(rows, levels = rows),
                               measure = factor(measures, levels = measures)) %>%
    dplyr::anti_join(data, by = c("edit", "measure")) %>%
    mutate(value = 50)
  inside <- unique(as.character(data$edit[data$group == "HEAT 4-7"]))
  band <- tibble(y = match(inside, rows))
  medians <- data %>%
    group_by(measure, group) %>%
    summarise(value = median(value), .groups = "drop")
  colours <- c(`HEAT 4-7` = point_colour, `outside HEAT 4-7` = outside_colour)
  ggplot(data, aes(value, edit)) +
    geom_rect(data = band, aes(xmin = -Inf, xmax = Inf, ymin = y - 0.5, ymax = y + 0.5),
              inherit.aes = FALSE, fill = "grey93") +
    geom_vline(data = medians, aes(xintercept = value, colour = group),
               linewidth = 0.35, linetype = "dashed", show.legend = FALSE) +
    geom_point(aes(colour = group), size = 1.4) +
    geom_text(data = absent, aes(value, edit), inherit.aes = FALSE, label = "NA",
              size = minor_mm, family = font, colour = missing_colour) +
    facet_wrap(~ measure, nrow = 1) +
    scale_colour_manual(values = colours, name = NULL, breaks = key_groups,
                        labels = display_level(c(`HEAT 4-7` = "HEAT 4-7",
                                                 `outside HEAT 4-7` = "elsewhere")[key_groups])) +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    scale_y_discrete(limits = rows, labels = display_edit) +
    labs(x = "Edit's calls (%)", y = NULL) +
    print_theme +
    theme(panel.spacing = unit(3, "mm"), legend.position = "bottom",
          legend.box.spacing = unit(1, "pt"))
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

panel_hd_window_upstream <- function(features, direction, window, point_colour,
                                     min_window_events = 5) {
  hd_group_panel(window_direction_shares(features, direction, min_window_events),
                 "window_upstream_share", window,
                 "window A3SS calls gaining\nthe upstream acceptor (%)", point_colour)
}

# The edits the window panel leaves out, and the counts of the HEAT 9-12 edit,
# for its caption.
window_upstream_text <- function(features, direction, min_window_events = 5,
                                 heat_9_12_edit = "G915R") {
  data <- window_direction_shares(features, direction, min_window_events)
  tested <- !data$consequence %in% c("nonsense", "synonymous")
  left_out <- sort(data$edit[tested & is.na(data$window_upstream_share)])
  named <- data[data$edit == heat_9_12_edit, ]
  paste(c(
    if (nrow(named) && !is.na(named$window_events))
      sprintf("%s, the only HEAT 9-12 edit, %d upstream and %d downstream",
              heat_9_12_edit, named$window_upstream, named$window_downstream),
    if (length(left_out))
      sprintf("under %d window events and left out: %s", min_window_events,
              paste(left_out, collapse = ", "))), collapse = "; ")
}

# Splicing events called against DE genes called, one point per edit, named,
# with `controls` (events_total, de_total) as one more point, so the edits
# with no calls sit at zero beside them.
# `box_padding`, `force` and `min_segment` tune the name placement; a name
# closer to its point than `min_segment` lines has no connector.
panel_events_against_de <- function(features, consequence_colours, controls = NULL,
                                    box_padding = 0.4, force = 6, min_segment = 0) {
  data <- features[, c("edit", "consequence", "events_total", "de_total")]
  if (!is.null(controls)) {
    data <- rbind(data, data.frame(edit = "controls", consequence = "intergenic",
                                   events_total = controls[["events_total"]],
                                   de_total = controls[["de_total"]]))
  }
  ggplot(data, aes(events_total, de_total)) +
    geom_point(aes(colour = consequence), size = 1.4) +
    ggrepel::geom_text_repel(aes(label = display_edit(edit)), size = minor_mm, family = font,
                             # Names may sit above the panel; right of it is the key.
                             ylim = c(NA, Inf),
                             min.segment.length = min_segment, segment.size = 0.2,
                             segment.colour = "grey60", box.padding = box_padding,
                             point.padding = 0.5, force = force, max.overlaps = Inf,
                             max.iter = 1e5, max.time = 5, seed = 1) +
    # Room right of the largest edit and above it for its name.
    scale_x_continuous(trans = pseudo_log, breaks = count_breaks, labels = scales::comma,
                       expand = expansion(mult = c(0.06, 0.25))) +
    scale_y_continuous(trans = pseudo_log, breaks = count_breaks, labels = scales::comma,
                       expand = expansion(mult = c(0.08, 0.2))) +
    scale_colour_manual(values = consequence_colours, labels = display_level, name = NULL) +
    labs(x = "DSEs (count)", y = "DEGs (count)") +
    coord_cartesian(clip = "off") +
    print_theme + square + scatter_key
}

# The raw Spearman of splicing events against DE genes, and the partial
# Spearman with gDNA editing held fixed, for the caption.
events_against_de_text <- function(features, n_permutations = 10000) {
  data <- features[features$consequence != "synonymous", ]
  x <- data$events_total
  y <- data$de_total
  z <- data$editing_gdna_pct
  sprintf("Spearman rho = %s; with gDNA editing held fixed, partial rho = %s, permutation %s; n = %d",
          format_rho(spearman_or_na(x, y)), format_rho(partial_spearman(x, y, z)),
          p_label(partial_spearman_permutation_p(x, y, z, draws = n_permutations)),
          sum(stats::complete.cases(x, y, z)))
}
