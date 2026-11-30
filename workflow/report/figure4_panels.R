# Figure 4 panels from the feature table, one row per edit. Sourced after
# theme.R and figures.R for print_theme, font, major_mm, minor_mm and lighter().

fig4_theme <- print_theme +
  theme(plot.title = element_text(size = major_pt, hjust = 0),
        plot.subtitle = element_text(size = minor_pt, family = font, hjust = 0,
                                     margin = margin(b = 2)))

# Legends stacked under the panel, one per row, flush left.
bottom_legends <- theme(legend.position = "bottom", legend.box = "vertical",
                        legend.justification = "left", legend.box.just = "left",
                        legend.box.spacing = unit(2, "pt"), legend.spacing.y = unit(0, "pt"),
                        legend.margin = margin(0, 0, 0, 0),
                        legend.key.height = unit(3, "mm"))

category_levels <- c("fitness and transcriptome", "transcriptome only", "fitness only",
                     "neither", "synonymous")
# Checked for colour-blind separation on all pairs; neither is the neutral grey.
category_colours <- c(`fitness and transcriptome` = "#b8336a",
                      `transcriptome only` = "#2f6fc0",
                      `fitness only` = "#d89a1a",
                      neither = "#9a9a9a",
                      synonymous = "#00a08a")

# The first four pass the colour-blind check on all pairs; the rest only serve
# tables with more groups (the cNMF programs) and lean on the shapes.
subgroup_hues <- c("#7b4fb0", "#a0662a", "#6f9a1e", "#e0609a", "#5c5c5c", "#b39ddb",
                   "#1c9aa8", "#d94f2b", "#8a7a1a", "#4c6ea8")
subgroup_shape_values <- c(16, 17, 15, 3, 8, 18, 4, 7, 9, 10)
subgroup_missing <- "none"

subgroup_title <- function(subgroup) {
  titles <- c(splicing_profile = "splicing profile", cnmf_program_label = "cNMF program")
  if (subgroup %in% names(titles)) titles[[subgroup]] else gsub("_", " ", subgroup)
}

subgroup_of <- function(features, subgroup) {
  if (!subgroup %in% names(features)) stop("no column ", subgroup, call. = FALSE)
  values <- as.character(features[[subgroup]])
  values[is.na(values) | values == ""] <- subgroup_missing
  named <- sort(unique(values[values != subgroup_missing]))
  if (length(named) > length(subgroup_hues)) {
    stop(subgroup, " has more than ", length(subgroup_hues), " groups", call. = FALSE)
  }
  factor(values, levels = c(named, if (any(values == subgroup_missing)) subgroup_missing))
}

subgroup_colours <- function(levels) {
  named <- setdiff(levels, subgroup_missing)
  c(setNames(subgroup_hues[seq_along(named)], named), none = "#d4d4d4")[levels]
}

subgroup_shapes <- function(levels) {
  named <- setdiff(levels, subgroup_missing)
  c(setNames(subgroup_shape_values[seq_along(named)], named), none = 1)[levels]
}

# Long group names (the cNMF programs) wrap to rows of three with the title
# above; short lists stay on one row beside their title.
subgroup_legend_rows <- function(levels, per_row = 3) ceiling(length(levels) / per_row)

subgroup_legend <- function(levels, order) {
  rows <- subgroup_legend_rows(levels)
  guide_legend(order = order, byrow = TRUE, nrow = rows,
               theme = theme(legend.title.position = if (rows > 1) "top" else "left",
                             legend.key.spacing.y = unit(0.5, "mm")))
}

# One failing panel becomes a placeholder rather than stopping the render.
try_panel <- function(label, expr) {
  tryCatch(expr, error = function(condition) {
    message("panel ", label, " failed: ", conditionMessage(condition))
    first_line <- strsplit(conditionMessage(condition), "\n")[[1]][1]
    placeholder_panel(paste(label, first_line, sep = "\n"))
  })
}

# try_panel cannot catch an error raised while drawing, so the save is guarded
# too: a figure that fails to draw is saved as a placeholder under its name.
save_guarded <- function(figure, name, directory, width, height, ...) {
  tryCatch(save_figure(figure, name, directory, width, height, ...), error = function(condition) {
    message("figure ", name, " failed: ", conditionMessage(condition))
    first_line <- strsplit(conditionMessage(condition), "\n")[[1]][1]
    save_figure(placeholder_panel(paste(name, first_line, sep = "\n")), name, directory,
                width, height, ...)
  })
}

check_categories <- function(features) {
  unknown <- setdiff(unique(features$category), category_levels)
  if (length(unknown)) stop("unknown category: ", paste(unknown, collapse = ", "), call. = FALSE)
}

present_categories <- function(features) intersect(category_levels, features$category)

order_items <- function(features, subgroup = "splicing_profile") {
  check_categories(features)
  category <- factor(features$category, levels = category_levels)
  features$edit[order(category, subgroup_of(features, subgroup), features$residue)]
}

# Invisible points that give a strip drawn with fixed fills its legend.
square_key <- function(data, aesthetic, values, title, order) {
  mapping <- aes(x = .data$key_x, y = .data$key_y, !!aesthetic := .data$key_level)
  keys <- guide_legend(order = order, override.aes = list(alpha = 1, shape = 15, size = 2.6,
                                                         colour = unname(values)))
  scale <- if (aesthetic == "colour") {
    scale_colour_manual(values = values, limits = names(values), labels = display_level,
                        name = title, guide = keys)
  } else {
    scale_shape_manual(values = rep(15, length(values)), limits = names(values),
                       labels = display_level,
                       name = title, guide = keys)
  }
  list(geom_point(data = data, mapping = mapping, alpha = 0, size = 0.1,
                  inherit.aes = FALSE),
       scale)
}

key_data <- function(levels, x, y) {
  data.frame(key_x = x, key_y = y, key_level = factor(levels, levels = levels))
}

# Length from UniProt and the HEAT repeats from the table of Cretu et al.
# 2016, the 20 repeats with the regions H4 to H7 and H9 to H12; without the
# table, the 11 repeats UniProt annotates.
region_colours <- c(`HEAT 4-7` = "#6f42a3", `HEAT 9-12` = "#b5700a")

read_protein_track <- function(path, repeats_path = NULL) {
  entry <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  repeats <- if (!is.null(repeats_path) && nzchar(repeats_path) && file.exists(repeats_path)) {
    table <- read.delim(repeats_path, stringsAsFactors = FALSE, check.names = FALSE)
    data.frame(name = paste0("H", table[["repeat"]]), start = table$start, end = table$end,
               region = ifelse(is.na(table$region), "", table$region))
  } else {
    features <- Filter(function(feature) {
      identical(feature$type, "Repeat") && grepl("HEAT", feature$description %||% "")
    }, entry$features)
    data.frame(name = vapply(features, function(f) f$description, ""),
               start = vapply(features, function(f) as.numeric(f$location$start$value), 0),
               end = vapply(features, function(f) as.numeric(f$location$end$value), 0),
               region = "")
  }
  list(length = nchar(entry$sequence$value), repeats = repeats)
}

repeat_fill <- function(region) {
  # lighter() ramps one colour to white, so it is called once per region
  # rather than once for the whole vector: passed a vector of hex colours it
  # builds one ramp across all of them and returns the same tint for every
  # row.
  fill <- rep("grey85", length(region))
  matched <- region %in% names(region_colours)
  fill[matched] <- vapply(region_colours[region[matched]], lighter, character(1),
                          amount = 0.55)
  fill
}

protein_track_label <- function(repeats) {
  if (any(repeats$region != "")) {
    "SF3B1 (residue), boxes:\nHEAT repeats, H4 to H7 purple,\nH9 to H12 gold"
  } else {
    "SF3B1 (residue),\nboxes: HEAT repeats"
  }
}

detection_readouts <- c(fitness = "fitness", de = "DE genes",
                        events = "splicing events", cryptic = "upstream cryptic acceptors",
                        screen = "screen agreement")

detection_marks <- c(called = 16, `not called` = 1, `slope only` = 5, `no data` = 4)
count_readouts <- c("de", "events", "cryptic")
count_ticks <- c(10, 100, 1000)

# One row per edit and readout. The three count rows share one log10 scale,
# so a dot in one row is comparable with a dot in another; the fitness score
# and the screen correlation are other units and carry no size.
readout_calls <- function(features) {
  one <- function(readout, called, magnitude, slope_only = FALSE) {
    data.frame(edit = features$edit, readout = readout, called = as.logical(called),
               magnitude = as.numeric(magnitude), slope_only = as.logical(slope_only))
  }
  calls <- rbind(
    one("fitness", features$fitness_called, pmax(features$fitness_score_d19, 0),
        features$fitness_slope_only),
    one("de", features$de_called, features$de_total),
    one("events", features$events_called, features$events_total),
    one("cryptic", features$cryptic_called, features$cryptic_window_upstream),
    one("screen", features$screen_called, pmax(features$screen_rho, 0)))
  counts <- calls$readout %in% count_readouts
  calls$log_count <- ifelse(counts, log10(pmax(calls$magnitude, 0) + 1), NA)
  calls$mark <- ifelse(is.na(calls$called), "no data",
                       ifelse(calls$called, "called",
                              ifelse(calls$slope_only %in% TRUE, "slope only", "not called")))
  calls
}

panel_detection_map <- function(features, protein, subgroup = "splicing_profile") {
  items <- order_items(features, subgroup)
  n <- length(items)
  data <- features[match(items, features$edit), ]
  data$x <- seq_len(n)
  data$subgroup_value <- subgroup_of(data, subgroup)
  data$fade <- ifelse(data$category == "synonymous", 0.45, 1)
  residue_x <- function(residue) 0.5 + n * (residue - 1) / (protein$length - 1)

  rows <- c(protein = 12.7, fan = 10.95, label = 10.35, category = 9.7, subgroup = 8.8,
            editing = 7.5, fitness = 6.55, day = 5.65, de = 4.7, events = 3.65, cryptic = 2.6,
            screen = 1.55)
  bar_height <- 1.0
  bottom <- 0.95
  top <- rows[["protein"]] + 1.05

  blocks <- do.call(rbind, lapply(present_categories(data), function(level) {
    x <- data$x[data$category == level]
    data.frame(xmin = min(x) - 0.47, xmax = max(x) + 0.47,
               tint = lighter(category_colours[[level]],
                              if (level == "synonymous") 0.92 else 0.85))
  }))

  tick_step <- if (protein$length > 400) 200 else 10
  ticks <- c(1, seq(tick_step, protein$length, tick_step))
  ticks <- unique(c(ticks[protein$length - ticks >= 0.4 * tick_step], protein$length))
  leaders <- data.frame(
    edit = rep(data$edit, each = 3),
    x = as.vector(rbind(residue_x(data$residue), data$x, data$x)),
    y = rep(c(rows[["protein"]] - 0.25, rows[["fan"]], rows[["label"]] + 0.32), n),
    fade = rep(data$fade, each = 3))

  calls <- readout_calls(data)
  calls$x <- data$x[match(calls$edit, data$edit)]
  calls$y <- rows[calls$readout]
  calls$fade <- data$fade[match(calls$edit, data$edit)]
  calls$mark <- factor(calls$mark, levels = names(detection_marks))
  days <- data[!is.na(data$fitness_first_day) & as.logical(data$fitness_called) %in% TRUE, ]

  edited <- data[!is.na(data$editing_gdna_pct), ]
  base <- rows[["editing"]] - bar_height / 2
  categories <- present_categories(data)

  ggplot() +
    annotate("rect", xmin = blocks$xmin, xmax = blocks$xmax, ymin = bottom,
             ymax = rows[["label"]] + 0.35, fill = blocks$tint) +
    annotate("segment", x = 0.5, xend = n + 0.5, y = rows[["protein"]],
             yend = rows[["protein"]], linewidth = 0.4, colour = "grey30") +
    annotate("rect", xmin = residue_x(protein$repeats$start),
             xmax = residue_x(protein$repeats$end), ymin = rows[["protein"]] - 0.25,
             ymax = rows[["protein"]] + 0.25, fill = repeat_fill(protein$repeats$region),
             colour = "grey35", linewidth = 0.2) +
    annotate("segment", x = residue_x(ticks), xend = residue_x(ticks),
             y = rows[["protein"]] + 0.25, yend = rows[["protein"]] + 0.45,
             linewidth = 0.25, colour = "grey30") +
    annotate("text", x = residue_x(ticks), y = rows[["protein"]] + 0.55, label = ticks,
             vjust = 0, size = minor_mm, family = font) +
    geom_path(data = leaders, aes(x, y, group = edit, alpha = fade), colour = "grey45",
              linewidth = 0.25) +
    geom_text(data = data, aes(x, rows[["label"]], label = display_edit(edit), alpha = fade),
              size = minor_mm, family = font) +
    annotate("rect", xmin = data$x - 0.45, xmax = data$x + 0.45,
             ymin = rows[["category"]] - 0.2, ymax = rows[["category"]] + 0.2,
             fill = category_colours[data$category], alpha = data$fade) +
    geom_tile(data = data, aes(x, rows[["subgroup"]], fill = subgroup_value, alpha = fade),
              width = 0.9, height = 0.4) +
    annotate("rect", xmin = data$x - 0.3, xmax = data$x + 0.3, ymin = base,
             ymax = base + bar_height, fill = "grey92") +
    annotate("rect", xmin = edited$x - 0.3, xmax = edited$x + 0.3, ymin = base,
             ymax = base + bar_height * edited$editing_gdna_pct / 100, fill = "grey45",
             alpha = edited$fade) +
    geom_point(data = calls[calls$readout %in% count_readouts, ],
               aes(x, y, size = log_count, shape = mark, alpha = fade),
               colour = "grey15", stroke = 0.4) +
    geom_point(data = calls[!calls$readout %in% count_readouts, ],
               aes(x, y, shape = mark, alpha = fade), size = 1.8,
               colour = "grey15", stroke = 0.4) +
    geom_text(data = days, aes(x, rows[["day"]], label = fitness_first_day),
              size = minor_mm, family = font) +
    square_key(key_data(categories, 1, rows[["label"]]), "colour",
               category_colours[categories], "category", 1) +
    scale_fill_manual(values = subgroup_colours(levels(data$subgroup_value)),
                      labels = display_level,
                      name = subgroup_title(subgroup), drop = FALSE,
                      guide = subgroup_legend(levels(data$subgroup_value), 2)) +
    scale_shape_manual(values = detection_marks, drop = FALSE, labels = display_level,
                       name = "Call",
                       guide = guide_legend(order = 3, override.aes = list(size = 2))) +
    scale_size_area(max_size = 3.2, limits = c(0, log10(max(count_ticks) + 1)),
                    breaks = log10(count_ticks + 1), labels = scales::comma(count_ticks),
                    oob = scales::squish, name = "Count",
                    guide = guide_legend(order = 4, override.aes = list(shape = 16))) +
    scale_alpha_identity() +
    scale_y_continuous(
      breaks = c(rows[["protein"]], rows[["category"]], rows[["subgroup"]],
                 rows[["editing"]], rows[["fitness"]], rows[["day"]],
                 rows[c("de", "events", "cryptic", "screen")]),
      labels = c(protein_track_label(protein$repeats), "category", subgroup_title(subgroup),
                 "gDNA edited (%, 0 to 100)", "fitness", "first depleted (day)",
                 unname(detection_readouts[c("de", "events", "cryptic", "screen")]))) +
    coord_cartesian(xlim = c(0.5, n + 0.5), ylim = c(bottom, top), expand = FALSE,
                    clip = "off") +
    labs(x = NULL, y = NULL,
         subtitle = "Dot area: count, one scale for DE genes, splicing events and cryptic acceptors") +
    fig4_theme + bottom_legends +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank())
}

# Midpoint between the called and uncalled values when they separate, else
# the lowest called value.
call_threshold <- function(values, called) {
  called <- as.logical(called)
  keep <- !is.na(values) & !is.na(called)
  inside <- values[keep & called]
  outside <- values[keep & !called]
  if (!length(inside) || !length(outside)) return(NA_real_)
  if (max(outside) < min(inside)) return(mean(c(max(outside), min(inside))))
  min(inside)
}

panel_fitness_transcriptome <- function(features, subgroup = "splicing_profile",
                                        x_threshold = NULL, y_threshold = NULL) {
  check_categories(features)
  data <- features
  data$subgroup_value <- subgroup_of(data, subgroup)
  data$de_log <- log10(data$de_total + 1)
  x_threshold <- x_threshold %||% call_threshold(data$fitness_score_d19, data$fitness_called)
  y_threshold <- y_threshold %||% call_threshold(data$de_log, data$de_called)
  missing <- is.na(data$fitness_score_d19) | is.na(data$de_total)
  shown <- data[!missing, ]
  categories <- present_categories(data)
  count_ticks <- c(0, 10, 100, 1000, 10000)
  shade <- lighter(category_colours[["transcriptome only"]], 0.88)

  figure <- ggplot(shown, aes(fitness_score_d19, de_log))
  if (!is.na(x_threshold) && !is.na(y_threshold)) {
    figure <- figure +
      annotate("rect", xmin = -Inf, xmax = x_threshold, ymin = y_threshold, ymax = Inf,
               fill = shade) +
      annotate("text", x = -Inf, y = Inf, label = "transcriptome only", hjust = -0.05,
               vjust = 1.4, size = minor_mm, family = font)
  }
  figure +
    geom_vline(xintercept = x_threshold, linetype = "dashed", linewidth = 0.25,
               colour = "grey50", na.rm = TRUE) +
    geom_hline(yintercept = y_threshold, linetype = "dashed", linewidth = 0.25,
               colour = "grey50", na.rm = TRUE) +
    geom_point(aes(colour = category, shape = subgroup_value), size = 1.5, stroke = 0.5) +
    ggrepel::geom_text_repel(aes(label = display_edit(edit)), size = minor_mm, family = font,
                             min.segment.length = 0.2, segment.colour = "grey60",
                             segment.size = 0.25, box.padding = 0.4, point.size = 2.5,
                             force = 3, max.iter = 1e5, max.time = 2, max.overlaps = Inf,
                             seed = 1) +
    scale_colour_manual(values = category_colours[categories], limits = categories,
                        labels = display_level,
                        name = "Category",
                        guide = guide_legend(order = 1,
                                             override.aes = list(shape = 15, size = 2.6))) +
    scale_shape_manual(values = subgroup_shapes(levels(data$subgroup_value)),
                       labels = display_level,
                       limits = levels(data$subgroup_value), name = subgroup_title(subgroup),
                       guide = subgroup_legend(levels(data$subgroup_value), 2)) +
    scale_y_continuous(breaks = log10(count_ticks + 1),
                       labels = scales::comma(count_ticks)) +
    labs(x = "Fitness score, day 19\n(fraction of the stop codon drop)",
         y = "DE genes (count, log10 scale)",
         subtitle = if (any(missing)) paste("not plotted, missing value:",
                                            paste(display_edit(data$edit[missing]), collapse = ", "))) +
    fig4_theme + bottom_legends
}

# Mean log2 fold change against day 2 per screen element and day, from the
# table of the umbrella repository (paired_lfc_results.tsv). A stop is written
# "*" there and "ter" in the conditions table.
screen_fitness <- function(paired) {
  paired %>%
    distinct(id, variant, variant_type, day, lfc_mean, lfc_se) %>%
    mutate(condition_id = sub("\\*$", "ter", variant))
}

# One column per day, fitness_lfc_d4 to fitness_lfc_d19, joined to the edits.
fitness_columns <- function(fitness, edits) {
  fitness %>%
    filter(condition_id %in% edits) %>%
    group_by(condition_id, day) %>%
    summarise(lfc = mean(lfc_mean), .groups = "drop") %>%
    mutate(day = paste0("fitness_lfc_d", day)) %>%
    pivot_wider(names_from = day, values_from = lfc) %>%
    rename(edit = condition_id)
}

# Light tones of the intergenic and synonymous colours of config/palette.tsv.
control_fitness_colours <- c(intergenic = "#9db9da", synonymous = "#cfe8e2")

# Screen fitness on day 19 against DE genes and against splicing events in the
# bulk run, one facet each, one point per edit. The bands are the day 19 range
# of the screen's intergenic and synonymous elements, which have no amino acid
# change, so an edit inside them drops no more than a control does. No edit is
# classed by a fitness call.
# `box_padding`, `force` and `min_segment` tune the name placement for smaller
# panels; a name closer to its point than `min_segment` lines has no connector.
# `key_levels` are the consequences of the colour key, for a key shared with
# a panel that has more of them.
panel_fitness_against_de <- function(per_edit, controls, consequence_colours, day = 19,
                                     box_padding = 0.3, force = 3, min_segment = 0.2,
                                     key_levels = NULL,
                                     band_title = sprintf("Controls,\nday %d range", day)) {
  # The wider synonymous band first, so the intergenic band stays visible on it.
  bands <- controls %>%
    group_by(variant_type) %>%
    summarise(low = min(lfc_mean), high = max(lfc_mean), .groups = "drop") %>%
    mutate(variant_type = factor(variant_type, levels = names(control_fitness_colours))) %>%
    arrange(desc(variant_type))
  readouts <- c(de_total = "DEGs", events_total = "DSEs")
  data <- per_edit %>%
    tidyr::pivot_longer(all_of(names(readouts)), names_to = "readout", values_to = "count") %>%
    mutate(readout = factor(readouts[readout], levels = readouts),
           count_log = log10(count + 1))
  count_ticks <- c(0, 10, 100, 1000, 10000)
  ggplot(data, aes(fitness, count_log)) +
    geom_rect(data = bands, aes(xmin = low, xmax = high, ymin = -Inf, ymax = Inf,
                                fill = variant_type), inherit.aes = FALSE, alpha = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_point(aes(colour = consequence), size = 1.5, show.legend = TRUE) +
    ggrepel::geom_text_repel(aes(label = display_edit(condition_id)), size = minor_mm, family = font,
                             min.segment.length = min_segment, segment.colour = "grey60",
                             segment.size = 0.25, box.padding = box_padding, point.size = 3,
                             force = force, max.iter = 1e5, max.time = 5,
                             max.overlaps = Inf, seed = 1) +
    facet_wrap(~ readout, nrow = 1) +
    scale_fill_manual(values = control_fitness_colours, drop = FALSE, labels = display_level,
                      name = band_title,
                      guide = guide_legend(order = 1, override.aes = list(shape = NA))) +
    scale_colour_manual(values = consequence_colours, labels = display_level, name = NULL,
                        limits = key_levels %||% waiver(),
                        guide = guide_legend(order = 2, override.aes = list(fill = NA))) +
    scale_y_continuous(breaks = log10(count_ticks + 1), labels = scales::comma(count_ticks)) +
    labs(x = sprintf("Fitness, day %d (LFC)", day), y = "Count") +
    print_theme + square + bottom_legends + theme(panel.spacing = unit(4, "mm"))
}

fitness_days <- c(4, 6, 9, 12, 16, 19)

# The function score of every edit along the screen, one line per edit, the
# last scored day labelled. The edits without a fitness call stay near zero
# while the called ones climb, which is what the closing panel is about.
panel_fitness_trajectories <- function(features) {
  check_categories(features)
  columns <- paste0("fitness_score_d", fitness_days)
  long <- tidyr::pivot_longer(features[, c("edit", "category", columns)],
                              dplyr::all_of(columns), names_to = "day", values_to = "score")
  long$day <- as.integer(sub("fitness_score_d", "", long$day))
  long <- long[!is.na(long$score), ]
  last <- long %>%
    group_by(edit) %>%
    slice_max(day, n = 1, with_ties = FALSE) %>%
    ungroup()
  categories <- present_categories(features)
  ggplot(long, aes(day, score, group = edit, colour = category)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_line(linewidth = 0.35) +
    geom_point(size = 0.9) +
    ggrepel::geom_text_repel(data = last, aes(label = display_edit(edit)), size = minor_mm, family = font,
                             direction = "y", nudge_x = 1.2, hjust = 0,
                             segment.size = 0.2, segment.colour = "grey60",
                             min.segment.length = 0.2, max.overlaps = Inf, seed = 1,
                             show.legend = FALSE) +
    scale_colour_manual(values = category_colours[categories], limits = categories,
                        labels = display_level,
                        name = "Category",
                        guide = guide_legend(order = 1,
                                             override.aes = list(shape = 15, size = 2.6,
                                                                 linetype = 0))) +
    scale_x_continuous(breaks = fitness_days, limits = c(min(fitness_days), max(fitness_days) + 6),
                       expand = expansion(mult = c(0.03, 0))) +
    labs(x = "Day", y = "Fitness score\n(fraction of the stop codon drop)") +
    fig4_theme + bottom_legends
}

count_features <- c("de_up", "de_down", "de_total", "gene_sets_h", "gene_sets_go_bp",
                    "gene_sets_reactome", "events_se", "events_a5ss", "events_a3ss",
                    "events_mxe", "events_ri", "events_total", "cryptic_window_upstream")

# cohort_k666_uvm_alsafadi becomes "K666 UVM Alsafadi".
cohort_label <- function(columns) {
  vapply(strsplit(sub("^cohort_", "", columns), "_"), function(tokens) {
    tokens[1:2] <- toupper(tokens[1:2])
    rest <- tokens[-(1:2)]
    paste(c(tokens[1:2], paste0(toupper(substr(rest, 1, 1)), substring(rest, 2))),
          collapse = " ")
  }, "")
}

# The heatmap and biplot columns, grouped by domain, as present in the table.
feature_domains <- function(features) {
  cohorts <- setdiff(grep("^cohort_", names(features), value = TRUE), "cohort_share_max")
  spec <- list(
    editing = c(editing_gdna_pct = "gDNA edited", rna_allele_fraction = "RNA allele"),
    fitness = c(fitness_score_d4 = "day 4", fitness_score_d6 = "day 6",
                fitness_score_d9 = "day 9", fitness_score_d12 = "day 12",
                fitness_score_d16 = "day 16", fitness_score_d19 = "day 19",
                fitness_slope = "slope",
                setNames(paste("day", fitness_days), paste0("fitness_lfc_d", fitness_days))),
    expression = c(de_up = "DE up", de_down = "DE down"),
    cNMF = c(cnmf_shift = "shift"),
    `enriched gene sets` = c(gene_sets_h = "hallmark", gene_sets_go_bp = "GO BP",
                             gene_sets_reactome = "Reactome"),
    splicing = c(events_se = "SE", events_a5ss = "A5SS", events_a3ss = "A3SS",
                 events_mxe = "MXE", events_ri = "RI",
                 cryptic_window_upstream = "cryptic upstream"),
    acceptors = c(a3ss_upstream_share = "A3SS upstream"),
    screen = c(screen_rho = "rho"),
    `shared with cohort` = c(cohort_share_max = "max",
                             setNames(cohort_label(cohorts), cohorts)),
    structure = c(structure_branch_point_a = "branch point A", structure_pre_mrna_a = "pre-mRNA A",
                  structure_u2_snrna_a = "U2 snRNA A"),
    burial = c(structure_burial_percentile = "C-alpha within 10 \u00c5"))
  table <- data.frame(domain = rep(names(spec), lengths(spec)),
                      column = unlist(lapply(spec, names), use.names = FALSE),
                      label = unlist(spec, use.names = FALSE))
  table$long_label <- ifelse(table$domain %in% c("fitness", "screen", "shared with cohort",
                                                 "cNMF", "burial"),
                             paste(table$domain, table$label), table$label)
  table$unit <- ifelse(table$column %in% count_features, "count",
                       ifelse(table$column %in% angstrom_features, "angstrom",
                              ifelse(table$domain == "shared with cohort", "share",
                                     ifelse(startsWith(table$column, "fitness_lfc_"), "lfc",
                                            ifelse(table$column %in% shift_features, "shift",
                                                   ifelse(table$column %in% score_features, "score",
                                                          "fraction"))))))
  table[table$column %in% names(features), ]
}

angstrom_features <- c("structure_branch_point_a", "structure_pre_mrna_a",
                       "structure_u2_snrna_a")
shift_features <- "cnmf_shift"
# Signed scores, which a scale from zero would cut.
score_features <- c(paste0("fitness_score_d", c(4, 6, 9, 12, 16, 19)), "fitness_slope",
                    "screen_rho")
# Columns stored in percent, shown as fractions beside the other fractions.
percent_features <- c("editing_gdna_pct", "structure_burial_percentile")

# The heatmap shows each column in its own unit, one colour scale per unit:
# counts on a log10 scale and cohort shares (under 0.3) white to red,
# fractions from 0 to 1 (editing, acceptors, burial) white to the lab purple,
# the cNMF usage shift and the screen fold changes blue to red through zero,
# each over its own range, signed scores (function scores, correlations) blue
# to red through zero, and distances in Angstrom white to the lab green.
# The value shown is the table's, apart from the counts, which are
# log10(count + 1), and the percents, divided by 100.
unit_scales <- list(
  count = list(limits = c(0, 4), ticks = log10(c(0, 10, 100, 1000) + 1),
               tick_labels = c("0", "10", "100", "1k"),
               colours = c("#ffffff", "#e1475e"), values = c(0, 1),
               title = "Count\n(log10 scale)", short_title = "Count (log10)"),
  fraction = list(limits = c(0, 1), ticks = c(0, 0.5, 1),
                  tick_labels = c("0", "0.5", "1"),
                  colours = c("#ffffff", "#882d77"), values = c(0, 1),
                  title = "Fraction", short_title = "Fraction"),
  shift = list(limits = c(-0.1, 0.1), ticks = c(-0.1, 0, 0.1),
               tick_labels = c("-0.1", "0", "0.1"),
               colours = c("#467db8", "#f7f7f7", "#e1475e"), values = c(0, 0.5, 1),
               title = "cNMF usage\nshift", short_title = "cNMF shift"),
  score = list(limits = c(-0.5, 1.25), ticks = c(-0.5, 0, 0.5, 1),
               tick_labels = c("-0.5", "0", "0.5", "1"),
               colours = c("#467db8", "#f7f7f7", "#e1475e"),
               values = scales::rescale(c(-0.5, 0, 1.25)),
               title = "Score", short_title = "Score"),
  share = list(limits = c(0, 0.3), ticks = c(0, 0.1, 0.2, 0.3),
               tick_labels = c("0", "10", "20", "30"),
               colours = c("#ffffff", "#e1475e"), values = c(0, 1),
               title = "Shared with\ncohort (%)", short_title = "Cohort shared (%)"),
  lfc = list(limits = c(-3, 1), ticks = c(-3, -2, -1, 0, 1),
             tick_labels = c("-3", "-2", "-1", "0", "1"),
             colours = c("#467db8", "#f7f7f7", "#e1475e"),
             values = scales::rescale(c(-3, 0, 1)),
             title = "Screen fitness\n(LFC)",
             short_title = "Fitness (LFC)"),
  angstrom = list(limits = c(0, 60), ticks = c(0, 20, 40, 60),
                  tick_labels = c("0", "20", "40", "60"),
                  colours = c("#ffffff", "#019e73"), values = c(0, 1),
                  title = "Distance\n(\u00c5)", short_title = "Distance (\u00c5)"))

# Units drawn in one group of columns: the scores and the cNMF shift stay
# among the fractions, in the order of feature_domains.
unit_group <- c(count = 1, fraction = 2, shift = 2, score = 2, share = 3, lfc = 4, angstrom = 5)

shown_value <- function(column, value) {
  ifelse(column %in% count_features, log10(value + 1),
         ifelse(column %in% percent_features, value / 100, value))
}

unit_fill <- function(unit, value) {
  scale <- unit_scales[[unit]]
  palette <- scales::gradient_n_pal(scale$colours, values = scale$values)
  position <- scales::rescale(scales::squish(value, scale$limits), from = scale$limits)
  fills <- palette(position)
  fills[is.na(value)] <- "grey70"
  fills
}

# Counts as log10(count + 1), one row per edit.
feature_matrix <- function(features, domains = feature_domains(features)) {
  values <- as.matrix(features[, domains$column, drop = FALSE])
  storage.mode(values) <- "double"
  counts <- domains$column %in% count_features
  values[, counts] <- log10(values[, counts] + 1)
  rownames(values) <- features$edit
  values
}

# A column with no spread becomes zero rather than NaN.
zscore_columns <- function(values) {
  centre <- colMeans(values, na.rm = TRUE)
  spread <- apply(values, 2, sd, na.rm = TRUE)
  spread[is.na(spread) | spread == 0] <- 1
  sweep(sweep(values, 2, centre), 2, spread, "/")
}

cluster_items <- function(z) {
  distances <- dist(z)
  distances[is.na(distances)] <- max(distances, na.rm = TRUE)
  hclust(distances, method = "average")
}

# Segments of a dendrogram with leaves at 1..n in tree order and height from 0.
dendrogram_segments <- function(tree) {
  leaf_position <- function(leaf) match(leaf, tree$order)
  node_position <- numeric(nrow(tree$merge))
  segments <- vector("list", nrow(tree$merge))
  for (k in seq_len(nrow(tree$merge))) {
    child <- tree$merge[k, ]
    position <- ifelse(child < 0, leaf_position(-child), node_position[pmax(child, 1)])
    height <- ifelse(child < 0, 0, tree$height[pmax(child, 1)])
    node_position[k] <- mean(position)
    segments[[k]] <- data.frame(
      position = c(position, position[1]), position_end = c(position, position[2]),
      height = c(height, tree$height[k]), height_end = rep(tree$height[k], 3))
  }
  do.call(rbind, segments)
}

# Column positions and margins of the heatmap, in cells, shared with the
# layout code that sizes the panel in absolute units. The colour keys are
# drawn under the grid, `keys_per_row` to a row, all on one row by default;
# with `keys_compact` they are smaller, sized in mm, in the order of their
# columns, and the strip key and the note come first, under the strip, so
# nothing is drawn under them.
# `cell_mm` is the printed size of one cell, so text measured in millimetres
# gets room in cells.
# Without a dendrogram, as when the rows follow a given order, its columns are
# left out.
# Compact colour keys, in mm: the bar, the distance between two key columns,
# the height of a key row and the width of the strip key.
# `key_label_chars` is the length of column name the compact keys leave room
# for, the longest by default; a shorter one puts the keys higher, for a table
# whose longer names end between two keys. `strip_note` is whether the strip
# key ends with the note on grey cells.
compact_key_mm <- c(bar = 18, column = 23, row = 7.5, strip_key = 22, strip_rows = 8.5,
                    note = 3.5)

heatmap_geometry <- function(features, keys_per_row = NULL, cell_mm = 2.6,
                             dendrogram = TRUE, keys_compact = FALSE,
                             key_label_chars = NULL, strip_note = TRUE) {
  domains <- feature_domains(features)
  group <- unit_group[domains$unit]
  domains <- domains[order(group, seq_len(nrow(domains))), ]
  # A block per group of units, a narrower gap between the domains inside it.
  block <- paste(domains$unit, domains$domain)
  block_index <- match(block, unique(block))
  unit_index <- match(unit_group[domains$unit], unique(unit_group[domains$unit]))
  domains$x <- seq_len(nrow(domains)) + 0.5 * (block_index - 1) + 0.6 * (unit_index - 1)
  dendrogram_right <- -2.3
  dendrogram_width <- 4
  n <- nrow(features)
  # Room for the rotated domain names above the grid, for the rotated column
  # names under it, and for the colour keys under those.
  label_room <- 1.25 / cell_mm * max(nchar(c(domains$domain, "consequence"))) + 1.2
  column_label_room <- 1.25 / cell_mm * max(nchar(c(domains$label, "consequence"))) + 0.6
  n_units <- length(unique(domains$unit))
  keys_per_row <- keys_per_row %||% n_units
  key_rows <- ceiling(n_units / keys_per_row)
  # 6 pt names take 1.1 mm a character; the compact keys start right under them.
  if (keys_compact) {
    label_chars <- key_label_chars %||% max(nchar(c(domains$label, "consequence")))
    column_label_room <- 1.1 / cell_mm * label_chars + 0.6
  }
  strip_key_mm <- compact_key_mm[["strip_rows"]] + if (strip_note) compact_key_mm[["note"]] else 0
  key_room <- if (keys_compact) column_label_room +
    (3 + max(compact_key_mm[["row"]] * key_rows, strip_key_mm)) / cell_mm else
    column_label_room + 5.9 + 4.4 * (key_rows - 1)
  left <- if (dendrogram) dendrogram_right - dendrogram_width - 0.2 else -2.1
  xlim <- c(left, max(domains$x) + 0.65)
  # Compact keys are sized in mm and may run right of the row names; the
  # strip key is their last column.
  names_room <- 1.25 / cell_mm * max(nchar(features$edit)) + 1
  key_cells <- if (keys_compact) compact_key_mm[["bar"]] / cell_mm else
    min(16, diff(xlim) / keys_per_row - 5)
  key_pitch <- if (keys_compact) compact_key_mm[["column"]] / cell_mm else key_cells + 5
  # 3 mm for the last tick label, which ends past its bar.
  keys_width <- keys_per_row * key_pitch + (compact_key_mm[["strip_key"]] + 3) / cell_mm
  list(domains = domains, n = n,
       strip_x = c(category = -1.55, subgroup = -0.6),
       dendrogram_right = dendrogram_right, dendrogram_width = dendrogram_width,
       keys_per_row = keys_per_row, key_cells = key_cells, key_pitch = key_pitch,
       keys_compact = keys_compact, cell_mm = cell_mm,
       right_room = if (keys_compact) max(names_room, keys_width - diff(xlim)) + 1 else 0,
       keys_overhang = if (keys_compact) max(0, keys_width - diff(xlim) - names_room) else 0,
       column_label_room = column_label_room, key_room = key_room, xlim = xlim,
       ylim = c(0.5 - key_room, n + label_room))
}

# One colour key per unit, drawn in the grid's own coordinates under it, from
# the left edge of the panel: a bar of thin tiles, tick labels below, the
# title above.
heatmap_keys <- function(geometry, steps = 40) {
  units <- unique(geometry$domains$unit)
  key_cells <- geometry$key_cells
  compact <- geometry$keys_compact
  mm <- 1 / geometry$cell_mm
  column <- (seq_along(units) - 1) %% geometry$keys_per_row
  row <- (seq_along(units) - 1) %/% geometry$keys_per_row
  strip_key_cells <- if (compact) compact_key_mm[["strip_key"]] * mm else 0
  left <- geometry$xlim[1] + 0.3 + strip_key_cells + column * geometry$key_pitch
  # A compact row: one title line, the bar and the tick labels.
  bar_top <- if (compact) -geometry$column_label_room - (3.5 + compact_key_mm[["row"]] * row) * mm else
    -2.4 - geometry$column_label_room - 4.4 * row
  bar_bottom <- bar_top - if (compact) 1.5 * mm else 0.7
  gap <- if (compact) 0.5 * mm else 0.25
  tiles <- do.call(rbind, lapply(seq_along(units), function(i) {
    scale <- unit_scales[[units[i]]]
    edges <- seq(scale$limits[1], scale$limits[2], length.out = steps + 1)
    data.frame(xmin = left[i] + key_cells * (seq_len(steps) - 1) / steps,
               xmax = left[i] + key_cells * seq_len(steps) / steps,
               ymin = bar_bottom[i], ymax = bar_top[i],
               fill = unit_fill(units[i], (edges[-1] + edges[-(steps + 1)]) / 2))
  }))
  ticks <- do.call(rbind, lapply(seq_along(units), function(i) {
    scale <- unit_scales[[units[i]]]
    data.frame(x = left[i] + key_cells * scales::rescale(scale$ticks, from = scale$limits),
               y = bar_bottom[i] - gap, label = scale$tick_labels)
  }))
  title_of <- function(u) unit_scales[[u]][[if (compact) "short_title" else "title"]]
  titles <- data.frame(x = left, y = bar_top + gap, label = vapply(units, title_of, ""))
  list(tiles = tiles, ticks = ticks, titles = titles, note_y = min(bar_bottom) - 1.6,
       strip_key_x = geometry$xlim[1] + 0.3,
       top = max(bar_top) + gap)
}

# The width leaves out the row names unless the keys are compact, where it
# counts the names or the keys, whichever reach further right; `overhang` is
# what the keys run past the names.
heatmap_extent_cells <- function(features, keys_per_row = NULL, cell_mm = 2.6,
                                 dendrogram = TRUE, keys_compact = FALSE) {
  geometry <- heatmap_geometry(features, keys_per_row, cell_mm, dendrogram, keys_compact)
  c(width = diff(geometry$xlim) + geometry$right_room, height = diff(geometry$ylim),
    overhang = geometry$keys_overhang)
}

# `tree`, when given, orders the rows and draws their dendrogram in place of the
# clustering of the table. The strip left of the grid colours each row by the
# `strip_by` column, and a second strip by `subgroup` unless it is NULL.
# `strip_title_top` writes the strip's title over it, with the domain names,
# and leaves it out of a compact strip key.
panel_feature_heatmap <- function(features, subgroup = "splicing_profile", tree = NULL,
                                  strip_by = "category", strip_colours = category_colours,
                                  strip_title = "Category", keys_per_row = NULL,
                                  row_order = NULL, cell_mm = 2.6, keys_compact = FALSE,
                                  strip_title_top = FALSE, key_label_chars = NULL,
                                  strip_note = TRUE) {
  check_categories(features)
  geometry <- heatmap_geometry(features, keys_per_row, cell_mm, dendrogram = is.null(row_order),
                               keys_compact = keys_compact, key_label_chars = key_label_chars,
                               strip_note = strip_note)
  domains <- geometry$domains
  n <- geometry$n
  # The rows are ordered by clustering the column standardised table, so every
  # column weighs the same in the order; the cells show the values themselves.
  values <- feature_matrix(features, domains)
  order_note <- "rows clustered on the standardised columns"
  if (is.null(tree)) {
    tree <- cluster_items(zscore_columns(values))
  } else {
    stopifnot("the tree must hold the heatmap rows" = setequal(tree$labels, rownames(values)))
    order_note <- "rows in the order of figure 3"
  }
  # A given row order, such as along the protein, draws no dendrogram.
  if (!is.null(row_order)) order_note <- "rows along the protein"
  items <- if (is.null(row_order)) tree$labels[tree$order] else row_order
  row_y <- setNames(rev(seq_len(n)), items)

  cells <- data.frame(edit = rep(features$edit, nrow(domains)),
                      column = rep(domains$column, each = n),
                      value = as.vector(as.matrix(features[, domains$column])))
  cells$value <- shown_value(cells$column, as.numeric(cells$value))
  cells$unit <- domains$unit[match(cells$column, domains$column)]
  cells$fill <- NA_character_
  for (unit in unique(cells$unit)) {
    inside <- cells$unit == unit
    cells$fill[inside] <- unit_fill(unit, cells$value[inside])
  }
  cells$x <- domains$x[match(cells$column, domains$column)]
  cells$y <- row_y[cells$edit]

  per_item <- features[match(items, features$edit), ]
  per_item$y <- row_y[per_item$edit]
  strip_x <- geometry$strip_x
  strip_levels <- intersect(names(strip_colours), per_item[[strip_by]])
  subgroup_layers <- list()
  x_breaks <- c(strip_x[["category"]], domains$x)
  x_labels <- c(if (strip_title_top) "" else strip_title, domains$label)
  top_title <- if (!strip_title_top) NULL else
    annotate("text", x = strip_x[["category"]], y = n + 1.1, label = strip_title, angle = 90,
             hjust = 0, size = major_mm, family = font)
  if (!is.null(subgroup)) {
    per_item$subgroup_value <- subgroup_of(per_item, subgroup)
    groups <- levels(per_item$subgroup_value)
    subgroup_layers <- list(
      annotate("tile", x = strip_x[["subgroup"]], y = per_item$y, width = 0.9, height = 0.9,
               fill = subgroup_colours(groups)[as.character(per_item$subgroup_value)]),
      square_key(key_data(groups, domains$x[1], row_y[[1]]), "shape",
                 subgroup_colours(groups), subgroup_title(subgroup), 3))
    x_breaks <- c(strip_x, domains$x)
    x_labels <- c(strip_title, subgroup_title(subgroup), domains$label)
  }

  tree_segments <- dendrogram_segments(tree)
  to_x <- function(height) {
    geometry$dendrogram_right - geometry$dendrogram_width * height / max(tree$height)
  }
  tree_segments$y <- n + 1 - tree_segments$position
  tree_segments$yend <- n + 1 - tree_segments$position_end
  if (!is.null(row_order)) tree_segments <- tree_segments[0, ]

  block <- paste(domains$unit, domains$domain)
  spans <- do.call(rbind, lapply(unique(block), function(b) {
    x <- domains$x[block == b]
    data.frame(domain = domains$domain[block == b][1], xmin = min(x) - 0.45,
               xmax = max(x) + 0.45, mid = mean(range(x)))
  }))
  keys <- heatmap_keys(geometry)
  note <- paste("Grey: no value;", order_note)
  # Compact keys: the strip key is drawn as their last column, its levels
  # under its title and the grey note under those; otherwise it is a legend.
  strip_key <- if (keys_compact) {
    line <- 2.6 / cell_mm
    level_y <- keys$top - line * (seq_along(strip_levels) - if (strip_title_top) 0.5 else 0)
    list(annotate("text", x = keys$strip_key_x, y = keys$top,
                  label = if (strip_title_top) "" else strip_title,
                  hjust = 0, vjust = 0, size = major_mm, family = font),
         annotate("tile", x = keys$strip_key_x + 0.5 * line, y = level_y, width = 0.8 * line,
                  height = 0.8 * line, fill = strip_colours[strip_levels]),
         annotate("text", x = keys$strip_key_x + 1.3 * line, y = level_y,
                  label = display_level(strip_levels),
                  hjust = 0, size = minor_mm, family = font),
         annotate("text", x = keys$strip_key_x, y = min(level_y) - 0.8 * line,
                  label = if (strip_note) "Grey: no value" else "", hjust = 0, vjust = 1,
                  size = minor_mm, family = font))
  } else {
    list(annotate("text", x = min(keys$titles$x), y = keys$note_y, label = note,
                  hjust = 0, vjust = 1, size = minor_mm, family = font),
         square_key(key_data(display_level(strip_levels), domains$x[1], row_y[[1]]), "colour",
                    strip_colours[strip_levels], strip_title, 2))
  }

  ggplot() +
    geom_segment(data = tree_segments,
                 aes(x = to_x(height), xend = to_x(height_end), y = y, yend = yend),
                 linewidth = 0.25, colour = "grey30") +
    annotate("tile", x = strip_x[["category"]], y = per_item$y, width = 0.9, height = 0.9,
             fill = strip_colours[per_item[[strip_by]]]) +
    subgroup_layers +
    geom_tile(data = cells, aes(x, y, fill = fill), colour = "grey85", linewidth = 0.2) +
    annotate("segment", x = spans$xmin, xend = spans$xmax, y = n + 0.8, yend = n + 0.8,
             linewidth = 0.3, colour = "grey30") +
    annotate("text", x = spans$mid, y = n + 1.1, label = spans$domain, angle = 90,
             hjust = 0, size = major_mm, family = font) +
    annotate("rect", xmin = keys$tiles$xmin, xmax = keys$tiles$xmax,
             ymin = keys$tiles$ymin, ymax = keys$tiles$ymax, fill = keys$tiles$fill) +
    annotate("text", x = keys$ticks$x, y = keys$ticks$y, label = keys$ticks$label,
             vjust = 1, size = minor_mm, family = font) +
    annotate("text", x = keys$titles$x, y = keys$titles$y, label = keys$titles$label,
             hjust = 0, vjust = 0, size = major_mm, family = font, lineheight = 0.9) +
    strip_key +
    top_title +
    annotate("text", x = x_breaks, y = 0.3, label = x_labels, angle = 90, hjust = 1,
             size = minor_mm, family = font) +
    scale_fill_identity() +
    scale_x_continuous(breaks = x_breaks, labels = NULL) +
    scale_y_continuous(breaks = row_y, labels = display_edit(names(row_y)),
                       position = "right") +
    coord_fixed(xlim = geometry$xlim, ylim = geometry$ylim, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    fig4_theme + tile_axes + rotated_x + bottom_legends +
    # Compact keys may end right of the row names.
    theme(legend.box = "horizontal",
          plot.margin = margin(1, 1 + geometry$keys_overhang * cell_mm, 1, 1, "mm"))
}

panel_biplot <- function(features, subgroup = "splicing_profile", n_loadings = 10) {
  check_categories(features)
  domains <- feature_domains(features)
  values <- feature_matrix(features, domains)
  complete <- colSums(is.na(values)) == 0
  varied <- apply(values, 2, function(v) isTRUE(sd(v, na.rm = TRUE) > 0))
  keep <- complete & varied
  z <- zscore_columns(values[, keep, drop = FALSE])
  pca <- prcomp(z, center = FALSE, scale. = FALSE)
  explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)

  scores <- data.frame(edit = rownames(z), pc1 = pca$x[, 1], pc2 = pca$x[, 2],
                       category = features$category[match(rownames(z), features$edit)])
  loadings <- data.frame(label = domains$long_label[match(colnames(z), domains$column)],
                         pc1 = pca$rotation[, 1], pc2 = pca$rotation[, 2])
  loadings <- head(loadings[order(-sqrt(loadings$pc1^2 + loadings$pc2^2)), ], n_loadings)
  stretch <- 0.9 * max(abs(c(scores$pc1, scores$pc2))) / max(abs(c(loadings$pc1, loadings$pc2)))
  loadings$x <- loadings$pc1 * stretch
  loadings$y <- loadings$pc2 * stretch
  categories <- present_categories(features)
  name_of <- function(columns) {
    paste(domains$long_label[match(columns, domains$column)], collapse = ", ")
  }
  dropped <- c(if (any(!complete)) sprintf("%d with missing values (%s)", sum(!complete),
                                           name_of(colnames(values)[!complete])),
               if (any(complete & !varied)) sprintf("%d constant (%s)", sum(complete & !varied),
                                                    name_of(colnames(values)[complete & !varied])))

  ggplot(scores, aes(pc1, pc2)) +
    geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey75") +
    geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey75") +
    geom_segment(data = loadings, aes(x = 0, y = 0, xend = x, yend = y),
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed"),
                 linewidth = 0.25, colour = "grey55") +
    ggrepel::geom_text_repel(data = loadings, aes(x, y, label = label), size = minor_mm,
                             family = font, colour = "grey40", segment.size = 0.2,
                             segment.colour = "grey75", min.segment.length = 0.3,
                             box.padding = 0.3, max.overlaps = Inf, seed = 1) +
    geom_point(aes(colour = category), size = 1.5) +
    ggrepel::geom_text_repel(aes(label = display_edit(edit)), size = minor_mm, family = font,
                             segment.size = 0.2, segment.colour = "grey60",
                             min.segment.length = 0.2, box.padding = 0.35, point.size = 2.5,
                             force = 2, max.iter = 1e5, max.time = 2, max.overlaps = Inf,
                             seed = 2) +
    scale_colour_manual(values = category_colours[categories], limits = categories,
                        labels = display_level,
                        name = "Category",
                        guide = guide_legend(override.aes = list(shape = 15, size = 2.6))) +
    labs(x = sprintf("PC1 (%.1f%% of variance)", explained[1]),
         y = sprintf("PC2 (%.1f%% of variance)", explained[2]),
         subtitle = paste(strwrap(sprintf(
           "%d of %d features kept, columns standardised before the PCA%s",
           sum(keep), length(keep),
           if (length(dropped)) paste0("; dropped: ", paste(dropped, collapse = "; ")) else ""),
           width = 72), collapse = "\n")) +
    fig4_theme + square + bottom_legends
}
