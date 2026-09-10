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
save_guarded <- function(figure, name, directory, width, height) {
  tryCatch(save_figure(figure, name, directory, width, height), error = function(condition) {
    message("figure ", name, " failed: ", conditionMessage(condition))
    first_line <- strsplit(conditionMessage(condition), "\n")[[1]][1]
    save_figure(placeholder_panel(paste(name, first_line, sep = "\n")), name, directory,
                width, height)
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
    scale_colour_manual(values = values, limits = names(values), name = title, guide = keys)
  } else {
    scale_shape_manual(values = rep(15, length(values)), limits = names(values),
                       name = title, guide = keys)
  }
  list(geom_point(data = data, mapping = mapping, alpha = 0, size = 0.1,
                  inherit.aes = FALSE),
       scale)
}

key_data <- function(levels, x, y) {
  data.frame(key_x = x, key_y = y, key_level = factor(levels, levels = levels))
}

# Length and HEAT repeats, read the way sf3b1_structure.py uniprot() reads them.
read_protein_track <- function(path) {
  entry <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  repeats <- Filter(function(feature) {
    identical(feature$type, "Repeat") && grepl("HEAT", feature$description %||% "")
  }, entry$features)
  list(length = nchar(entry$sequence$value),
       repeats = data.frame(
         name = vapply(repeats, function(f) f$description, ""),
         start = vapply(repeats, function(f) as.numeric(f$location$start$value), 0),
         end = vapply(repeats, function(f) as.numeric(f$location$end$value), 0)))
}

detection_readouts <- c(fitness = "fitness", de = "DE genes",
                        events = "splicing events", cryptic = "upstream cryptic acceptors",
                        screen = "screen agreement")

detection_marks <- c(called = 16, `not called` = 1, `slope only` = 5, `no data` = 4)

# One row per edit and readout. Magnitude is relative to the row maximum.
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
  row_max <- ave(calls$magnitude, calls$readout,
                 FUN = function(m) if (all(is.na(m))) NA else max(m, na.rm = TRUE))
  calls$relative <- ifelse(is.na(row_max) | row_max == 0, 0, calls$magnitude / row_max)
  calls$mark <- ifelse(is.na(calls$called), "no data",
                       ifelse(calls$called, "called",
                              ifelse(calls$slope_only %in% TRUE, "slope only", "not called")))
  # A floor keeps a zero magnitude visible as a ring.
  calls$area <- ifelse(calls$mark == "no data", 0.25, pmax(calls$relative, 0.05, na.rm = TRUE))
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
             ymax = rows[["protein"]] + 0.25, fill = "grey85", colour = "grey35",
             linewidth = 0.2) +
    annotate("segment", x = residue_x(ticks), xend = residue_x(ticks),
             y = rows[["protein"]] + 0.25, yend = rows[["protein"]] + 0.45,
             linewidth = 0.25, colour = "grey30") +
    annotate("text", x = residue_x(ticks), y = rows[["protein"]] + 0.55, label = ticks,
             vjust = 0, size = minor_mm, family = font) +
    geom_path(data = leaders, aes(x, y, group = edit, alpha = fade), colour = "grey45",
              linewidth = 0.25) +
    geom_text(data = data, aes(x, rows[["label"]], label = edit, alpha = fade),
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
    geom_point(data = calls, aes(x, y, size = area, shape = mark, alpha = fade),
               colour = "grey15", stroke = 0.4) +
    geom_text(data = days, aes(x, rows[["day"]], label = fitness_first_day),
              size = minor_mm, family = font) +
    square_key(key_data(categories, 1, rows[["label"]]), "colour",
               category_colours[categories], "category", 1) +
    scale_fill_manual(values = subgroup_colours(levels(data$subgroup_value)),
                      name = subgroup_title(subgroup), drop = FALSE,
                      guide = subgroup_legend(levels(data$subgroup_value), 2)) +
    scale_shape_manual(values = detection_marks, drop = FALSE, name = "call",
                       guide = guide_legend(order = 3, override.aes = list(size = 2))) +
    scale_size_area(max_size = 3.2, limits = c(0, 1), guide = "none") +
    scale_alpha_identity() +
    scale_y_continuous(
      breaks = c(rows[["protein"]], rows[["category"]], rows[["subgroup"]],
                 rows[["editing"]], rows[["fitness"]], rows[["day"]],
                 rows[c("de", "events", "cryptic", "screen")]),
      labels = c("SF3B1 (residue),\nboxes: HEAT repeats", "category", subgroup_title(subgroup),
                 "gDNA edited (%, 0 to 100)", "fitness", "first depleted (day)",
                 unname(detection_readouts[c("de", "events", "cryptic", "screen")]))) +
    coord_cartesian(xlim = c(0.5, n + 0.5), ylim = c(bottom, top), expand = FALSE,
                    clip = "off") +
    labs(x = NULL, y = NULL, subtitle = "dot area: value as a fraction of the row maximum") +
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
               vjust = 1.4, size = minor_mm, family = font, colour = "grey30")
  }
  figure +
    geom_vline(xintercept = x_threshold, linetype = "dashed", linewidth = 0.25,
               colour = "grey50", na.rm = TRUE) +
    geom_hline(yintercept = y_threshold, linetype = "dashed", linewidth = 0.25,
               colour = "grey50", na.rm = TRUE) +
    geom_point(aes(colour = category, shape = subgroup_value), size = 1.5, stroke = 0.5) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             min.segment.length = 0.2, segment.colour = "grey60",
                             segment.size = 0.25, box.padding = 0.4, point.size = 2.5,
                             force = 3, max.iter = 1e5, max.time = 2, max.overlaps = Inf,
                             seed = 1) +
    scale_colour_manual(values = category_colours[categories], limits = categories,
                        name = "category",
                        guide = guide_legend(order = 1,
                                             override.aes = list(shape = 15, size = 2.6))) +
    scale_shape_manual(values = subgroup_shapes(levels(data$subgroup_value)),
                       limits = levels(data$subgroup_value), name = subgroup_title(subgroup),
                       guide = subgroup_legend(levels(data$subgroup_value), 2)) +
    scale_y_continuous(breaks = log10(count_ticks + 1),
                       labels = scales::comma(count_ticks)) +
    labs(x = "fitness score, day 19\n(fraction of the stop codon drop)",
         y = "DE genes (count, log10 scale)",
         subtitle = if (any(missing)) paste("not plotted, missing value:",
                                            paste(data$edit[missing], collapse = ", "))) +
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
  cohorts <- setdiff(grep("^cohort_", names(features), value = TRUE), "cohort_overlap_max")
  spec <- list(
    editing = c(editing_gdna_pct = "gDNA edited", rna_allele_fraction = "RNA allele"),
    fitness = c(fitness_score_d4 = "day 4", fitness_score_d6 = "day 6",
                fitness_score_d9 = "day 9", fitness_score_d12 = "day 12",
                fitness_score_d16 = "day 16", fitness_score_d19 = "day 19",
                fitness_slope = "slope"),
    expression = c(de_up = "DE up", de_down = "DE down", cnmf_shift = "cNMF shift"),
    `gene sets` = c(gene_sets_h = "hallmark", gene_sets_go_bp = "GO BP",
                    gene_sets_reactome = "Reactome"),
    splicing = c(events_se = "SE", events_a5ss = "A5SS", events_a3ss = "A3SS",
                 events_mxe = "MXE", events_ri = "RI", a3ss_upstream_share = "A3SS upstream",
                 cryptic_window_upstream = "cryptic upstream"),
    screen = c(screen_rho = "rho"),
    cohorts = c(cohort_overlap_max = "max", setNames(cohort_label(cohorts), cohorts)),
    structure = c(structure_branch_point_a = "branch point A", structure_pre_mrna_a = "pre-mRNA A",
                  structure_u2_snrna_a = "U2 snRNA A", structure_burial_percentile = "burial"))
  table <- data.frame(domain = rep(names(spec), lengths(spec)),
                      column = unlist(lapply(spec, names), use.names = FALSE),
                      label = unlist(spec, use.names = FALSE))
  table$long_label <- ifelse(table$domain %in% c("fitness", "screen", "cohorts"),
                             paste(table$domain, table$label), table$label)
  table[table$column %in% names(features), ]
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
# layout code that sizes the panel in absolute units.
heatmap_geometry <- function(features) {
  domains <- feature_domains(features)
  domain_order <- unique(domains$domain)
  gap <- 0.5
  domains$x <- seq_len(nrow(domains)) + gap * (match(domains$domain, domain_order) - 1)
  dendrogram_right <- -2.3
  dendrogram_width <- 4
  n <- nrow(features)
  # Room for the rotated domain names above the grid.
  label_room <- 0.6 * max(nchar(domain_order)) + 1.6
  list(domains = domains, domain_order = domain_order, n = n,
       strip_x = c(category = -1.55, subgroup = -0.6),
       dendrogram_right = dendrogram_right, dendrogram_width = dendrogram_width,
       xlim = c(dendrogram_right - dendrogram_width - 0.2, max(domains$x) + 0.65),
       ylim = c(0.5, n + label_room))
}

heatmap_extent_cells <- function(features) {
  geometry <- heatmap_geometry(features)
  c(width = diff(geometry$xlim), height = diff(geometry$ylim))
}

panel_feature_heatmap <- function(features, subgroup = "splicing_profile", z_limit = 2.5) {
  check_categories(features)
  geometry <- heatmap_geometry(features)
  domains <- geometry$domains
  n <- geometry$n
  z <- zscore_columns(feature_matrix(features, domains))
  tree <- cluster_items(z)
  items <- rownames(z)[tree$order]
  row_y <- setNames(rev(seq_len(n)), items)

  cells <- data.frame(edit = rep(rownames(z), ncol(z)), column = rep(colnames(z), each = n),
                      z = as.vector(z))
  cells$x <- domains$x[match(cells$column, domains$column)]
  cells$y <- row_y[cells$edit]

  per_item <- features[match(items, features$edit), ]
  per_item$y <- row_y[per_item$edit]
  per_item$subgroup_value <- subgroup_of(per_item, subgroup)
  strip_x <- geometry$strip_x
  groups <- levels(per_item$subgroup_value)
  categories <- present_categories(per_item)

  tree_segments <- dendrogram_segments(tree)
  to_x <- function(height) {
    geometry$dendrogram_right - geometry$dendrogram_width * height / max(tree$height)
  }
  tree_segments$y <- n + 1 - tree_segments$position
  tree_segments$yend <- n + 1 - tree_segments$position_end

  spans <- do.call(rbind, lapply(geometry$domain_order, function(domain) {
    x <- domains$x[domains$domain == domain]
    data.frame(domain = domain, xmin = min(x) - 0.45, xmax = max(x) + 0.45, mid = mean(range(x)))
  }))

  ggplot() +
    geom_segment(data = tree_segments,
                 aes(x = to_x(height), xend = to_x(height_end), y = y, yend = yend),
                 linewidth = 0.25, colour = "grey30") +
    annotate("tile", x = strip_x[["category"]], y = per_item$y, width = 0.9, height = 0.9,
             fill = category_colours[per_item$category]) +
    annotate("tile", x = strip_x[["subgroup"]], y = per_item$y, width = 0.9, height = 0.9,
             fill = subgroup_colours(groups)[as.character(per_item$subgroup_value)]) +
    geom_tile(data = cells, aes(x, y, fill = z), colour = "white", linewidth = 0.2) +
    annotate("segment", x = spans$xmin, xend = spans$xmax, y = n + 0.8, yend = n + 0.8,
             linewidth = 0.3, colour = "grey30") +
    annotate("text", x = spans$mid, y = n + 1.1, label = spans$domain, angle = 90,
             hjust = 0, size = major_mm, family = font) +
    square_key(key_data(categories, domains$x[1], row_y[[1]]), "colour",
               category_colours[categories], "category", 2) +
    square_key(key_data(groups, domains$x[1], row_y[[1]]), "shape",
               subgroup_colours(groups), subgroup_title(subgroup), 3) +
    scale_fill_gradient2(low = "#467db8", mid = "#f7f7f7", high = "#e1475e", midpoint = 0,
                         limits = c(-z_limit, z_limit), oob = scales::squish,
                         na.value = "grey70",
                         name = "z-score per column\n(counts as log10(count + 1); grey: no value)",
                         guide = guide_colourbar(order = 1, title.position = "top",
                                                 barwidth = unit(18, "mm"),
                                                 barheight = unit(2, "mm"))) +
    scale_x_continuous(breaks = c(strip_x, domains$x),
                       labels = c("category", subgroup_title(subgroup), domains$label)) +
    scale_y_continuous(breaks = row_y, labels = names(row_y), position = "right") +
    coord_fixed(xlim = geometry$xlim, ylim = geometry$ylim, expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    fig4_theme + tile_axes + rotated_x + bottom_legends +
    theme(legend.box = "horizontal")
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
  dropped <- c(if (any(!complete)) sprintf("%d with missing values", sum(!complete)),
               if (any(complete & !varied)) sprintf("%d constant", sum(complete & !varied)))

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
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             segment.size = 0.2, segment.colour = "grey60",
                             min.segment.length = 0.2, box.padding = 0.35, point.size = 2.5,
                             force = 2, max.iter = 1e5, max.time = 2, max.overlaps = Inf,
                             seed = 2) +
    scale_colour_manual(values = category_colours[categories], limits = categories,
                        name = "category",
                        guide = guide_legend(override.aes = list(shape = 15, size = 2.6))) +
    labs(x = sprintf("PC1 (%.1f%% of variance)", explained[1]),
         y = sprintf("PC2 (%.1f%% of variance)", explained[2]),
         subtitle = sprintf("%d of %d features kept%s", sum(keep), length(keep),
                            if (length(dropped)) {
                              paste0(", dropped: ", paste(dropped, collapse = ", "))
                            } else "")) +
    fig4_theme + square + bottom_legends
}
