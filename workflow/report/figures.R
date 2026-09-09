# Panels of the assembled manuscript figures, sourced by assembled_figures.Rmd.
# Every panel returns a ggplot at the print theme, sized for an A4 page.
# The same call rules and palettes as the other reports; nothing is
# recomputed here beyond counting and ordering.

# Nature sizes: 180 mm wide, under 185 mm tall so the caption fits the page.
print_theme <- custom_theme +
  theme(
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 6.5),
    legend.text = element_text(size = 5.5),
    legend.title = element_text(size = 6),
    legend.key.size = unit(0.45, "lines"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    strip.text = element_text(size = 6),
    plot.title = element_text(size = 6.5),
    axis.ticks.length = unit(1.5, "pt"),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    plot.margin = margin(3, 3, 3, 3)
  )

print_tags <- theme(plot.tag = element_text(size = 8, face = "bold", family = font))

# Text in ggplot is in mm: 1.9 mm is 5.5 pt.
label_size <- 1.9

# Tiles, not a coordinate space, so a line and ticks would only point at the labels.
tile_axes <- theme(axis.line = element_blank(), axis.ticks = element_blank())
rotated_x <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

pseudo_log <- scales::pseudo_log_trans(sigma = 1, base = 10)
count_breaks <- c(0, 10, 100, 1000, 10000)

# A table that a disabled arm does not produce is passed as an empty string.
read_optional <- function(path) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  read_tsv(path, show_col_types = FALSE)
}

placeholder_panel <- function(text) {
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "grey96",
             colour = "grey60", linewidth = 0.3, linetype = "dashed") +
    annotate("text", x = 0.5, y = 0.5, label = text, size = 2.5,
             colour = "grey40", family = font) +
    coord_fixed() +
    theme_void() +
    theme(plot.margin = margin(3, 3, 3, 3))
}

# PDF and SVG for the assembler, PNG for the html. Returns the absolute PNG
# path: pandoc runs from the Rmd's own directory, so a path relative to the
# repository root or to the page reaches nothing and the image is dropped.
save_figure <- function(figure, name, directory, width, height) {
  base <- file.path(directory, name)
  ggsave(paste0(base, ".pdf"), figure, width = width, height = height,
         units = "in", device = cairo_pdf)
  ggsave(paste0(base, ".svg"), figure, width = width, height = height,
         units = "in", device = svglite::svglite)
  ggsave(paste0(base, ".png"), figure, width = width, height = height,
         units = "in", dpi = 300, device = png, type = "cairo")
  normalizePath(paste0(base, ".png"))
}

lighter <- function(colour, amount = 0.5) {
  grDevices::colorRampPalette(c(colour, "white"))(11)[1 + round(10 * amount)]
}

spearman_label <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  if (sum(keep) < 4) return("")
  sprintf("rho = %.2f, n = %d", cor(x[keep], y[keep], method = "spearman"),
          sum(keep))
}

corner_text <- function(label, x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3) {
  annotate("text", x = x, y = y, label = label, hjust = hjust, vjust = vjust,
           size = label_size, family = font)
}


# Figure 3 ---------------------------------------------------------------

# Perturbed cells in the screen against the edited alleles in gDNA.
panel_mixscape <- function(data, consequence_colours) {
  ggplot(data, aes(editing, mixscape_percent)) +
    geom_point(aes(colour = consequence), size = 1.6) +
    repel_label(data, aes(label = condition_id), size = label_size) +
    corner_text(spearman_label(data$editing, data$mixscape_percent),
                x = Inf, y = -Inf, hjust = 1.05, vjust = -0.6) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_x_continuous(limits = c(0, NA)) +
    scale_y_continuous(limits = c(0, NA)) +
    labs(x = "edited alleles in gDNA (percent)",
         y = "perturbed cells in the screen (percent)") +
    print_theme + square +
    theme(legend.position = "bottom")
}

# Up and down regulated genes per edit, on one signed pseudo-log axis.
panel_dge_counts <- function(per_edit, order_down, ramp) {
  long <- per_edit %>%
    transmute(condition_id, up = dge_up, down = -dge_down) %>%
    pivot_longer(c(up, down), names_to = "direction", values_to = "genes") %>%
    mutate(direction = factor(direction, levels = c("up", "down")),
           condition_id = order_down(condition_id))
  ggplot(long, aes(genes, condition_id, fill = direction)) +
    geom_col(width = 0.75) +
    geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_text(aes(label = ifelse(genes == 0, "", scales::comma(abs(genes))),
                  hjust = ifelse(genes >= 0, -0.15, 1.15)),
              size = label_size * 0.8, family = font) +
    scale_fill_manual(values = c(up = ramp[["dpsi_high"]], down = ramp[["dpsi_low"]]),
                      name = NULL) +
    scale_x_continuous(trans = pseudo_log,
                       breaks = c(-1000, -10, 10, 1000),
                       labels = function(x) ifelse(abs(x) >= 1000,
                                                   paste0(abs(x) / 1000, "k"), abs(x)),
                       expand = expansion(mult = 0.45)) +
    labs(x = "DE genes (count, pseudo-log)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom")
}

# Matched screen and bulk edit against every mismatched pairing, strongest
# first. The point is filled when the matched edit beats all of them.
panel_concordance <- function(pairs, gene_set = "responsive") {
  responsive <- pairs %>% filter(gene_set == !!gene_set)
  matched <- responsive %>%
    filter(pair == "matched") %>%
    select(condition_id = screen_edit, rho, genes)
  mismatched <- responsive %>%
    filter(pair == "mismatched") %>%
    group_by(condition_id = screen_edit) %>%
    summarise(worst = min(rho), best = max(rho), .groups = "drop")
  per_edit <- inner_join(matched, mismatched, by = "condition_id") %>%
    mutate(beats = rho > best,
           condition_id = stats::reorder(condition_id, rho))
  n_genes <- unique(per_edit$genes)
  ggplot(per_edit, aes(y = condition_id)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_linerange(aes(xmin = worst, xmax = best), colour = "grey78",
                   linewidth = 1.8) +
    geom_point(aes(x = rho, colour = beats), size = 1.5) +
    geom_text(aes(x = pmax(rho, best), label = sprintf("%.2f", rho)),
              hjust = -0.3, size = label_size * 0.85, family = font) +
    corner_text(sprintf("grey bar: range over the %d mismatched edits",
                        nrow(per_edit) - 1),
                x = Inf, y = -Inf, hjust = 1.05, vjust = -0.6) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey55"),
                        breaks = c("TRUE", "FALSE"),
                        labels = c(`TRUE` = "beats every mismatch",
                                   `FALSE` = "does not"),
                        name = NULL) +
    labs(x = sprintf("Spearman rho, screen against bulk\nlog2 fold change (%s genes)",
                     paste(n_genes, collapse = "/")),
         y = NULL) +
    print_theme +
    theme(legend.position = "bottom")
}

# The five rMATS classes as exon boxes and junction arcs, one row each.
panel_splicing_schematic <- function(event_colours) {
  exon <- function(class, from, to, alternative = FALSE) {
    tibble(class = class, from = from, to = to, alternative = alternative)
  }
  arc <- function(class, from, to, form) {
    t <- seq(0, 1, length.out = 40)
    tibble(class = class, form = form, id = paste(class, from, to, form),
           x = from + (to - from) * t,
           y = ifelse(form == "inclusion", 1, -1) * 0.9 * 4 * t * (1 - t))
  }
  exons <- bind_rows(
    exon("SE", 0, 15), exon("SE", 42, 58), exon("SE", 85, 100),
    exon("A5SS", 0, 18), exon("A5SS", 18, 30, TRUE), exon("A5SS", 78, 100),
    exon("A3SS", 0, 22), exon("A3SS", 70, 82, TRUE), exon("A3SS", 82, 100),
    exon("MXE", 0, 12), exon("MXE", 30, 44), exon("MXE", 56, 70), exon("MXE", 88, 100),
    exon("RI", 0, 25), exon("RI", 25, 75, TRUE), exon("RI", 75, 100))
  arcs <- bind_rows(
    arc("SE", 15, 42, "inclusion"), arc("SE", 58, 85, "inclusion"),
    arc("SE", 15, 85, "alternative"),
    arc("A5SS", 30, 78, "inclusion"), arc("A5SS", 18, 78, "alternative"),
    arc("A3SS", 22, 70, "inclusion"), arc("A3SS", 22, 82, "alternative"),
    arc("MXE", 12, 30, "inclusion"), arc("MXE", 44, 88, "inclusion"),
    arc("MXE", 12, 56, "alternative"), arc("MXE", 70, 88, "alternative"),
    arc("RI", 25, 75, "alternative"))
  class_levels <- c("SE", "A5SS", "A3SS", "MXE", "RI")
  class_names <- c(SE = "skipped exon", A5SS = "alternative 5' site",
                   A3SS = "alternative 3' site", MXE = "mutually exclusive exons",
                   RI = "retained intron")
  exons <- exons %>% mutate(class = factor(class, levels = class_levels))
  arcs <- arcs %>% mutate(class = factor(class, levels = class_levels))
  intron_line <- exons %>%
    group_by(class) %>%
    summarise(from = min(from), to = max(to), .groups = "drop")
  descriptions <- tibble(class = factor(class_levels, levels = class_levels),
                         label = unname(class_names[class_levels]))
  ggplot() +
    geom_text(data = descriptions, aes(x = 0, y = 1.02, label = label),
              hjust = 0, vjust = 0, size = label_size * 0.85, family = font,
              colour = "grey30") +
    geom_segment(data = intron_line, aes(x = from, xend = to, y = 0, yend = 0),
                 linewidth = 0.3, colour = "grey50") +
    geom_path(data = arcs %>% filter(form == "alternative"),
              aes(x, y, group = id), colour = "grey55", linewidth = 0.4) +
    geom_path(data = arcs %>% filter(form == "inclusion"),
              aes(x, y, group = id, colour = class), linewidth = 0.5) +
    geom_rect(data = exons %>% filter(!alternative),
              aes(xmin = from, xmax = to, ymin = -0.28, ymax = 0.28),
              fill = "grey30") +
    geom_rect(data = exons %>% filter(alternative),
              aes(xmin = from, xmax = to, ymin = -0.28, ymax = 0.28, fill = class),
              alpha = 0.8) +
    facet_wrap(~ class, ncol = 1, strip.position = "left") +
    scale_colour_manual(values = event_colours, guide = "none") +
    scale_fill_manual(values = event_colours, guide = "none") +
    scale_y_continuous(limits = c(-1.15, 1.55), expand = c(0, 0)) +
    theme_void() +
    theme(strip.text.y.left = element_text(size = 6, family = font, angle = 0,
                                           hjust = 1),
          strip.placement = "outside",
          panel.spacing = unit(0, "pt"),
          plot.margin = margin(3, 3, 3, 3))
}

# White on a dark tile, near black on a light one. The fill is recomputed the
# way the scale maps it, so the two cannot drift apart.
tile_label_colour <- function(values, transform = log1p, span = NULL) {
  scaled <- transform(values)
  if (is.null(span)) span <- range(scaled, finite = TRUE)
  position <- if (diff(span) > 0) (scaled - span[1]) / diff(span) else rep(0.5, length(scaled))
  position[is.na(position)] <- 0
  fills <- scales::viridis_pal()(256)[1 + round(255 * position)]
  channels <- grDevices::col2rgb(fills) / 255
  luminance <- 0.299 * channels[1, ] + 0.587 * channels[2, ] + 0.114 * channels[3, ]
  ifelse(luminance < 0.55, "white", "grey10")
}

# Called events per class and edit, as a tile grid with the counts written.
panel_event_counts <- function(counts, levels, event_colours) {
  data <- counts %>%
    group_by(condition_id, event) %>%
    summarise(n = sum(n_significant), .groups = "drop") %>%
    mutate(condition_id = factor(condition_id, levels = levels))
  data$label_colour <- tile_label_colour(data$n)
  ggplot(data, aes(event, condition_id, fill = n)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_text(aes(label = scales::comma(n), colour = label_colour),
              size = label_size * 0.85, family = font) +
    scale_fill_viridis_c(trans = "log1p", breaks = c(0, 10, 100, 1000),
                         labels = scales::comma, name = "called events\n(count, log1p)") +
    scale_colour_identity() +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(14, "mm"), barwidth = unit(2, "mm"))) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "right", axis.text.y = element_text(size = 5.5))
}

# Class share of the called events per edit, with the total at the bar end.
panel_event_shares <- function(counts, order_down, event_colours) {
  data <- counts %>%
    group_by(condition_id) %>%
    mutate(total = sum(n_significant), share = n_significant / total) %>%
    ungroup() %>%
    filter(total > 0) %>%
    mutate(condition_id = order_down(condition_id))
  totals <- data %>% distinct(condition_id, total)
  ggplot(data, aes(share, condition_id, fill = event)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(share >= 0.12, sprintf("%.0f", 100 * share), "")),
              position = position_stack(vjust = 0.5), size = label_size * 0.75,
              family = font, colour = "white") +
    geom_text(data = totals,
              aes(x = 1.02, y = condition_id,
                  label = sprintf("n = %s", scales::comma(total))),
              inherit.aes = FALSE, hjust = 0, size = label_size, family = font) +
    scale_fill_manual(values = event_colours, name = NULL) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       limits = c(0, 1.45), expand = c(0, 0)) +
    labs(x = "share of called events (percent)", y = NULL) +
    print_theme +
    theme(legend.position = "right", axis.text.y = element_text(size = 5.5)) +
    guides(fill = guide_legend(ncol = 1))
}

# Sashimi plots exist as rmats2sashimiplot rasters, one per called event. The
# choice is literature A3SS events, preferred genes and edits first, then the
# strongest deltaPSI, one per gene.
sashimi_catalogue <- function(sashimi_dir) {
  paths <- list.files(sashimi_dir, pattern = "\\.png$", recursive = TRUE,
                      full.names = TRUE)
  if (length(paths) == 0) return(tibble(path = character(), gene = character(),
                                        condition_id = character(), event = character()))
  tibble(path = paths) %>%
    mutate(contrast = basename(dirname(dirname(dirname(path)))),
           condition_id = sub("_vs_.*$", "", contrast),
           event = sub("_plots$", "", basename(dirname(dirname(path)))),
           gene = sub("^[0-9]+_(.+?)_chr[0-9A-Za-z]+_[0-9]+.*$", "\\1", basename(path)))
}

# rmats2sashimiplot writes a PDF beside each PNG. The figure embeds the raster;
# the PDFs are copied next to the figures so the assembler can place the vector.
copy_sashimi_vectors <- function(chosen, directory) {
  if (nrow(chosen) == 0) return(character())
  sources <- sub("\\.png$", ".pdf", chosen$path)
  targets <- file.path(directory, sprintf("sashimi_%s_%s_%s.pdf", chosen$gene,
                                          chosen$condition_id, chosen$event))
  keep <- file.exists(sources)
  file.copy(sources[keep], targets[keep], overwrite = TRUE)
  targets[keep]
}

choose_sashimi <- function(sashimi_dir, calls, literature_symbols, prefer_edits,
                           prefer_genes, n, event = "A3SS", exclude = NULL) {
  strength <- calls %>%
    filter(event == !!event) %>%
    group_by(condition_id, gene) %>%
    summarise(delta_psi = max(abs(delta_psi)), .groups = "drop")
  sashimi_catalogue(sashimi_dir) %>%
    filter(event == !!event, toupper(gene) %in% literature_symbols,
           !path %in% exclude) %>%
    left_join(strength, by = c("condition_id", "gene")) %>%
    mutate(gene_rank = match(gene, prefer_genes),
           edit_rank = match(condition_id, prefer_edits)) %>%
    arrange(is.na(gene_rank), gene_rank, is.na(edit_rank), edit_rank,
            desc(delta_psi)) %>%
    distinct(gene, .keep_all = TRUE) %>%
    head(n)
}

# The rmats2sashimiplot raster carries a long title and a blank band between
# the coverage and the transcript models. Rows that are white beyond `gap`
# pixels are collapsed, and the title block at the top is dropped.
crop_white <- function(image, gap = 6, white = 0.97) {
  channels <- min(3, dim(image)[3])
  content <- apply(image[, , seq_len(channels), drop = FALSE], c(1, 2),
                   function(pixel) any(pixel < white))
  rows <- rowSums(content) > 0
  runs <- rle(rows)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1
  # The first block of content, if it sits in the top tenth, is the title.
  first <- which(runs$values)[1]
  if (!is.na(first) && ends[first] < 0.12 * length(rows)) {
    rows[starts[first]:ends[first]] <- FALSE
    runs <- rle(rows)
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1
  }
  keep <- unlist(lapply(seq_along(runs$lengths), function(i) {
    span <- starts[i]:ends[i]
    if (runs$values[i]) span else head(span, gap)
  }))
  columns <- which(colSums(content[keep, , drop = FALSE]) > 0)
  column_span <- max(1, min(columns) - gap):min(ncol(content), max(columns) + gap)
  image[keep, column_span, , drop = FALSE]
}

sashimi_panel <- function(path, title) {
  image <- crop_white(png::readPNG(path))
  ggplot() +
    annotation_custom(grid::rasterGrob(image, interpolate = TRUE)) +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(size = 7, family = font, hjust = 0.5,
                                    margin = margin(b = 1)),
          plot.margin = margin(2, 2, 2, 2))
}

sashimi_panels <- function(chosen) {
  if (nrow(chosen) == 0) return(list(placeholder_panel("sashimi plots\nnot available")))
  lapply(seq_len(nrow(chosen)), function(i) {
    sashimi_panel(chosen$path[i],
                  sprintf("%s, %s, %s", chosen$gene[i], chosen$condition_id[i],
                          chosen$event[i]))
  })
}

# Wrapped as one element, so the assembled figure tags the group once.
sashimi_column <- function(chosen) {
  wrap_elements(full = wrap_plots(sashimi_panels(chosen), ncol = 1))
}

sashimi_row <- function(chosen) {
  wrap_elements(full = wrap_plots(sashimi_panels(chosen), nrow = 1))
}

# Literature genes against edits, with a bubble per edit above for the number
# of called events and the commonest class.
# One class only: deltaPSI means more inclusion of the long form for an A3SS
# event and more exon inclusion for a skipped exon, so a scale over several
# classes has no single reading.
panel_literature_heatmap <- function(gene_calls, calls, literature_symbols,
                                     order_along, ramp, event_colours,
                                     klass = "A3SS", min_edits = 1) {
  literature_calls <- gene_calls %>%
    filter(event == klass, toupper(gene) %in% literature_symbols) %>%
    mutate(condition_id = order_along(condition_id))
  # Genes called in a single edit are left to the tables, for the row height.
  gene_order <- literature_calls %>%
    group_by(gene) %>%
    summarise(edits = n(), strength = max(abs(delta_psi)), .groups = "drop") %>%
    filter(edits >= min_edits) %>%
    arrange(edits, strength) %>%
    pull(gene)
  literature_calls <- literature_calls %>% filter(gene %in% gene_order)
  # Capped below the largest call, so the typical 0.1 to 0.2 calls keep colour.
  limit <- as.numeric(quantile(abs(literature_calls$delta_psi), 0.9))
  heat <- literature_calls %>%
    mutate(gene = factor(gene, levels = gene_order)) %>%
    complete(condition_id, gene) %>%
    ggplot(aes(condition_id, gene, fill = delta_psi)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = ramp[["dpsi_low"]], mid = ramp[["dpsi_mid"]],
                         high = ramp[["dpsi_high"]], midpoint = 0,
                         na.value = "grey93", limits = c(-1, 1) * limit,
                         oob = scales::squish,
                         name = sprintf("%s deltaPSI (PSI),\nedit minus control,\n+ more of the long form", klass)) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = "literature misspliced gene") +
    guides(fill = guide_colourbar(barheight = unit(10, "mm"),
                                  barwidth = unit(2, "mm"))) +
    print_theme + tile_axes + rotated_x +
    theme(axis.text.y = element_text(size = 4.5), axis.text.x = element_text(size = 5))

  bubbles <- calls %>%
    count(condition_id, event) %>%
    group_by(condition_id) %>%
    summarise(events = sum(n), commonest = event[which.max(n)], .groups = "drop") %>%
    mutate(condition_id = order_along(condition_id)) %>%
    ggplot(aes(condition_id, 1)) +
    geom_point(aes(size = events, colour = commonest)) +
    scale_size(trans = "log10", range = c(0.5, 3), breaks = c(10, 100, 1000),
               name = "called events\n(count)") +
    scale_colour_manual(values = event_colours, name = "commonest class",
                        drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme +
    theme(axis.text = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), plot.margin = margin(0, 3, 0, 3)) +
    guides(colour = guide_legend(override.aes = list(size = 2)))

  wrap_elements(full = (bubbles / heat) +
                  plot_layout(heights = c(1, 14), guides = "collect") &
                  theme(legend.position = "right"))
}

# Literature genes by edit, each cell a pie of the classes called there and a
# bar of the edit's whole called set above. The pie fills its cell, so it is a
# circle only where the grid happens to be square.
#
# One wedge is one class. The radius grows with the events in the cell, between
# a floor that keeps a single event visible and the cell edge.
pie_wedges <- function(cells, n_points = 18) {
  pieces <- lapply(seq_len(nrow(cells)), function(i) {
    row <- cells[i, ]
    angles <- seq(2 * pi * row$start, 2 * pi * row$end, length.out = n_points)
    tibble(id = i, class = row$class,
           x = c(row$x, row$x + row$radius * sin(angles)),
           y = c(row$y, row$y + row$radius * cos(angles)))
  })
  bind_rows(pieces)
}

panel_literature_classes <- function(calls, literature_symbols, order_along,
                                     event_colours, event_levels,
                                     min_edits = 1) {
  edit_levels <- levels(order_along(character(0)))
  per_cell <- calls %>%
    filter(toupper(gene) %in% literature_symbols, condition_id %in% edit_levels) %>%
    count(condition_id, gene, event, name = "events")
  gene_order <- per_cell %>%
    group_by(gene) %>%
    summarise(edits = n_distinct(condition_id), events = sum(events),
              .groups = "drop") %>%
    filter(edits >= min_edits) %>%
    arrange(edits, events) %>%
    pull(gene)
  per_cell <- per_cell %>%
    filter(gene %in% gene_order) %>%
    mutate(gene = factor(gene, levels = gene_order),
           event = factor(event, levels = event_levels))
  totals <- per_cell %>%
    group_by(condition_id, gene) %>%
    summarise(total = sum(events), .groups = "drop")
  largest <- max(totals$total)
  cells <- per_cell %>%
    left_join(totals, by = c("condition_id", "gene")) %>%
    arrange(condition_id, gene, event) %>%
    group_by(condition_id, gene) %>%
    mutate(end = cumsum(events) / total, start = end - events / total) %>%
    ungroup() %>%
    transmute(x = match(condition_id, edit_levels), y = as.integer(gene),
              class = event, start, end,
              radius = 0.26 + 0.16 * sqrt(total / largest))
  wedges <- pie_wedges(as.data.frame(cells))

  grid <- expand_grid(x = seq_along(edit_levels), y = seq_along(gene_order))
  heat <- ggplot() +
    geom_tile(data = grid, aes(x, y), fill = "grey97", colour = "white",
              linewidth = 0.25, alpha = 0.55) +
    geom_polygon(data = wedges, aes(x, y, group = id, fill = class),
                 colour = NA) +
    scale_fill_manual(values = event_colours, drop = FALSE,
                      name = "class of the\ncalled events") +
    scale_x_continuous(breaks = seq_along(edit_levels), labels = edit_levels,
                       expand = c(0, 0)) +
    scale_y_continuous(breaks = seq_along(gene_order), labels = gene_order,
                       expand = c(0, 0)) +
    labs(x = NULL, y = "literature misspliced gene") +
    print_theme + tile_axes + rotated_x +
    theme(axis.text.y = element_text(size = 4.5),
          axis.text.x = element_text(size = 5))

  per_edit <- calls %>%
    filter(condition_id %in% edit_levels) %>%
    count(condition_id, name = "events") %>%
    mutate(x = match(condition_id, edit_levels))
  bars <- ggplot(per_edit, aes(x, events)) +
    geom_col(width = 0.75, fill = "grey45") +
    geom_text(aes(label = scales::comma(events)), hjust = -0.15, angle = 90,
              size = label_size * 0.7, family = font) +
    scale_x_continuous(limits = c(0.5, length(edit_levels) + 0.5),
                       expand = c(0, 0)) +
    scale_y_continuous(trans = pseudo_log, breaks = c(0, 10, 1000),
                       labels = scales::comma, position = "right",
                       expand = expansion(mult = c(0, 0.75))) +
    labs(x = NULL, y = "called events\n(count, pseudo-log)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), axis.text.y = element_text(size = 4.5),
          axis.title.y = element_text(size = 5), plot.margin = margin(0, 3, 0, 3))

  wrap_elements(full = (bars / heat) +
                  plot_layout(heights = c(1, 5), guides = "collect") &
                  theme(legend.position = "right",
                        legend.box.spacing = unit(1, "pt"),
                        legend.margin = margin(0, 0, 0, 0)))
}

# Events of each edit shared with the published cohorts, one class.
panel_cohort_sharing <- function(pairs, klass, order_down, q) {
  data <- pairs %>%
    filter(class == klass) %>%
    mutate(fdr = p.adjust(p_hypergeometric, method = "BH")) %>%
    filter(kind == "edit against cohort") %>%
    mutate(edit = ifelse(a %in% levels(order_down(a)), a, b),
           cohort = ifelse(edit == a, b, a)) %>%
    filter(edit %in% levels(order_down(edit))) %>%
    mutate(edit = order_down(edit),
           # An empty set on either side has no overlap to draw.
           empty = is.na(overlap_coefficient) | n_a == 0 | n_b == 0,
           significant = !empty & fdr < q)
  ggplot(data, aes(cohort, edit, fill = overlap_coefficient)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_tile(data = data %>% filter(significant), fill = NA, colour = "black",
              linewidth = 0.5) +
    geom_text(aes(label = ifelse(!empty & n_shared > 0, n_shared, "")), size = 1.9,
              family = font, colour = "grey15") +
    scale_fill_gradient(low = "grey97", high = "#1f6f8b", limits = c(0, NA),
                        na.value = "white",
                        name = sprintf("%s events shared over\nthe smaller set (fraction)",
                                       ifelse(klass == "joint", "all", klass))) +
    labs(x = "cohort, SF3B1 change", y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(18, "mm"),
                                  title.position = "top")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom")
}


# The called sets as an UpSet: one bar per intersection of edits, split by
# whether the event sits in a literature gene, the dots below naming the edits.
# The bar on the right is each edit's whole called set. Events are keyed with
# their class, so two classes cannot collide on one coordinate string.
panel_upset <- function(calls, order_down, literature_symbols,
                        literature_colours, n_intersections = 16) {
  edit_levels <- levels(order_down(character(0)))
  events <- calls %>%
    filter(condition_id %in% edit_levels) %>%
    mutate(event_id = paste(event, key))
  in_literature <- events %>%
    group_by(event_id) %>%
    summarise(literature = ifelse(any(toupper(gene) %in% literature_symbols),
                                  "literature", "other"), .groups = "drop")
  signature_of <- vapply(split(events$condition_id, events$event_id),
                         function(edits) paste(sort(unique(edits)), collapse = "&"),
                         character(1))
  per_event <- tibble(event_id = names(signature_of),
                      signature = unname(signature_of)) %>%
    left_join(in_literature, by = "event_id")
  sizes <- per_event %>%
    count(signature, name = "events") %>%
    arrange(desc(events)) %>%
    head(n_intersections) %>%
    mutate(rank = row_number())
  bar_data <- per_event %>%
    semi_join(sizes, by = "signature") %>%
    count(signature, literature, name = "n") %>%
    left_join(sizes, by = "signature")
  members <- sizes %>%
    mutate(condition_id = strsplit(signature, "&", fixed = TRUE)) %>%
    unnest(condition_id) %>%
    mutate(condition_id = order_down(condition_id))
  spans <- members %>%
    group_by(rank) %>%
    summarise(low = min(as.integer(condition_id)),
              high = max(as.integer(condition_id)), .groups = "drop")
  background <- expand_grid(rank = sizes$rank,
                            condition_id = factor(edit_levels, levels = edit_levels))
  set_sizes <- events %>%
    distinct(condition_id, event_id) %>%
    count(condition_id, name = "events") %>%
    mutate(condition_id = order_down(condition_id))

  bars <- ggplot(bar_data, aes(factor(rank), n, fill = literature)) +
    geom_col(width = 0.75) +
    geom_text(data = sizes, aes(factor(rank), events, label = scales::comma(events)),
              inherit.aes = FALSE, hjust = -0.15, angle = 90,
              size = label_size * 0.7, family = font) +
    scale_fill_manual(values = literature_colours, name = NULL) +
    scale_y_continuous(trans = pseudo_log, breaks = c(0, 10, 1000),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 0.6))) +
    labs(x = NULL, y = "events in the intersection\n(count, pseudo-log)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), axis.title.y = element_text(size = 5),
          legend.position = "top", legend.box.spacing = unit(1, "pt"),
          plot.margin = margin(3, 3, 0, 3))

  matrix_panel <- ggplot() +
    geom_point(data = background, aes(factor(rank), condition_id),
               colour = "grey88", size = 0.9) +
    geom_segment(data = spans, aes(x = factor(rank), xend = factor(rank),
                                   y = low, yend = high), colour = "grey25",
                 linewidth = 0.35) +
    geom_point(data = members, aes(factor(rank), condition_id), colour = "grey25",
               size = 0.9) +
    labs(x = "intersection of edits, largest first", y = NULL) +
    print_theme +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_blank(), axis.text.y = element_text(size = 5),
          plot.margin = margin(0, 3, 3, 3))

  totals <- ggplot(set_sizes, aes(events, condition_id)) +
    geom_col(width = 0.7, fill = "grey45") +
    scale_x_continuous(trans = pseudo_log, breaks = c(0, 100),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 0.15))) +
    labs(x = "events called\n(count, pseudo-log)", y = NULL) +
    print_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), axis.title.x = element_text(size = 5),
          axis.text.x = element_text(size = 4.5),
          plot.margin = margin(0, 3, 3, 0))

  wrap_elements(full = ((bars / matrix_panel) + plot_layout(heights = c(1.1, 1.6)) |
                          (plot_spacer() / totals) + plot_layout(heights = c(1.1, 1.6))) +
                  plot_layout(widths = c(3.4, 1)))
}

# Figure 4 ---------------------------------------------------------------

# A set size that has to fit inside a tile: thousands become 4.9k.
compact_count <- function(x) {
  ifelse(is.na(x), "",
         ifelse(x >= 1000, sprintf("%.1fk", x / 1000), scales::comma(x)))
}

# Pairwise similarity of the called event sets between edits, clustered.
#
# One colour scale, two readouts: the similarity is printed below the diagonal
# and the shared event count above it. The diagonal is the edit against itself,
# so it sits at one and carries the size of its own called set.
panel_jaccard <- function(sharing, column, q, legend) {
  pooled <- sharing %>% filter(event == "all")
  edits <- sort(unique(c(pooled$edit_a, pooled$edit_b)))
  fill_matrix <- function(values) {
    out <- matrix(NA_real_, length(edits), length(edits),
                  dimnames = list(edits, edits))
    out[cbind(pooled$edit_a, pooled$edit_b)] <- values
    out[cbind(pooled$edit_b, pooled$edit_a)] <- values
    out
  }
  similarity <- fill_matrix(pooled[[column]])
  shared <- fill_matrix(pooled$n_shared)
  own_size <- c(setNames(pooled$n_a, pooled$edit_a),
                setNames(pooled$n_b, pooled$edit_b))
  own_size <- own_size[!duplicated(names(own_size))][edits]

  filled <- similarity
  filled[is.na(filled)] <- 0
  diag(filled) <- 1
  tree <- hclust(as.dist(1 - filled), method = "average")
  order <- tree$labels[tree$order]
  # Both orientations of each pair, once: a repeated row would draw every
  # label of that cell again and thicken the text.
  significant <- pooled %>%
    filter(q_value <= q) %>%
    transmute(edit_a, edit_b) %>%
    bind_rows(pooled %>% filter(q_value <= q) %>%
                transmute(edit_a = edit_b, edit_b = edit_a)) %>%
    distinct()

  as_long <- function(matrix_values, value_name) {
    as.data.frame(as.table(matrix_values)) %>%
      rename(edit_a = Var1, edit_b = Var2, !!value_name := Freq)
  }
  data <- as_long(similarity, "value") %>%
    left_join(as_long(shared, "shared"), by = c("edit_a", "edit_b")) %>%
    mutate(across(c(edit_a, edit_b), ~ factor(as.character(.x), levels = order)),
           row = as.integer(edit_b), column = as.integer(edit_a),
           # The diagonal is a set against itself: identical, and worth the
           # scale's top colour rather than a hole in the matrix.
           value = ifelse(row == column, 1, value),
           label = dplyr::case_when(
             row == column ~ compact_count(own_size[as.character(edit_a)]),
             # Below 0.01 the two decimals only say "almost nothing shared".
             row > column ~ ifelse(is.na(value) | value < 0.01, "",
                                   sub("^0", "", sprintf("%.2f", value))),
             TRUE ~ ifelse(is.na(shared) | shared == 0, "",
                           scales::comma(shared)))) %>%
    left_join(significant %>% mutate(significant = TRUE),
              by = c("edit_a", "edit_b")) %>%
    mutate(significant = coalesce(significant, FALSE))

  ggplot(data, aes(edit_a, edit_b, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_tile(data = data %>% filter(significant), fill = NA, colour = "grey20",
              linewidth = 0.35) +
    geom_text(aes(label = label, colour = tile_label_colour(value, identity, c(0, 1))),
              size = label_size * 0.65, family = font) +
    scale_fill_viridis_c(name = legend, na.value = "grey93", limits = c(0, 1)) +
    scale_colour_identity() +
    labs(x = NULL, y = NULL) +
    coord_fixed() +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(24, "mm"),
                                  title.position = "top")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"),
          axis.text = element_text(size = 5))
}

# Where the gained acceptor sits relative to the lost one, per edit.
panel_shift_direction <- function(direction, order_down, ramp, min_shift, max_shift) {
  long <- direction %>%
    transmute(condition_id,
              `upstream, novel` = window_upstream_novel,
              `upstream, annotated` = window_upstream - window_upstream_novel,
              `downstream, annotated` = window_downstream - window_downstream_novel,
              `downstream, novel` = window_downstream_novel) %>%
    pivot_longer(-condition_id, names_to = "gain", values_to = "events") %>%
    mutate(gain = factor(gain, levels = c("upstream, novel", "upstream, annotated",
                                          "downstream, annotated", "downstream, novel")),
           condition_id = order_down(condition_id))
  fills <- c(`upstream, novel` = ramp[["dpsi_low"]],
             `upstream, annotated` = lighter(ramp[["dpsi_low"]], 0.55),
             `downstream, annotated` = lighter(ramp[["dpsi_high"]], 0.55),
             `downstream, novel` = ramp[["dpsi_high"]])
  totals <- long %>% group_by(condition_id) %>% summarise(events = sum(events), .groups = "drop")
  ggplot(long, aes(events, condition_id, fill = gain)) +
    geom_col(width = 0.75) +
    geom_text(data = totals,
              aes(x = events, y = condition_id, label = ifelse(events > 0, events, "")),
              inherit.aes = FALSE, hjust = -0.2, size = label_size * 0.85, family = font) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    scale_fill_manual(values = fills, name = "gained acceptor") +
    labs(x = sprintf("A3SS events shifted %d to %d nt (count)", min_shift, max_shift),
         y = NULL) +
    print_theme +
    theme(legend.position = "bottom") +
    guides(fill = guide_legend(ncol = 2, title.position = "top"))
}

structure_group_colours <- c(`HEAT 4-8` = "#6f42a3", `other` = "#b5700a")

# Each modelled edit against the RNA and the SF3b partners.
panel_structure_distances <- function(placement, order_down) {
  targets <- c(branch_point_A = "branch point A", pre_mrna_A = "pre-mRNA",
               u2_snrna_A = "U2 snRNA", phf5a_bound = "PHF5A")
  data <- placement %>%
    filter(as.logical(modelled_bound), condition_id %in% levels(order_down(condition_id))) %>%
    transmute(condition_id, heat = ifelse(as.logical(heat_4_8), "HEAT 4-8", "other"),
              across(all_of(names(targets)), as.numeric)) %>%
    pivot_longer(all_of(names(targets)), names_to = "target", values_to = "distance") %>%
    mutate(target = factor(targets[target], levels = targets),
           condition_id = order_down(condition_id))
  ggplot(data, aes(distance, condition_id, colour = heat)) +
    geom_vline(xintercept = c(4.5, 8), linetype = "dashed", linewidth = 0.25,
               colour = "grey60") +
    geom_point(size = 1.3) +
    geom_text(aes(label = sprintf("%.0f", distance)), hjust = -0.35,
              size = label_size * 0.8, family = font, colour = "grey25") +
    facet_wrap(~ target, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = structure_group_colours, name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.18))) +
    labs(x = "nearest atom distance in PDB 9K1R (Angstrom)", y = NULL) +
    print_theme + square +
    theme(legend.position = "bottom", panel.spacing = unit(4, "pt"))
}


# Supplementary figures ---------------------------------------------------

panel_allele_agreement <- function(alleles, consequence_colours) {
  ggplot(alleles, aes(editing_eff, 100 * alt_fraction)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60",
                linewidth = 0.25) +
    geom_point(aes(colour = consequence), size = 1.2, alpha = 0.85) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_x_continuous(limits = c(0, 100)) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "edited alleles in gDNA (percent)",
         y = "edited allele in RNA reads at the site (percent)") +
    print_theme + square +
    theme(legend.position = "bottom")
}

panel_counts_scatter <- function(per_edit, consequence_colours) {
  data <- per_edit %>% mutate(dge_genes = dge_up + dge_down)
  ggplot(data, aes(dge_genes, events)) +
    geom_point(aes(colour = consequence, size = editing), alpha = 0.9) +
    ggrepel::geom_text_repel(data = data, aes(label = condition_id),
                             size = label_size * 0.9, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = 0.45,
                             force = 3, segment.colour = "grey50",
                             segment.size = 0.25, seed = 1, show.legend = FALSE) +
    corner_text(spearman_label(data$dge_genes, data$events)) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_size_continuous(range = c(0.8, 3), name = "edited alleles\nin gDNA (percent)") +
    scale_x_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    scale_y_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    labs(x = "DE genes (count, log1p)",
         y = "called events (count, log1p)") +
    print_theme + square +
    theme(legend.position = "right")
}

# Per gene, both readouts on the same edit. Rasterised: thousands of points.
# The literature genes are drawn last so they are not buried.
panel_gene_concordance <- function(joint, order_along, literature_symbols,
                                   literature_colours, min_genes, ncol = 4) {
  shown_edits <- joint %>%
    count(condition_id) %>%
    filter(n >= min_genes) %>%
    pull(condition_id)
  data <- joint %>%
    filter(condition_id %in% shown_edits) %>%
    mutate(condition_id = factor(condition_id,
                                 levels = intersect(levels(order_along(condition_id)),
                                                    shown_edits)),
           literature = ifelse(toupper(gene) %in% literature_symbols,
                               "literature", "other"))
  agreement <- data %>%
    group_by(condition_id) %>%
    summarise(label = sprintf("n = %d\n%.0f%% same sign", n(),
                              100 * mean(sign(logFC) == sign(delta_psi))),
              .groups = "drop")
  ggplot(data, aes(delta_psi, logFC)) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.2) +
    geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.2) +
    ggrastr::rasterise(
      geom_point(data = filter(data, literature == "other"),
                 aes(colour = literature), size = 0.3, alpha = 0.35),
      dpi = 300) +
    geom_point(data = filter(data, literature == "literature"),
               aes(colour = literature), size = 0.6, alpha = 0.9) +
    geom_text(data = agreement, aes(x = -Inf, y = Inf, label = label),
              hjust = -0.05, vjust = 1.2, size = label_size * 0.8, family = font) +
    facet_wrap(~ condition_id, ncol = ncol) +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5),
                       expand = expansion(mult = 0.12)) +
    scale_colour_manual(values = literature_colours, name = NULL) +
    labs(x = "deltaPSI of the strongest called event (PSI)",
         y = "expression fold change (log2)") +
    print_theme + square +
    theme(legend.position = "bottom", panel.spacing = unit(2, "pt"),
          legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(override.aes = list(size = 1.4, alpha = 1)))
}

# Genes called by both platforms that move the same way. Almost every edit
# sits at one, so the count behind each value carries the panel rather than
# the bar length.
panel_sign_agreement <- function(signs, edit_levels) {
  data <- signs %>%
    filter(condition_id %in% edit_levels, !is.na(fraction_same_sign)) %>%
    mutate(condition_id = stats::reorder(condition_id, genes_called_both))
  ggplot(data, aes(fraction_same_sign, condition_id)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3,
               colour = "grey55") +
    geom_point(aes(size = genes_called_both), colour = "grey25") +
    geom_text(aes(label = genes_called_both), hjust = -0.8,
              size = label_size * 0.85, family = font) +
    scale_size_continuous(trans = "log10", range = c(0.6, 2.6),
                          breaks = c(10, 100), name = "genes called\non both (count)") +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       limits = c(0, 1.45), expand = c(0, 0)) +
    labs(x = "genes moving the same way in both (percent)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom")
}

# The calibration grid at the configured deltaPSI; one psi floor per table.
calibration_slice <- function(calibration, min_delta_psi) {
  floors <- unique(calibration$psi_floor)
  calibration %>%
    filter(min_delta_psi == !!min_delta_psi, psi_floor == max(floors)) %>%
    group_by(contrast, min_reads_per_replicate) %>%
    summarise(calls = sum(n_significant), .groups = "drop")
}

panel_false_rate <- function(calibration, control_contrast, edit_levels,
                             consequence_of, consequence_colours, min_delta_psi,
                             min_reads) {
  totals <- calibration_slice(calibration, min_delta_psi)
  null <- totals %>%
    filter(contrast %in% control_contrast) %>%
    select(min_reads_per_replicate, null = calls)
  data <- totals %>%
    mutate(condition_id = sub("_vs_.*$", "", contrast)) %>%
    filter(condition_id %in% edit_levels) %>%
    inner_join(null, by = "min_reads_per_replicate") %>%
    mutate(false_rate = ifelse(calls > 0, 100 * null / calls, NA_real_),
           condition_id = factor(condition_id, levels = rev(edit_levels)),
           threshold = factor(min_reads_per_replicate))
  chosen <- data %>% filter(min_reads_per_replicate == min_reads)
  ggplot(data, aes(threshold, condition_id, fill = false_rate)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_tile(data = chosen, fill = NA, colour = "black", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(false_rate), "", sprintf("%.0f", false_rate)),
                  colour = !is.na(false_rate) & false_rate > 20),
              size = label_size * 0.85, family = font) +
    scale_fill_viridis_c(trans = "log1p", breaks = c(0, 5, 25, 100, 400),
                         na.value = "grey93", direction = -1,
                         name = "control calls over\nedit calls (percent, log1p)") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    labs(x = "minimum reads per replicate (count)", y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(18, "mm"),
                                  title.position = "top")) +
    print_theme + tile_axes +
    theme(legend.position = "bottom")
}

panel_null_curve <- function(calibration, control_contrast, min_reads) {
  floors <- unique(calibration$psi_floor)
  data <- calibration %>%
    filter(contrast %in% control_contrast, psi_floor == max(floors)) %>%
    group_by(min_delta_psi, min_reads_per_replicate) %>%
    summarise(calls = sum(n_significant), .groups = "drop")
  ggplot(data, aes(min_reads_per_replicate, calls,
                   colour = factor(min_delta_psi), group = min_delta_psi)) +
    geom_vline(xintercept = min_reads, linetype = "dashed", linewidth = 0.25,
               colour = "grey50") +
    geom_line(linewidth = 0.4) +
    geom_point(size = 1) +
    scale_colour_viridis_d(name = "|deltaPSI| threshold (PSI)", end = 0.9) +
    scale_y_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    labs(x = "minimum reads per replicate (count)",
         y = "calls, control against control (count, log1p)") +
    print_theme + square +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, title.position = "top"))
}

# The design and the analysis steps as boxes: the libraries, then one column
# per readout. The two columns are kept apart so their text cannot meet.
panel_pipeline_schematic <- function() {
  left <- 0.85
  right <- 2.15
  boxes <- tibble(
    x = c(1.5, 1.5, left, left, right, right),
    y = c(4, 3, 2, 1, 2, 1),
    half_width = c(0.9, 0.9, 0.58, 0.58, 0.58, 0.58),
    label = c("16 edits and 2 intergenic controls\none clone each, 3 replicates",
              "53 of 54 libraries, stranded total RNA\nSTAR two pass, one BAM per library",
              "rMATS-turbo\nfixed event set, PSI",
              "BH per class, FDR 0.05\n|deltaPSI| >= 0.1\n>= 20 reads per replicate",
              "gene counts\nSTAR GeneCounts",
              "edgeR quasi-likelihood, FDR 0.05\nblocked on preparation plate\none library per condition and plate"))
  half_height <- 0.32
  arrows <- tibble(
    x = c(1.5, 1.2, 1.8, left, right), y = c(4, 3, 3, 2, 2) - half_height,
    xend = c(1.5, left, right, left, right), yend = c(3, 2, 2, 1, 1) + half_height)
  # Named beside the arrow that drops one library, which is where 54 becomes 53.
  steps <- tibble(x = 1.56, y = 3.5, label = "QC: one library dropped,\nlow yield")
  ggplot() +
    geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
                 linewidth = 0.3, colour = "grey40",
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    geom_rect(data = boxes,
              aes(xmin = x - half_width, xmax = x + half_width,
                  ymin = y - half_height, ymax = y + half_height),
              fill = "grey96", colour = "grey40", linewidth = 0.3) +
    geom_text(data = boxes, aes(x, y, label = label), size = 1.55, family = font,
              lineheight = 0.95) +
    geom_text(data = steps, aes(x, y, label = label), hjust = 0,
              size = label_size * 0.8, family = font, colour = "grey30",
              lineheight = 0.95) +
    annotate("text", x = c(left, right), y = 2.55,
             label = c("splicing", "expression"), size = label_size * 0.9,
             family = font, colour = "grey30") +
    scale_x_continuous(limits = c(0.2, 2.8)) +
    scale_y_continuous(limits = c(0.55, 4.45)) +
    theme_void() +
    theme(plot.margin = margin(3, 3, 3, 3))
}

# Share of the A3SS calls whose gained acceptor is upstream, and in the window.
panel_window_fraction <- function(direction, order_down, min_shift, max_shift) {
  data <- direction %>%
    filter(called > 0) %>%
    transmute(condition_id, called,
              upstream = upstream / called,
              window = (window_upstream + window_downstream) / called) %>%
    pivot_longer(c(upstream, window), names_to = "measure", values_to = "fraction") %>%
    mutate(measure = factor(measure, levels = c("upstream", "window"),
                            labels = c("gained acceptor upstream",
                                       sprintf("shift of %d to %d nt", min_shift, max_shift))),
           condition_id = order_down(condition_id))
  totals <- data %>% distinct(condition_id, called)
  ggplot(data, aes(fraction, condition_id)) +
    geom_line(aes(group = condition_id), colour = "grey85", linewidth = 0.3) +
    geom_point(aes(colour = measure, shape = measure), size = 1.4) +
    geom_text(aes(label = sprintf("%.0f", 100 * fraction), colour = measure,
                  hjust = ifelse(measure == levels(measure)[1], -0.5, 1.5)),
              size = label_size * 0.75, family = font, show.legend = FALSE) +
    geom_text(data = totals, aes(x = 1.06, y = condition_id, label = called),
              hjust = 0, size = label_size, family = font) +

    scale_colour_manual(values = c("#08519c", "#d94801"), name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       limits = c(-0.16, 1.3), expand = c(0, 0)) +
    labs(x = "share of called A3SS events (percent)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
}

# Every modelled residue's distance to the branch point A, edits marked, with
# the stretches that line each RNA marked underneath. The track is drawn only
# when the background table carries the per residue distances.
panel_branch_point_along <- function(background, placement, heat, consequence_colours,
                                     contact_A = 4.5) {
  edits <- placement %>%
    filter(as.logical(modelled_bound)) %>%
    transmute(condition_id, position = as.numeric(position),
              branch_point_A = as.numeric(branch_point_A), consequence)
  heat_label <- sprintf("HEAT 4-8 (%d-%d)", heat[1], heat[2])
  tracks <- c(pre_mrna_A = "pre-mRNA", u2_snrna_A = "U2 snRNA")
  present <- intersect(names(tracks), names(background))
  floor_y <- -0.09 * max(background$branch_point_A, na.rm = TRUE)
  contacts <- if (length(present)) {
    background %>%
      select(position, all_of(present)) %>%
      pivot_longer(all_of(present), names_to = "target", values_to = "distance") %>%
      filter(!is.na(distance), distance <= contact_A) %>%
      mutate(target = factor(tracks[target], levels = unname(tracks)),
             y = floor_y * (as.integer(target) * 0.55 + 0.6))
  } else {
    NULL
  }
  figure <- ggplot(background, aes(position, branch_point_A)) +
    geom_rect(data = tibble(xmin = heat[1], xmax = heat[2]), inherit.aes = FALSE,
              aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = heat_label)) +
    scale_fill_manual(values = setNames("grey90", heat_label), name = NULL) +
    geom_line(colour = "grey55", linewidth = 0.3) +
    geom_point(data = edits, aes(colour = consequence), size = 1.6) +
    repel_label(edits, aes(label = condition_id), size = 1.9) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    labs(x = "residue in SF3B1", y = "distance to the branch point A (Angstrom)") +
    print_theme +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"))
  if (!is.null(contacts) && nrow(contacts)) {
    figure <- figure +
      geom_point(data = contacts, aes(position, y, shape = target),
                 inherit.aes = FALSE, size = 0.5, colour = "grey20") +
      scale_shape_manual(values = c(15, 17),
                         name = sprintf("residue within %s Angstrom of", contact_A)) +
      guides(shape = guide_legend(override.aes = list(size = 1.2)))
  }
  figure
}

# The structure panel with the run's readouts under it, all on the residue axis:
# the distance curve and the RNA contacts, then the differentially expressed
# genes and the called events per class at each edit's residue.
#
# An edit outside the modelled stretch keeps its column; the curve is simply
# absent there.
panel_protein_tracks <- function(background, placement, heat, consequence_colours,
                                 per_edit, event_counts, event_colours,
                                 ramp, bar_width = 12) {
  positions <- residue_of(per_edit$condition_id)
  span <- range(c(background$position, positions), na.rm = TRUE)
  x_scale <- scale_x_continuous(limits = span, expand = expansion(mult = 0.01))

  top <- panel_branch_point_along(background, placement, heat, consequence_colours) +
    x_scale +
    labs(x = NULL, y = "branch point A\n(Angstrom)") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), axis.title.y = element_text(size = 5),
          legend.position = "right", legend.box.spacing = unit(1, "pt"),
          plot.margin = margin(3, 3, 0, 3)) +
    guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2),
           colour = guide_legend(order = 3))

  editing <- per_edit %>%
    mutate(position = residue_of(condition_id)) %>%
    filter(!is.na(position), !is.na(editing))
  efficiency <- ggplot(editing, aes(position, editing)) +
    geom_col(width = bar_width, fill = "grey45") +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100),
                       expand = expansion(mult = c(0, 0.05))) +
    x_scale +
    labs(x = NULL, y = "edited\n(percent)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), axis.title.y = element_text(size = 5),
          plot.margin = margin(0, 3, 0, 3))

  expression <- per_edit %>%
    mutate(position = residue_of(condition_id)) %>%
    filter(!is.na(position)) %>%
    transmute(position, up = dge_up, down = dge_down) %>%
    pivot_longer(c(up, down), names_to = "direction", values_to = "genes") %>%
    mutate(direction = factor(direction, levels = c("up", "down")))
  genes <- ggplot(expression, aes(position, genes, fill = direction)) +
    geom_col(width = bar_width) +
    scale_fill_manual(values = c(up = ramp[["dpsi_high"]], down = ramp[["dpsi_low"]]),
                      name = NULL) +
    scale_y_continuous(trans = pseudo_log, breaks = c(0, 1000),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 0.1))) +
    x_scale +
    labs(x = NULL, y = "DE genes\n(count)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), axis.title.y = element_text(size = 5),
          legend.position = "right", legend.box.spacing = unit(1, "pt"),
          plot.margin = margin(0, 3, 0, 3))

  events <- event_counts %>%
    filter(condition_id %in% per_edit$condition_id) %>%
    mutate(position = residue_of(condition_id)) %>%
    filter(!is.na(position)) %>%
    group_by(position, event) %>%
    summarise(n = sum(n_significant), .groups = "drop")
  splicing <- ggplot(events, aes(position, n, fill = event)) +
    geom_col(width = bar_width) +
    scale_fill_manual(values = event_colours, name = NULL) +
    scale_y_continuous(trans = pseudo_log, breaks = c(0, 1000),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 0.1))) +
    x_scale +
    labs(x = "residue in SF3B1", y = "events\n(count, log)") +
    print_theme +
    theme(axis.title.y = element_text(size = 5), legend.position = "right",
          legend.box.spacing = unit(1, "pt"), plot.margin = margin(0, 3, 3, 3))

  wrap_elements(full = (top / efficiency / genes / splicing) +
                  plot_layout(heights = c(2.4, 1, 1.2, 1.2)) &
                  theme(legend.justification = "left",
                        legend.key.size = unit(0.35, "lines"),
                        legend.text = element_text(size = 5),
                        legend.title = element_text(size = 5.5)))
}
