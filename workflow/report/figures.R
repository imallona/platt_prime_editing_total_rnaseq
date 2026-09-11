# Panels of the assembled manuscript figures, sourced by assembled_figures.Rmd.
# Every panel returns a ggplot at the print theme, sized for an A4 page.
# The same call rules and palettes as the other reports; nothing is
# recomputed here beyond counting and ordering.

# Nature sizes: 180 mm wide, under 185 mm tall so the caption fits the page.
print_theme <- custom_theme +
  theme(
    text = element_text(size = minor_pt, family = font),
    axis.text = element_text(size = minor_pt),
    axis.title = element_text(size = major_pt),
    legend.text = element_text(size = minor_pt),
    legend.title = element_text(size = major_pt),
    legend.key.size = unit(0.45, "lines"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    strip.text = element_text(size = major_pt),
    plot.title = element_text(size = major_pt),
    plot.subtitle = element_text(size = minor_pt),
    plot.caption = element_text(size = minor_pt),
    axis.ticks.length = unit(1.5, "pt"),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    plot.margin = margin(3, 3, 3, 3)
  )

# Tags in a row above each plot: at the top left corner each one adds a
# column, and in a grid of absolute widths those columns crowd out the free one.
print_tags <- theme(plot.tag = element_text(size = major_pt, face = "bold", family = font,
                                            hjust = 0, margin = margin(b = 1, unit = "mm")),
                    plot.tag.position = "top")

# Every heatmap cell in a figure is this wide and this tall. The layouts set
# the panel areas in absolute units from it, so grids of different shape keep
# the same cell rather than each filling its own slot.
cell_mm <- 4
cells <- function(n) unit(n * cell_mm, "mm")

# Tiles, not a coordinate space, so a line and ticks would only point at the labels.
tile_axes <- theme(axis.line = element_blank(), axis.ticks = element_blank())
rotated_x <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
angled_x <- theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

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
    annotate("text", x = 0.5, y = 0.5, label = text, size = major_mm,
             colour = "grey40", family = font) +
    coord_fixed() +
    theme_void() +
    theme(plot.margin = margin(3, 3, 3, 3))
}

# svglite writes the name of the font it measured the text with, which on a
# machine without Helvetica is a substitute. The alias keeps its metrics and
# writes Helvetica, whichever family the figures were drawn with.
helvetica_svg_fonts <- function() {
  face <- function(weight = "normal", italic = FALSE) {
    list(alias = "Helvetica",
         file = systemfonts::match_fonts(font, weight = weight, italic = italic)$path)
  }
  faces <- list(plain = face(), bold = face("bold"), italic = face(italic = TRUE),
                bolditalic = face("bold", TRUE))
  aliases <- list(sans = faces, Helvetica = faces)
  aliases[[font]] <- faces
  aliases
}

# PDF and SVG for the assembler, PNG for the html. Returns the absolute PNG
# path: pandoc runs from the Rmd's own directory, so a path relative to the
# repository root or to the page reaches nothing and the image is dropped.
save_figure <- function(figure, name, directory, width, height) {
  base <- file.path(directory, name)
  ggsave(paste0(base, ".pdf"), figure, width = width, height = height,
         units = "in", device = cairo_pdf)
  ggsave(paste0(base, ".svg"), figure, width = width, height = height,
         units = "in", device = svglite::svglite,
         user_fonts = helvetica_svg_fonts())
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
           size = minor_mm, family = font)
}

# A key drawn in an empty corner of the panel, at the given corner of the
# panel area, instead of a row under it.
legend_inside <- function(corner = c(1, 1), direction = "vertical") {
  theme(legend.position = "inside",
        legend.position.inside = abs(corner - 0.02),
        legend.justification.inside = corner,
        legend.direction = direction,
        legend.background = element_blank(),
        legend.key.spacing.y = unit(0, "pt"))
}


# Figure 3 ---------------------------------------------------------------

# Perturbed cells in the screen against the edited alleles in gDNA. The
# edits at either end of the perturbed fraction are named; the panel has no
# room for all of them.
panel_mixscape <- function(data, consequence_colours, max_labels = 4) {
  named <- data %>%
    arrange(mixscape_percent) %>%
    slice(unique(c(seq_len(max_labels %/% 2), n() + 1 - seq_len(max_labels %/% 2))))
  ggplot(data, aes(editing, mixscape_percent)) +
    geom_point(aes(colour = consequence), size = 1.6) +
    ggrepel::geom_text_repel(data = named, aes(label = condition_id), size = minor_mm,
                             family = font, min.segment.length = 0, nudge_x = -8,
                             max.overlaps = Inf, box.padding = 0.5, point.padding = 0.3,
                             force = 6, max.iter = 1e5, max.time = 2,
                             segment.colour = "grey50", segment.size = 0.25,
                             seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = consequence_colours, guide = "none") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = 0.12)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = 0.12)) +
    labs(x = "edited alleles\nin gDNA (%)",
         y = "perturbed cells\nin the screen (%)",
         subtitle = spearman_label(data$editing, data$mixscape_percent)) +
    print_theme
}

# Up and down regulated genes per edit on one signed linear axis, one column
# per edit, the most DE genes first. The counts stand at the bar ends.
panel_dge_counts <- function(per_edit, ramp) {
  by_total <- per_edit %>%
    arrange(desc(dge_up + dge_down), condition_id) %>%
    pull(condition_id)
  long <- per_edit %>%
    transmute(condition_id, up = dge_up, down = -dge_down) %>%
    pivot_longer(c(up, down), names_to = "direction", values_to = "genes") %>%
    mutate(direction = factor(direction, levels = c("up", "down")),
           condition_id = factor(condition_id, levels = by_total))
  step <- if (max(abs(long$genes)) >= 2000) 2000 else 1000
  ggplot(long, aes(condition_id, genes, fill = direction)) +
    geom_col(width = 0.75) +
    geom_hline(yintercept = 0, linewidth = 0.25) +
    geom_text(aes(label = ifelse(genes == 0, "", compact_count(abs(genes))),
                  hjust = ifelse(genes >= 0, -0.15, 1.15)),
              angle = 90, size = minor_mm, family = font) +
    scale_fill_manual(values = c(up = ramp[["dpsi_high"]], down = ramp[["dpsi_low"]]),
                      guide = "none") +
    scale_y_continuous(breaks = c(-step, 0, step),
                       labels = c(paste0(scales::comma(step), "\ndown"), "0",
                                  paste0(scales::comma(step), "\nup")),
                       expand = expansion(mult = 0.5)) +
    labs(x = NULL, y = "DE genes (count)") +
    print_theme + rotated_x
}

# Matched screen and bulk edit against every mismatched pairing, strongest
# first. The grey bar spans the mismatched pairings; the point is black when
# the matched edit beats all of them.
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
           condition_id = stats::reorder(condition_id, -rho))
  n_genes <- unique(per_edit$genes)
  ggplot(per_edit, aes(x = condition_id)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_linerange(aes(ymin = worst, ymax = best), colour = "grey80",
                   linewidth = 0.7) +
    geom_point(aes(y = rho, colour = beats), size = 1.5) +
    geom_text(aes(y = pmax(rho, best), label = sprintf("%.2f", rho)),
              angle = 90, hjust = -0.3, size = minor_mm, family = font) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.65))) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey55"),
                        guide = "none") +
    labs(x = NULL, y = sprintf("rho, screen against\nbulk (%s genes)",
                               paste(n_genes, collapse = "/"))) +
    print_theme + rotated_x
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
    geom_text(data = descriptions, aes(x = 0, y = 1.05, label = label),
              hjust = 0, vjust = 0, size = minor_mm, family = font,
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
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(text = element_text(family = font, size = minor_pt),
          strip.text.y.left = element_text(size = major_pt, family = font, angle = 0,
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

# Called splicing events per edit and class, with the edit's total over the
# classes as the first column.
with_total_column <- function(counts, class_levels) {
  per_class <- counts %>%
    mutate(event = as.character(event)) %>%
    group_by(condition_id, event) %>%
    summarise(n = sum(n_significant), .groups = "drop")
  totals <- per_class %>%
    group_by(condition_id) %>%
    summarise(n = sum(n), .groups = "drop") %>%
    mutate(event = "Total")
  bind_rows(totals, per_class) %>%
    mutate(event = factor(event, levels = c("Total", class_levels)))
}

# Panels that sit side by side in figure 3 share their rows, bottom first. An
# edit without calls keeps its row, so the rows of every panel line up.
row_scale <- function(rows) scale_y_discrete(limits = rows, expand = c(0, 0))
no_row_labels <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

panel_event_counts <- function(counts, rows, class_levels,
                               legend_title = "splicing events\n(count, log1p)") {
  data <- with_total_column(counts, class_levels)
  data$label_colour <- tile_label_colour(data$n)
  ggplot(data, aes(event, condition_id, fill = n)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_text(aes(label = compact_count(n, digits = 0), colour = label_colour),
              size = minor_mm, family = font) +
    scale_fill_viridis_c(trans = "log1p", breaks = c(0, 10, 100, 1000),
                         labels = scales::comma,
                         name = legend_title) +
    scale_colour_identity() +
    scale_x_discrete(expand = c(0, 0)) +
    row_scale(rows) +
    labs(x = NULL, y = NULL) +
    coord_fixed() +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(20, "mm"),
                                  title.position = "top", direction = "horizontal")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"))
}

# Class share of each edit's called splicing events, over its calls summed
# across the classes.
panel_event_shares <- function(counts, rows, event_colours, legend_title = "class") {
  data <- counts %>%
    group_by(condition_id) %>%
    mutate(total = sum(n_significant)) %>%
    ungroup() %>%
    filter(total > 0) %>%
    mutate(share = n_significant / total)
  ggplot(data, aes(share, condition_id, fill = event)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(share >= 0.25, sprintf("%.0f", 100 * share), "")),
              position = position_stack(vjust = 0.5), size = minor_mm,
              family = font, colour = "white") +
    scale_fill_manual(values = event_colours, name = legend_title) +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100%"),
                       expand = c(0, 0)) +
    row_scale(rows) +
    labs(x = NULL, y = NULL) +
    print_theme + no_row_labels +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE, title.position = "top"))
}

# rmats2sashimiplot draws one raster per called event. Only their PDFs are used
# here, copied beside the figures for the assembler; the panels themselves are
# drawn from the tracks below. The choice is literature A3SS events, preferred
# genes and edits first, then the strongest deltaPSI, one per gene.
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

# rmats2sashimiplot writes a PDF beside each PNG.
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
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_text(aes(label = ifelse(is.na(delta_psi), "",
                                 sub("^(-?)0", "\\1", sprintf("%.2f", delta_psi)))),
              size = minor_mm, family = font, colour = "grey10") +
    scale_fill_gradient2(low = ramp[["dpsi_low"]], mid = ramp[["dpsi_mid"]],
                         high = ramp[["dpsi_high"]], midpoint = 0,
                         na.value = "grey93", limits = c(-1, 1) * limit,
                         oob = scales::squish,
                         name = sprintf("%s deltaPSI (PSI),\nedit minus control,\n+ more of the long form", klass)) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = "literature misspliced gene") +
    coord_fixed() +
    guides(fill = guide_colourbar(barheight = unit(10, "mm"),
                                  barwidth = unit(2, "mm"))) +
    print_theme + tile_axes + angled_x

  bubbles <- calls %>%
    count(condition_id, event) %>%
    group_by(condition_id) %>%
    summarise(events = sum(n), commonest = event[which.max(n)], .groups = "drop") %>%
    mutate(condition_id = order_along(condition_id)) %>%
    ggplot(aes(condition_id, 1)) +
    geom_point(aes(size = events, colour = commonest)) +
    geom_text(aes(label = compact_count(events, digits = 0)), vjust = -1.4,
              size = minor_mm, family = font) +
    scale_size(trans = "log10", range = c(0.5, 3), breaks = c(10, 100, 1000),
               name = "called splicing\nevents (count)") +
    scale_y_continuous(expand = expansion(mult = c(0.5, 1.6))) +
    scale_colour_manual(values = event_colours, name = "commonest class",
                        drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme +
    theme(axis.text = element_blank(), axis.line = element_blank(),
          axis.ticks = element_blank(), plot.margin = margin(0, 3, 0, 3)) +
    guides(colour = guide_legend(override.aes = list(size = 2)))

  wrap_elements(full = (bubbles / heat) +
                  plot_layout(heights = unit(c(6, length(gene_order) * cell_mm), "mm"),
                              widths = unit(length(levels(order_along(character(0)))) * cell_mm, "mm"),
                              guides = "collect") &
                  theme(legend.position = "right"))
}

# One pie per literature gene and edit, one wedge per class. The radius grows
# with the splicing events in the cell, between a floor that keeps a single
# event visible and the cell edge.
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

# Literature genes called in at least min_edits edits, the most widely called
# first.
literature_gene_order <- function(calls, literature_symbols, edits, min_edits = 4) {
  calls %>%
    filter(toupper(gene) %in% literature_symbols, condition_id %in% edits) %>%
    group_by(gene) %>%
    summarise(edits = n_distinct(condition_id), events = n(), .groups = "drop") %>%
    filter(edits >= min_edits) %>%
    arrange(desc(edits), desc(events), gene) %>%
    pull(gene)
}

# Genes along x and the shared rows along y, one pie per edit and gene. Above
# each gene a bar counts the edits that missplice it, drawn in the top margin
# the way the cohort strip is, so the rows stay those of the other panels.
panel_literature_classes <- function(calls, literature_symbols, rows, edits,
                                     event_colours, event_levels, min_edits = 4) {
  gene_order <- literature_gene_order(calls, literature_symbols, edits, min_edits)
  per_cell <- calls %>%
    filter(gene %in% gene_order, condition_id %in% edits) %>%
    count(condition_id, gene, event, name = "events") %>%
    mutate(event = factor(event, levels = event_levels))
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
    transmute(x = match(gene, gene_order), y = match(condition_id, rows),
              class = event, start, end,
              radius = 0.26 + 0.16 * sqrt(total / largest))
  wedges <- pie_wedges(as.data.frame(cells))
  grid <- expand_grid(x = seq_along(gene_order), y = match(edits, rows))
  # Heights in cells, a full bar being every edit.
  base <- length(rows) + 0.7
  bar_room <- 1.9
  per_gene <- per_cell %>%
    distinct(gene, condition_id) %>%
    count(gene, name = "edits") %>%
    mutate(x = match(gene, gene_order),
           top = base + bar_room * edits / length(edits))
  ggplot() +
    geom_tile(data = grid, aes(x, y), fill = "grey95", colour = "white",
              linewidth = 0.25) +
    geom_polygon(data = wedges, aes(x, y, group = id, fill = class), colour = NA) +
    geom_rect(data = per_gene, aes(xmin = x - 0.35, xmax = x + 0.35, ymin = base,
                                   ymax = top), fill = "grey45") +
    geom_text(data = per_gene, aes(x, top, label = edits), vjust = -0.3,
              size = minor_mm, family = font) +
    annotate("text", x = length(gene_order) + 0.5, y = base + bar_room + 0.7,
             label = "edits (count)", hjust = 1, vjust = 0, size = minor_mm,
             family = font) +
    scale_fill_manual(values = event_colours, drop = FALSE, guide = "none") +
    scale_x_continuous(breaks = seq_along(gene_order), labels = gene_order) +
    scale_y_continuous(breaks = seq_along(rows), labels = rows) +
    coord_fixed(xlim = c(0.5, length(gene_order) + 0.5),
                ylim = c(0.5, length(rows) + 0.5), expand = FALSE, clip = "off") +
    labs(x = "literature misspliced gene", y = NULL) +
    print_theme + tile_axes + rotated_x + no_row_labels +
    # The bars above the first column start where the tag sits, so the panel
    # steps in from the tag.
    theme(plot.margin = margin(3.3 * cell_mm, 1, 1, 3, "mm"))
}

# Literature genes each edit missplices, over the whole literature list, not
# only the genes the pies show. NA for an edit without calls.
literature_gene_counts <- function(calls, literature_symbols, edits) {
  calls %>%
    filter(condition_id %in% edits) %>%
    group_by(condition_id) %>%
    summarise(events = n(),
              genes = n_distinct(toupper(gene)[toupper(gene) %in% literature_symbols]),
              .groups = "drop") %>%
    right_join(tibble(condition_id = edits), by = "condition_id") %>%
    mutate(events = coalesce(events, 0L),
           genes = ifelse(events > 0, genes, NA_integer_))
}

panel_literature_counts <- function(counts, rows) {
  data <- counts %>%
    mutate(label = ifelse(is.na(genes), "no calls", genes))
  top <- max(data$genes, na.rm = TRUE)
  # The title is a grob in the top margin, beside the strips of the cohort and
  # pie panels, so the row scale and the row height stay those of the panels
  # beside it.
  title <- grid::textGrob("literature\ngenes\n(count)", x = 0, y = 0, hjust = 0, vjust = 0,
                          gp = grid::gpar(fontsize = minor_pt, fontfamily = font,
                                          lineheight = 0.9))
  ggplot(data, aes(y = condition_id)) +
    geom_col(aes(x = coalesce(genes, 0L)), width = 0.75, fill = "grey45") +
    geom_text(aes(x = coalesce(genes, 0L), label = label), hjust = -0.15,
              size = minor_mm, family = font) +
    annotation_custom(title, xmin = 0, xmax = 0, ymin = length(rows) + 0.8,
                      ymax = length(rows) + 0.8) +
    scale_x_continuous(limits = c(0, 1.9 * top), breaks = scales::breaks_pretty(2),
                       expand = c(0, 0)) +
    row_scale(rows) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL) +
    print_theme + no_row_labels +
    theme(plot.margin = margin(3.3 * cell_mm, 1, 1, 1, "mm"))
}

# Carriers behind each published set, for the cohort strip. The sharing names
# a uveal set by residue and the others by the change, so the count is looked
# up under the group, the residue and the change in turn.
cohort_carrier_counts <- function(samples) {
  if (is.null(samples)) return(NULL)
  carriers <- samples %>% filter(status == "carrier")
  if (nrow(carriers) == 0) return(NULL)
  keyed <- bind_rows(
    carriers %>% transmute(key = group),
    carriers %>% transmute(key = paste(residue, source, sep = ", ")),
    carriers %>% transmute(key = paste(change, source, sep = ", "))) %>%
    count(key)
  setNames(keyed$n, keyed$key)
}

# Each cohort set counted inside the universe of its test. Every edit shares
# one universe, so a cohort has one size against all of them; a table where it
# does not was written before cohort_sharing.py pooled the joint universes.
cohort_tested_counts <- function(pairs, klass, edits) {
  sizes <- pairs %>%
    filter(class == klass, kind == "edit against cohort",
           a %in% edits | b %in% edits) %>%
    transmute(cohort = ifelse(a %in% edits, b, a),
              n = ifelse(a %in% edits, n_b, n_a)) %>%
    distinct()
  varying <- unique(sizes$cohort[duplicated(sizes$cohort)])
  if (length(varying) > 0) {
    stop(sprintf("%s: cohort %s has a different size against different edits; ",
                 klass, paste(varying, collapse = ", ")),
         "rerun cohort_sharing")
  }
  setNames(sizes$n, sizes$cohort)
}

# Per edit and cohort, one class: the splicing events both call, each side's
# events inside the tested universe, and the share of the cohort's events the
# edit also calls. The FDR is taken over every test of the class, so a cohort
# left out of a panel does not change the others'.
cohort_recovery <- function(pairs, klass, rows, q) {
  pairs %>%
    filter(class == klass) %>%
    mutate(fdr = p.adjust(p_hypergeometric, method = "BH")) %>%
    filter(kind == "edit against cohort", a %in% rows | b %in% rows) %>%
    transmute(edit = ifelse(a %in% rows, a, b),
              cohort = ifelse(a %in% rows, b, a),
              edit_events = ifelse(a %in% rows, n_a, n_b),
              cohort_events = ifelse(a %in% rows, n_b, n_a),
              shared = n_shared, fdr) %>%
    mutate(recovered = ifelse(cohort_events > 0, shared / cohort_events, NA_real_),
           significant = edit_events > 0 & cohort_events > 0 & fdr < q)
}

# The edits against the published cohorts, one class. Colour is the share of
# the cohort's splicing events the edit also calls, size the shared count, a
# black ring an FDR under q. The strip above gives each cohort's carriers and
# its splicing events in the tested universe, the denominator of the share.
panel_cohort_sharing <- function(pairs, klass, rows, q, samples = NULL,
                                 show_rows = TRUE, legend_title = NULL,
                                 legend_position = "bottom", exclude = character()) {
  if (is.null(legend_title)) {
    klass_name <- if (klass == "joint") "" else paste0(klass, " ")
    legend_title <- sprintf("cohort %ssplicing events\nshared with the edit (%%)",
                            klass_name)
  }
  data <- cohort_recovery(pairs, klass, rows, q) %>%
    filter(!cohort %in% exclude)
  cohorts <- sort(unique(data$cohort))
  data <- data %>% mutate(cohort = factor(cohort, levels = cohorts))
  tested <- cohort_tested_counts(pairs, klass, rows)
  carriers <- cohort_carrier_counts(samples)
  # Heights in cells. Rotated numbers of up to four characters, clear of the
  # panel tags that sit just above the grid.
  strip_y <- length(rows) + c(1.6, 2.8)
  strip <- tibble(cohort = factor(rep(cohorts, 2), levels = cohorts),
                  y = rep(strip_y, each = length(cohorts)),
                  label = c(compact_count(unname(tested[cohorts])),
                            if (is.null(carriers)) rep("", length(cohorts))
                            else compact_count(unname(carriers[cohorts]))))
  drawn <- data %>% filter(shared > 0)
  background <- expand_grid(cohort = factor(cohorts, levels = cohorts), edit = rows)
  figure <- ggplot() +
    geom_tile(data = background, aes(cohort, edit), fill = "grey96", colour = "white",
              linewidth = 0.25) +
    geom_point(data = drawn, aes(cohort, edit, size = shared, fill = recovered),
               shape = 21, stroke = 0) +
    geom_point(data = filter(drawn, significant), aes(cohort, edit, size = shared),
               shape = 21, fill = NA, colour = "black", stroke = 0.45,
               show.legend = FALSE) +
    geom_text(data = strip, aes(cohort, y, label = label), inherit.aes = FALSE,
              angle = 90, size = minor_mm, family = font, colour = "grey15") +
    annotate("text", x = 0.1, y = strip_y, label = c("splicing events", "carriers"),
             hjust = 1, size = minor_mm, family = font, colour = "grey15") +
    scale_size(trans = "log10", range = c(0.8, 3.4),
               limits = c(1, max(100, drawn$shared)), breaks = c(1, 10, 100),
               name = "splicing events\nshared (count)") +
    scale_fill_gradient(low = "#c6dbe6", high = "#0b3c52", limits = c(0, NA),
                        breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5),
                        labels = scales::label_percent(accuracy = 1),
                        name = legend_title) +
    scale_x_discrete(drop = FALSE) +
    scale_y_discrete(limits = rows) +
    labs(x = NULL, y = NULL) +
    coord_fixed(xlim = c(0.5, length(cohorts) + 0.5),
                ylim = c(0.5, length(rows) + 0.5), expand = FALSE, clip = "off") +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(20, "mm"),
                                  title.position = "top", direction = "horizontal",
                                  order = 1),
           size = guide_legend(title.position = "top", nrow = 1, order = 2,
                               override.aes = list(fill = "grey45"))) +
    print_theme + tile_axes + angled_x +
    theme(legend.position = legend_position, legend.box.spacing = unit(1, "pt"),
          plot.margin = margin(3.3 * cell_mm, 1, 1, 1, "mm"))
  if (!show_rows) figure <- figure + no_row_labels
  figure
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
    geom_text(data = sizes, aes(factor(rank), events * 1.6, label = compact_count(events)),
              inherit.aes = FALSE, angle = 90, hjust = 0, vjust = 0.5,
              size = minor_mm, family = font) +
    scale_fill_manual(values = literature_colours, name = NULL) +
    scale_y_continuous(trans = pseudo_log, breaks = c(0, 10, 1000),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 1.3))) +
    labs(x = NULL, y = "splicing events in the\nintersection (count, pseudo-log)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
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
          axis.text.x = element_blank(),
          plot.margin = margin(0, 3, 3, 3))

  totals <- ggplot(set_sizes, aes(events, condition_id)) +
    geom_col(width = 0.7, fill = "grey45") +
    geom_text(aes(label = sprintf("n = %s", compact_count(events))), hjust = -0.1,
              size = minor_mm, family = font) +
    scale_x_continuous(trans = pseudo_log, breaks = c(0, 100),
                       labels = scales::comma,
                       expand = expansion(mult = c(0, 1))) +
    labs(x = "splicing events called\n(count, pseudo-log)", y = NULL) +
    print_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          plot.margin = margin(0, 3, 3, 0))

  wrap_elements(full = ((bars / matrix_panel) + plot_layout(heights = c(1.1, 1.6)) |
                          (plot_spacer() / totals) + plot_layout(heights = c(1.1, 1.6))) +
                  plot_layout(widths = c(3.4, 1)))
}

# Figure 4 ---------------------------------------------------------------

# A set size that has to fit inside a tile: thousands become 4.9k, or 5k with
# digits = 0 where four characters overflow the cell.
compact_count <- function(x, digits = 1) {
  ifelse(is.na(x), "",
         ifelse(x >= 1000, sprintf(paste0("%.", digits, "fk"), x / 1000),
                scales::comma(x)))
}

# Pairwise similarity of the called event sets between edits, clustered.
#
# `values` picks what the cells carry: the similarity itself, or the number of
# events the two edits share. The diagonal is the edit against itself, so it
# holds its own called set.
panel_jaccard <- function(sharing, column, q, legend, values = "similarity") {
  pooled <- sharing %>% filter(event == "all")
  edits <- sort(unique(c(pooled$edit_a, pooled$edit_b)))
  fill_matrix <- function(x) {
    out <- matrix(NA_real_, length(edits), length(edits),
                  dimnames = list(edits, edits))
    out[cbind(pooled$edit_a, pooled$edit_b)] <- x
    out[cbind(pooled$edit_b, pooled$edit_a)] <- x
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
           diagonal = as.integer(edit_a) == as.integer(edit_b),
           shared = ifelse(diagonal, own_size[as.character(edit_a)], shared),
           value = ifelse(diagonal, 1, value)) %>%
    left_join(significant %>% mutate(significant = TRUE),
              by = c("edit_a", "edit_b")) %>%
    mutate(significant = coalesce(significant, FALSE))

  if (values == "shared") {
    data <- data %>%
      mutate(shown = shared,
             label = ifelse(is.na(shared) | shared == 0, "", compact_count(shared)))
    scale_fill <- scale_fill_viridis_c(name = legend, na.value = "grey93",
                                       trans = "log1p", breaks = c(0, 10, 100, 1000),
                                       labels = scales::comma)
    text_colour <- tile_label_colour(data$shown)
  } else {
    data <- data %>%
      mutate(shown = value,
             # Below 0.01 two decimals only say "almost nothing shared".
             label = dplyr::case_when(
               is.na(value) | value < 0.01 ~ "",
               value >= 1 ~ "1",
               TRUE ~ sub("^0", "", sprintf("%.2f", value))))
    scale_fill <- scale_fill_viridis_c(name = legend, na.value = "grey93",
                                       limits = c(0, 1))
    text_colour <- tile_label_colour(data$shown, identity, c(0, 1))
  }
  data$label_colour <- text_colour

  ggplot(data, aes(edit_a, edit_b, fill = shown)) +
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_tile(data = data %>% filter(significant), fill = NA, colour = "grey20",
              linewidth = 0.35) +
    geom_text(aes(label = label, colour = label_colour),
              size = minor_mm, family = font) +
    scale_fill +
    scale_colour_identity() +
    labs(x = NULL, y = NULL) +
    coord_fixed() +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(24, "mm"),
                                  title.position = "top")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"))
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
              inherit.aes = FALSE, hjust = -0.2, size = minor_mm, family = font) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    scale_fill_manual(values = fills, name = "gained acceptor") +
    labs(x = sprintf("A3SS splicing events shifted %d to %d nt (count)", min_shift, max_shift),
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
              size = minor_mm, family = font, colour = "grey25") +
    facet_wrap(~ target, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = structure_group_colours, name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.18))) +
    labs(x = "nearest atom distance in PDB 9K1R (\u00c5)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom", panel.spacing = unit(4, "pt"))
}


# Supplementary figures ---------------------------------------------------

# One point per library; the edits furthest from the identity are named at
# the mean of their libraries.
panel_allele_agreement <- function(alleles, consequence_colours, max_labels = 5) {
  data <- alleles %>% mutate(rna = 100 * alt_fraction)
  centres <- data %>%
    group_by(condition_id) %>%
    summarise(editing_eff = mean(editing_eff), rna = mean(rna), .groups = "drop") %>%
    far_from(rna, editing_eff, threshold = 0, max_labels = max_labels)
  ggplot(data, aes(editing_eff, rna)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60",
                linewidth = 0.25) +
    geom_point(aes(colour = consequence), size = 1.2, alpha = 0.85) +
    ggrepel::geom_text_repel(data = centres, aes(label = condition_id),
                             size = minor_mm, family = font, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = 0.5, force = 4,
                             segment.colour = "grey50", segment.size = 0.25,
                             seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_x_continuous(limits = c(0, 100)) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "edited alleles in gDNA (%)",
         y = "edited allele in RNA (%)") +
    print_theme + square +
    theme(legend.position = "right", legend.key.spacing.y = unit(0, "pt"))
}

panel_counts_scatter <- function(per_edit, consequence_colours, max_labels = 5) {
  data <- per_edit %>% mutate(dge_genes = dge_up + dge_down)
  named <- slice_max(data, events, n = max_labels, with_ties = FALSE)
  ggplot(data, aes(dge_genes, events)) +
    geom_point(aes(colour = consequence, size = editing), alpha = 0.9) +
    ggrepel::geom_text_repel(data = named, aes(label = condition_id),
                             size = minor_mm, family = font, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = 0.45,
                             force = 3, segment.colour = "grey50",
                             segment.size = 0.25, seed = 1, show.legend = FALSE) +
    corner_text(spearman_label(data$dge_genes, data$events)) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_size_continuous(range = c(0.8, 3), name = "edited alleles\nin gDNA (%)") +
    scale_x_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    scale_y_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma,
                       expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = "DE genes (count, log1p)",
         y = "called splicing events\n(count, log1p)") +
    print_theme + square +
    theme(legend.position = "bottom", legend.box = "vertical",
          legend.spacing.y = unit(0, "pt"), legend.box.spacing = unit(1, "pt")) +
    guides(size = guide_legend(nrow = 1), colour = guide_legend(nrow = 1))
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
              hjust = -0.1, vjust = 1.2, size = minor_mm, family = font) +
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

# Genes called by both platforms that move the same way, along the protein.
# Almost every edit sits at one, so the count behind each value carries the
# panel rather than the bar length.
panel_sign_agreement <- function(signs, edit_levels) {
  data <- signs %>%
    filter(condition_id %in% edit_levels, !is.na(fraction_same_sign)) %>%
    mutate(condition_id = factor(condition_id, levels = rev(edit_levels)))
  ggplot(data, aes(fraction_same_sign, condition_id)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.3,
               colour = "grey55") +
    geom_point(aes(size = genes_called_both), colour = "grey25") +
    geom_text(aes(label = sprintf("n = %d, %.0f%%", genes_called_both,
                                  100 * fraction_same_sign)),
              hjust = -0.35, size = minor_mm, family = font) +
    scale_size_continuous(trans = "log10", range = c(0.6, 2.6),
                          breaks = c(10, 100), name = "genes called\non both (count)") +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       limits = c(0, 1.75), expand = c(0, 0)) +
    labs(x = "genes with the same sign\nin the screen and the bulk (%)", y = NULL) +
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
    geom_tile(colour = "white", linewidth = 0.15) +
    geom_tile(data = chosen, fill = NA, colour = "black", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(false_rate), "", sprintf("%.0f", false_rate)),
                  colour = !is.na(false_rate) & false_rate > 20),
              size = minor_mm, family = font) +
    scale_fill_viridis_c(trans = "log1p", breaks = c(0, 5, 25, 100, 400),
                         na.value = "grey93", direction = -1,
                         name = "control calls over\nedit calls (%, log1p)") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = "minimum reads per replicate (count)", y = NULL) +
    coord_fixed() +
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
    labs(x = "minimum reads\nper replicate (count)",
         y = "calls, control against\ncontrol (count, log1p)") +
    print_theme + square + legend_inside(c(1, 1)) +
    guides(colour = guide_legend(title.position = "top"))
}

# The design and the analysis steps as boxes: the libraries, then one column
# per readout. The two columns are kept apart so their text cannot meet.
panel_pipeline_schematic <- function() {
  left <- 0.8
  right <- 2.3
  boxes <- tibble(
    x = c(1.55, 1.55, left, left, right, right),
    y = c(4, 3, 2, 1, 2, 1),
    half_width = c(1.3, 1.3, 0.72, 0.72, 0.72, 0.72),
    label = c("16 edits and 2 intergenic controls\none clone each, 3 replicates",
              "53 of 54 libraries, stranded total RNA\nSTAR two pass, one BAM per library",
              "rMATS-turbo\nfixed event set, PSI",
              "BH per class, FDR 0.05\n|deltaPSI| >= 0.1\n>= 20 reads per replicate",
              "gene counts\nSTAR GeneCounts",
              "edgeR quasi-likelihood\nFDR 0.05"))
  half_height <- 0.33
  arrows <- tibble(
    x = c(1.55, 1.25, 1.85, left, right), y = c(4, 3, 3, 2, 2) - half_height,
    xend = c(1.55, left, right, left, right), yend = c(3, 2, 2, 1, 1) + half_height)
  # Named beside the arrow that drops one library, which is where 54 becomes 53.
  steps <- tibble(x = 1.62, y = 3.5, label = "QC: one library\ndropped, low yield")
  ggplot() +
    geom_segment(data = arrows, aes(x = x, y = y, xend = xend, yend = yend),
                 linewidth = 0.3, colour = "grey40",
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    geom_rect(data = boxes,
              aes(xmin = x - half_width, xmax = x + half_width,
                  ymin = y - half_height, ymax = y + half_height),
              fill = "grey96", colour = "grey40", linewidth = 0.3) +
    geom_text(data = boxes, aes(x, y, label = label), size = minor_mm, family = font,
              lineheight = 0.95) +
    geom_text(data = steps, aes(x, y, label = label), hjust = 0,
              size = minor_mm, family = font, colour = "grey30",
              lineheight = 0.95) +
    annotate("text", x = c(left, right), y = 2.55,
             label = c("splicing", "expression"), size = minor_mm,
             family = font, colour = "grey30") +
    scale_x_continuous(limits = c(0, 3.1)) +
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
                  vjust = ifelse(measure == levels(measure)[1], -1.1, 2.1)),
              size = minor_mm, family = font, show.legend = FALSE) +
    geom_text(data = totals,
              aes(x = 1.06, y = condition_id, label = sprintf("n = %s",
                                                              scales::comma(called))),
              hjust = 0, size = minor_mm, family = font) +

    scale_colour_manual(values = c("#08519c", "#d94801"), name = NULL) +
    scale_shape_manual(values = c(16, 17), name = NULL) +
    scale_x_continuous(labels = scales::percent, breaks = c(0, 0.5, 1),
                       limits = c(-0.05, 1.42), expand = c(0, 0)) +
    # Room for the values printed above the first row and below the last.
    scale_y_discrete(expand = expansion(add = 0.9)) +
    labs(x = "share of called A3SS splicing events (%)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1))
}

# Every modelled residue's distance to the branch point A, edits marked, with
# the stretches that line each RNA marked underneath. The track is drawn only
# when the background table carries the per residue distances.
panel_branch_point_along <- function(background, placement, heat, consequence_colours,
                                     contact_A = 4.5, all_edits = NULL) {
  edits <- placement %>%
    filter(as.logical(modelled_bound)) %>%
    transmute(condition_id, position = as.numeric(position),
              branch_point_A = as.numeric(branch_point_A), consequence)
  unmodelled <- if (is.null(all_edits)) {
    NULL
  } else {
    tibble(condition_id = all_edits$condition_id,
           position = residue_of(all_edits$condition_id),
           consequence = all_edits$consequence) %>%
      filter(!is.na(position), !condition_id %in% edits$condition_id) %>%
      mutate(branch_point_A = 0)
  }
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
    repel_label(bind_rows(edits, unmodelled), aes(label = condition_id),
                size = minor_mm) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    labs(x = "residue in SF3B1", y = "distance to the branch point A (\u00c5)") +
    print_theme +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"))
  if (!is.null(unmodelled) && nrow(unmodelled)) {
    figure <- figure +
      geom_point(data = unmodelled, aes(colour = consequence), size = 1.4,
                 shape = 21, fill = "white", stroke = 0.4)
  }
  if (!is.null(contacts) && nrow(contacts)) {
    figure <- figure +
      geom_point(data = contacts, aes(position, y, shape = target),
                 inherit.aes = FALSE, size = 0.5, colour = "grey20") +
      scale_shape_manual(values = c(15, 17),
                         name = sprintf("residue within %s \u00c5 of", contact_A)) +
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

  top <- panel_branch_point_along(background, placement, heat, consequence_colours,
                                  all_edits = per_edit) +
    x_scale +
    labs(x = NULL, y = "branch point A\n(\u00c5)") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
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
    labs(x = NULL, y = "edited\n(%)") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(),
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
          axis.line.x = element_blank(),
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
    labs(x = "residue in SF3B1", y = "splicing events\n(count, log)") +
    print_theme +
    theme(legend.position = "right",
          legend.box.spacing = unit(1, "pt"), plot.margin = margin(0, 3, 3, 3))

  wrap_elements(full = (top / efficiency / genes / splicing) +
                  plot_layout(heights = c(2.4, 1, 1.2, 1.2)) &
                  theme(legend.justification = "left",
                        legend.key.size = unit(0.35, "lines")))
}

# SF3B1's own expression per library, along the protein, with the intergenic
# controls first. A segment joins each condition's replicates; an edit whose
# edgeR call against the pooled controls passes the FDR carries an asterisk
# and its fold change, which is the truncation alone.
panel_sf3b1_expression <- function(counts_path, samples, edit_levels, dge,
                                   consequence_colours, gene_id = "ENSG00000115524",
                                   fdr = 0.05) {
  counts <- read_tsv(counts_path, show_col_types = FALSE)
  totals <- colSums(counts[, -1])
  gene <- counts %>% filter(sub("\\..*$", "", gene_id) == !!gene_id)
  stopifnot(nrow(gene) == 1)
  cpm <- tibble(sample_id = names(totals),
                cpm = as.numeric(gene[1, -1]) / totals * 1e6) %>%
    inner_join(samples %>% select(sample_id, condition_id, group, consequence),
               by = "sample_id")
  controls <- sort(unique(cpm$condition_id[cpm$group != "edited"]))
  levels <- c(controls, edit_levels)
  cpm <- cpm %>%
    filter(condition_id %in% levels) %>%
    mutate(condition_id = factor(condition_id, levels = levels),
           consequence = ifelse(group == "edited", consequence, "control"),
           expression = log2(cpm))
  spans <- cpm %>%
    group_by(condition_id) %>%
    summarise(low = min(expression), high = max(expression), .groups = "drop")
  called <- dge %>%
    filter(sub("\\..*$", "", gene_id) == !!gene_id, FDR <= fdr,
           condition_id %in% edit_levels) %>%
    transmute(condition_id = factor(condition_id, levels = levels),
              label = sprintf("log2FC %.2f\nFDR %.1g", logFC, FDR)) %>%
    inner_join(spans, by = "condition_id")
  colours <- c(consequence_colours, control = "grey55")
  ggplot(cpm, aes(condition_id, expression)) +
    geom_hline(yintercept = median(cpm$expression[cpm$group != "edited"]),
               linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_segment(data = spans, aes(x = condition_id, xend = condition_id,
                                   y = low, yend = high),
                 colour = "grey70", linewidth = 0.5) +
    geom_point(aes(colour = consequence), size = 1.1, alpha = 0.9) +
    # The asterisk over the column, the numbers under its lowest library, where
    # the neighbouring conditions leave room; above, they ran over the controls.
    geom_text(data = called, aes(condition_id, high), label = "*", vjust = -0.2,
              size = minor_mm, family = font) +
    geom_text(data = called, aes(condition_id, low, label = label), vjust = 1.2,
              size = minor_mm, family = font, lineheight = 0.9) +
    scale_colour_manual(values = colours, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0.4, 0.1))) +
    labs(x = NULL, y = "SF3B1 expression\n(log2 CPM)") +
    print_theme + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE))
}

# Called splicing events per contrast and class in the two read sets, one row
# each. rMATS numbers its events per run, so the runs are matched on counts.
read_set_counts <- function(summary, read_sets = c("all_reads", "reads_125nt")) {
  summary %>%
    filter(read_set %in% read_sets) %>%
    select(read_set, contrast, event, n_significant) %>%
    pivot_wider(names_from = read_set, values_from = n_significant)
}

panel_read_sets <- function(summary, edit_levels, event_colours) {
  data <- read_set_counts(summary) %>%
    filter(sub("_vs_.*$", "", contrast) %in% edit_levels)
  kept <- 100 * sum(data$reads_125nt) / sum(data$all_reads)
  ggplot(data, aes(all_reads, reads_125nt, colour = event)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60",
                linewidth = 0.25) +
    geom_point(size = 1, alpha = 0.85) +
    corner_text(sprintf("125 nt reads: %.0f%% of the calls", kept)) +
    scale_colour_manual(values = event_colours, name = NULL) +
    scale_x_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    scale_y_continuous(trans = "log1p", breaks = count_breaks, labels = scales::comma) +
    labs(x = "called splicing events,\nall reads (count, log1p)",
         y = "called splicing events,\n125 nt reads (count, log1p)") +
    print_theme + square +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE))
}

# The replicate index is the preparation plate. palette.tsv has no plate scope.
plate_colours <- c(r1 = "#1b9e77", r2 = "#d95f02", r3 = "#7570b3")

# STAR's second pass per library, its pools summed; the uniquely mapped share
# is taken over the summed input.
library_depth <- function(star_wide) {
  star_wide %>%
    filter(pass == "pass2") %>%
    group_by(sample_id) %>%
    summarise(input_reads = sum(number_of_input_reads),
              unique_reads = sum(uniquely_mapped_reads_number), .groups = "drop") %>%
    mutate(unique_percent = 100 * unique_reads / input_reads)
}

panel_library_depth <- function(depth, all_samples) {
  data <- depth %>%
    inner_join(all_samples %>% select(sample_id, replicate, qc_flag), by = "sample_id") %>%
    mutate(kept = ifelse(coalesce(qc_flag, "") == "", "kept", "dropped, low yield"))
  ggplot(data, aes(input_reads / 1e6, unique_percent, colour = replicate, shape = kept)) +
    geom_point(size = 1.2, stroke = 0.5) +
    scale_colour_manual(values = plate_colours, name = "plate") +
    scale_shape_manual(values = c(kept = 16, `dropped, low yield` = 1), name = NULL) +
    labs(x = "input reads (millions)", y = "uniquely mapped\nreads (%)") +
    print_theme + square +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"),
          legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
}

# Uniquely mapped reads on splice junctions per library, the controls first.
panel_junction_reads <- function(junctions, samples, edit_levels) {
  data <- junctions %>%
    inner_join(samples %>% select(sample_id, condition_id, group, replicate),
               by = "sample_id")
  controls <- sort(unique(data$condition_id[data$group != "edited"]))
  data <- data %>%
    filter(condition_id %in% c(controls, edit_levels)) %>%
    mutate(condition_id = factor(condition_id, levels = c(controls, edit_levels)))
  ggplot(data, aes(condition_id, unique_reads_on_junctions / 1e6, colour = replicate)) +
    geom_point(size = 1, alpha = 0.9) +
    scale_colour_manual(values = plate_colours, name = "plate") +
    scale_y_continuous(limits = c(0, NA)) +
    labs(x = NULL, y = "reads on junctions\n(millions)") +
    print_theme + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"))
}

# PCA of log2 CPM over the most variable expressed genes, one point per library.
expression_pca <- function(counts, sample_ids, n_genes = 500, min_cpm = 1,
                           min_libraries = 3) {
  matrix <- as.matrix(counts[, sample_ids])
  cpm <- t(t(matrix) / colSums(matrix)) * 1e6
  logged <- log2(cpm[rowSums(cpm >= min_cpm) >= min_libraries, , drop = FALSE] + 1)
  top <- head(order(apply(logged, 1, var), decreasing = TRUE), n_genes)
  fit <- prcomp(t(logged[top, , drop = FALSE]), center = TRUE)
  variance <- 100 * fit$sdev^2 / sum(fit$sdev^2)
  list(points = tibble(sample_id = rownames(fit$x), pc1 = fit$x[, 1], pc2 = fit$x[, 2]),
       variance = variance[1:2], genes = length(top))
}

panel_expression_pca <- function(counts_path, samples, n_genes = 500) {
  counts <- read_tsv(counts_path, show_col_types = FALSE)
  pca <- expression_pca(counts, samples$sample_id, n_genes)
  data <- pca$points %>%
    inner_join(samples %>% select(sample_id, condition_id, group, replicate),
               by = "sample_id") %>%
    mutate(group = ifelse(group == "edited", "edit", "control"))
  labelled <- far_from_group(data, pc1, pc2, condition_id, max_labels = 3)
  ggplot(data, aes(pc1, pc2, colour = replicate, shape = group)) +
    geom_point(size = 1.2) +
    repel_label(labelled, aes(label = condition_id)) +
    scale_colour_manual(values = plate_colours, name = "plate") +
    scale_shape_manual(values = c(edit = 16, control = 17), name = NULL) +
    labs(x = sprintf("PC1 (%.0f%% of variance)", pca$variance[1]),
         y = sprintf("PC2 (%.0f%% of variance)", pca$variance[2])) +
    print_theme + square +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt"),
          legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
}


# Sashimi panels drawn from the extracted tracks ----------------------------

# One event: the coverage of the edit's libraries over the pooled controls,
# each as the mean of its libraries, the junctions inside the window as arcs
# labelled with their reads summed over the group, and the event's exons as
# one simplified model underneath. Everything is read from the tables that
# sashimi_tracks.py writes, so no BAM is opened here.
# The exons of an event as start-end boxes, from the exons column of the
# tracks table. An exon that contains another is the long form of an
# alternative site and is drawn light under the dark short form.
sashimi_exons <- function(exons) {
  pairs <- strsplit(strsplit(exons, ";")[[1]], "-")
  boxes <- tibble(from = as.numeric(vapply(pairs, `[`, "", 1)),
                  to = as.numeric(vapply(pairs, `[`, "", 2))) %>%
    distinct()
  boxes$long_form <- vapply(seq_len(nrow(boxes)), function(i) {
    others <- boxes[-i, ]
    any(others$from >= boxes$from[i] & others$to <= boxes$to[i] &
          (others$to - others$from) < (boxes$to[i] - boxes$from[i]))
  }, logical(1))
  arrange(boxes, desc(long_form))
}

# The junctions that join two exons of the model, which are the reads the
# event is called on. When none joins the model, the strongest per track are
# kept.
event_junctions <- function(arcs, exon_boxes, n_fallback = 3) {
  on_model <- arcs$junction_start %in% exon_boxes$to &
    arcs$junction_end %in% exon_boxes$from
  if (any(on_model)) return(arcs[on_model, ])
  arcs %>%
    group_by(side) %>%
    slice_max(reads, n = n_fallback, with_ties = FALSE) %>%
    ungroup()
}

sashimi_event <- function(event_row, coverage, junctions, colours,
                          min_reads = 5, title = NULL) {
  window <- coverage %>%
    filter(contrast == event_row$contrast, event == event_row$event,
           event_id == event_row$event_id) %>%
    group_by(side, bin_start, bin_end) %>%
    summarise(signal = mean(signal), .groups = "drop") %>%
    mutate(side = factor(side, levels = c("edit", "control")))
  exon_boxes <- sashimi_exons(event_row$exons)
  arcs <- junctions %>%
    filter(contrast == event_row$contrast, event == event_row$event,
           event_id == event_row$event_id) %>%
    group_by(side, junction_start, junction_end) %>%
    summarise(reads = sum(reads), .groups = "drop") %>%
    filter(reads >= min_reads) %>%
    event_junctions(exon_boxes) %>%
    mutate(side = factor(side, levels = c("edit", "control")))
  top <- max(window$signal, na.rm = TRUE)
  # Within a track the arcs are ranked by span, and each rank rises a step
  # higher, so junctions sharing a donor or an acceptor keep their own apex
  # and their own label.
  arcs <- arcs %>%
    group_by(side) %>%
    mutate(rank = rank(junction_end - junction_start, ties.method = "first"),
           height = top * (0.5 + 0.3 * (rank - 1) / max(1, n() - 1)),
           # Junctions sharing a site have apexes at almost the same x, so
           # each label sits at its own point along its arc.
           t = if (n() == 1) 0.5 else seq(0.25, 0.75, length.out = n())[rank]) %>%
    ungroup()
  arc_points <- bind_rows(lapply(seq_len(nrow(arcs)), function(i) {
    junction <- arcs[i, ]
    t <- seq(0, 1, length.out = 40)
    span <- junction$junction_end - junction$junction_start
    tibble(side = junction$side, id = i,
           x = junction$junction_start + span * t,
           y = top * 0.05 + junction$height * 4 * t * (1 - t))
  }))
  arc_labels <- arcs %>%
    mutate(x = junction_start + (junction_end - junction_start) * t,
           y = top * 0.05 + height * 4 * t * (1 - t))
  labels <- c(edit = sub("_vs_.*$", "", event_row$contrast),
              control = "controls")
  tracks <- ggplot() +
    geom_rect(data = window, aes(xmin = bin_start, xmax = bin_end, ymin = 0,
                                 ymax = signal, fill = side)) +
    geom_path(data = arc_points, aes(x, y, group = id, colour = side),
              linewidth = 0.3) +
    geom_label(data = arc_labels, aes(x, y, label = scales::comma(reads)),
               size = minor_mm, family = font, label.size = 0,
               label.padding = unit(0.6, "pt"), fill = "white") +
    facet_wrap(~ side, ncol = 1, labeller = as_labeller(labels),
               strip.position = "left") +
    scale_fill_manual(values = colours, guide = "none") +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_continuous(limits = c(event_row$start, event_row$end),
                       expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25)),
                       breaks = scales::breaks_pretty(2)) +
    labs(x = NULL, y = "coverage (RPKM)", title = title) +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90), strip.clip = "off",
          plot.title.position = "plot",
          panel.spacing = unit(5, "pt"), plot.margin = margin(2, 4, 0, 2))
  model <- ggplot() +
    geom_segment(aes(x = event_row$start, xend = event_row$end, y = 0, yend = 0),
                 linewidth = 0.3, colour = "grey45") +
    geom_rect(data = exon_boxes,
              aes(xmin = from, xmax = to, ymin = -0.4, ymax = 0.4,
                  fill = ifelse(long_form, "grey70", "grey25"))) +
    scale_fill_identity() +
    # One tick, at the middle of the window to 100 bp, so the label carries
    # the chromosome and the unit.
    scale_x_continuous(limits = c(event_row$start, event_row$end), expand = c(0, 0),
                       breaks = function(limits) round(mean(limits), -2),
                       labels = scales::label_number(scale = 1e-6, accuracy = 0.0001,
                                                     prefix = paste0(event_row$chrom, " "),
                                                     suffix = " Mb")) +
    scale_y_continuous(limits = c(-0.6, 0.6)) +
    labs(x = NULL, y = NULL) +
    print_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(), plot.margin = margin(0, 4, 2, 2))
  wrap_elements(full = (tracks / model) + plot_layout(heights = c(5, 1)))
}

# An event's coordinates as one sorted string, from a MATS key or from the
# exons column of the tracks table, so an event matches across rMATS runs.
event_coordinates <- function(x) {
  vapply(strsplit(sub("^[^:]*:[^:]*:", "", x), "[:;-]"),
         function(values) paste(sort(as.numeric(values)), collapse = ","), "")
}

# The events the figure draws: literature genes of one class, preferred edits
# and genes first. Within a gene, the event whose own exons join the most
# junction reads of its window comes first, so the model drawn under the arcs
# is the one the reads use, then the event with the largest deltaPSI. The
# events of a gene share a window, so a deltaPSI taken per gene tied them and
# the first row won. A junction joins two exons when it starts at one's end
# and stops at the other's start, as sashimi_tracks.py writes them.
choose_sashimi_events <- function(events, calls, junctions, literature_symbols,
                                  prefer_edits, prefer_genes, n,
                                  event_class = "A3SS", exclude = NULL) {
  candidates <- events %>%
    filter(event == event_class, toupper(gene) %in% literature_symbols,
           !paste(contrast, event, event_id) %in% exclude) %>%
    mutate(condition_id = sub("_vs_.*$", "", contrast),
           coordinates = event_coordinates(exons))
  boundaries <- candidates %>%
    select(contrast, event, event_id, exons) %>%
    separate_rows(exons, sep = ";") %>%
    separate(exons, c("from", "to"), sep = "-", convert = TRUE)
  joined <- junctions %>%
    semi_join(boundaries, by = c("contrast", "event", "event_id",
                                 junction_start = "to")) %>%
    semi_join(boundaries, by = c("contrast", "event", "event_id",
                                 junction_end = "from")) %>%
    group_by(contrast, event, event_id) %>%
    summarise(joined_reads = sum(reads), .groups = "drop")
  strength <- calls %>%
    filter(event == event_class) %>%
    transmute(condition_id, coordinates = event_coordinates(key),
              delta_psi = abs(delta_psi))
  candidates %>%
    left_join(joined, by = c("contrast", "event", "event_id")) %>%
    left_join(strength, by = c("condition_id", "coordinates")) %>%
    mutate(joined_reads = coalesce(joined_reads, 0),
           gene_rank = match(gene, prefer_genes),
           edit_rank = match(condition_id, prefer_edits)) %>%
    arrange(is.na(gene_rank), gene_rank, is.na(edit_rank), edit_rank,
            desc(joined_reads), desc(delta_psi)) %>%
    distinct(gene, .keep_all = TRUE) %>%
    head(n)
}

sashimi_set <- function(chosen, coverage, junctions, colours, ncol) {
  panels <- lapply(seq_len(nrow(chosen)), function(i) {
    row <- chosen[i, ]
    sashimi_event(row, coverage, junctions, colours,
                  title = sprintf("%s, %s, %s, %s strand", row$gene,
                                  sub("_vs_.*$", "", row$contrast), row$event, row$strand))
  })
  wrap_elements(full = wrap_plots(panels, ncol = ncol)) +
    theme(plot.margin = margin(0, 0, 0, 0))
}
