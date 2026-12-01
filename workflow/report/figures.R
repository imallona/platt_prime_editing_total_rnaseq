# Panels of the assembled manuscript figures, sourced by assembled_figures.Rmd.
# Every panel returns a ggplot at the print theme.
# The same call rules and palettes as the other reports; nothing is
# recomputed here beyond counting and ordering.

# 180 mm wide and at most 240 mm tall: an A4 page with margins, and a
# journal page with the legend set apart.
page_height_mm <- 240
fit_page <- function(height_mm) {
  if (height_mm > page_height_mm) {
    stop(sprintf("figure is %.0f mm tall, over the %d mm page", height_mm, page_height_mm),
         call. = FALSE)
  }
  height_mm
}

# All text black: ggplot draws strips and some keys in dark greys by default.
print_theme <- custom_theme +
  theme(
    text = element_text(size = minor_pt, family = font, colour = "black"),
    axis.text = element_text(size = minor_pt, colour = "black"),
    axis.title = element_text(size = major_pt, colour = "black"),
    legend.text = element_text(size = minor_pt, colour = "black"),
    legend.title = element_text(size = major_pt, colour = "black"),
    legend.key.size = unit(0.45, "lines"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    strip.text = element_text(size = major_pt, colour = "black"),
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

# The data area of every square scatter, in every figure, so they can be set
# side by side at one size, and the room around it (top, right, bottom, left),
# which takes the titles, the key on the right and names placed outside.
scatter_mm <- 40
scatter_margins_mm <- c(8, 26, 18, 17)

# Each side of a table grown to `margins_mm` (top, right, bottom, left) around
# its panels, so plots with labels of different widths give files of one size
# with the panels at one position. A side already larger is left as it is.
pad_panels <- function(table, margins_mm) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  panels <- table$layout[grepl("^panel", table$layout$name), ]
  extent <- function(units, index, convert) {
    if (length(index) == 0) return(0)
    convert(sum(units[index]), "mm", valueOnly = TRUE)
  }
  n_columns <- length(table$widths)
  n_rows <- length(table$heights)
  current <- c(
    extent(table$heights, seq_len(min(panels$t) - 1), grid::convertHeight),
    extent(table$widths, setdiff(seq_len(n_columns), seq_len(max(panels$r))), grid::convertWidth),
    extent(table$heights, setdiff(seq_len(n_rows), seq_len(max(panels$b))), grid::convertHeight),
    extent(table$widths, seq_len(min(panels$l) - 1), grid::convertWidth))
  grow <- unit(pmax(margins_mm - current, 0), "mm")
  table <- gtable::gtable_add_rows(table, grow[1], pos = 0)
  table <- gtable::gtable_add_rows(table, grow[3], pos = -1)
  table <- gtable::gtable_add_cols(table, grow[4], pos = 0)
  gtable::gtable_add_cols(table, grow[2], pos = -1)
}

# The plot as a gtable whose panels, every facet included, print at
# `width_mm` by `height_mm`. Labels, keys and margins keep their own sizes.
with_panel_size <- function(plot, width_mm, height_mm = width_mm) {
  table <- ggplotGrob(plot)
  panels <- table$layout[grepl("^panel", table$layout$name), ]
  table$widths[unique(panels$l)] <- unit(width_mm, "mm")
  table$heights[unique(panels$t)] <- unit(height_mm, "mm")
  table$respect <- FALSE
  table
}

# Tiles, not a coordinate space, so a line and ticks would only point at the labels.
tile_axes <- theme(axis.line = element_blank(), axis.ticks = element_blank())
rotated_x <- theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# A significance mark. An asterisk glyph is about half the height of a
# letter, so at 10 pt it reads like the 6 pt text around it.
asterisk_mm <- 10 / ggplot2::.pt
# The mark over a logo position, where neighbours are about 2 mm apart.
logo_asterisk_mm <- 2 * major_mm

# At least three labelled ticks inside the axis range, for an axis whose
# range is narrow enough that the default leaves one or two.
at_least_three_breaks <- function(limits) {
  for (n in 3:8) {
    breaks <- scales::extended_breaks(n)(limits)
    inside <- breaks[breaks >= limits[1] & breaks <= limits[2]]
    if (length(inside) >= 3) break
  }
  inside
}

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
# `pdf_device` replaces cairo_pdf, which embeds the substitute font.
# The SVG text carries no textLength, which would make Inkscape stretch the
# glyphs of an edited label to the width of the old one.
save_figure <- function(figure, name, directory, width, height, pdf_device = cairo_pdf) {
  base <- file.path(directory, name)
  ggsave(paste0(base, ".pdf"), figure, width = width, height = height,
         units = "in", device = pdf_device)
  ggsave(paste0(base, ".svg"), figure, width = width, height = height,
         units = "in", device = svglite::svglite,
         user_fonts = helvetica_svg_fonts(), fix_text_size = FALSE)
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

# The colour key of a scatter, in a column right of it: in a row under a
# 40 mm panel the four consequences run past the panel.
scatter_key <- theme(legend.position = "right", legend.direction = "vertical",
                     legend.box.spacing = unit(2, "pt"),
                     legend.key.spacing.y = unit(0, "pt"))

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

# Perturbed cells in the screen against the edited alleles in gDNA, every
# edit named.
panel_mixscape <- function(data, consequence_colours) {
  ggplot(data, aes(editing, mixscape_percent)) +
    geom_point(aes(colour = consequence), size = 1.6) +
    ggrepel::geom_text_repel(aes(label = display_edit(condition_id)), size = minor_mm,
                             family = font, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = 0.3, point.padding = 0.2,
                             force = 3, max.iter = 1e5, max.time = 2,
                             segment.colour = "grey50", segment.size = 0.25,
                             seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = consequence_colours, guide = "none") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = 0.12)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = 0.12)) +
    labs(x = "Edited alleles\nin gDNA (%)",
         y = "Screen cells called\nperturbed (Mixscape, %)",
         subtitle = spearman_label(data$editing, data$mixscape_percent)) +
    print_theme + square
}

# A per edit count against the edit's gDNA editing, every edit named.
panel_against_editing <- function(per_edit, column, label, consequence_colours) {
  data <- per_edit %>% mutate(value = .data[[column]])
  ggplot(data, aes(editing, value)) +
    geom_point(aes(colour = consequence), size = 1.6) +
    ggrepel::geom_text_repel(aes(label = display_edit(condition_id)), size = minor_mm,
                             family = font, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = 0.3, point.padding = 0.2,
                             force = 8, max.iter = 1e5, max.time = 5,
                             segment.colour = "grey50", segment.size = 0.25,
                             seed = 1, show.legend = FALSE) +
    corner_text(spearman_label(data$editing, data$value)) +
    scale_colour_manual(values = consequence_colours, labels = display_level, name = NULL) +
    scale_x_continuous(limits = c(0, NA), breaks = scales::breaks_pretty(4),
                       expand = expansion(mult = 0.12)) +
    # Room above the highest points for their names and the statistic.
    scale_y_continuous(trans = pseudo_log, breaks = count_breaks, labels = scales::comma,
                       expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = "Editing in gDNA (%)", y = label) +
    print_theme + square + scatter_key
}

# CRISPResso2 rates of the gDNA amplicons of one day, one row per sample, in
# percent of the classified reads; NA for a sample under `min_aligned` aligned
# reads. The intergenic controls are left out: CRISPResso2 classified none of
# their reads.
amplicon_rates <- function(path, harvest_day = "d6", min_aligned = 3000) {
  read_tsv(path, show_col_types = FALSE) %>%
    filter(day == harvest_day, condition != "intergenic") %>%
    mutate(passing = Reference_Reads_aligned_all_amplicons >= min_aligned) %>%
    transmute(condition_id = variant, replicate,
              editing = ifelse(passing, percent_editing, NA_real_),
              indel = ifelse(passing, indel_percentage, NA_real_))
}

# Correct edits and indels per edit in the gDNA amplicons: a bar at the mean
# and a dot per sample, edits top to bottom in `order`.
panel_amplicon_rates <- function(rates, order, consequence_of, consequence_colours) {
  samples <- rates %>%
    filter(condition_id %in% order, !is.na(editing)) %>%
    pivot_longer(c(editing, indel), names_to = "measure", values_to = "percent") %>%
    mutate(measure = factor(c(editing = "correct edit", indel = "indel")[measure],
                            levels = c("correct edit", "indel")),
           condition_id = factor(condition_id, levels = rev(order)),
           consequence = consequence_of[as.character(condition_id)])
  means <- samples %>%
    group_by(condition_id, consequence, measure) %>%
    summarise(percent = mean(percent), .groups = "drop")
  ggplot(samples, aes(percent, condition_id)) +
    geom_col(data = means, aes(fill = consequence), width = 0.7, alpha = 0.45) +
    geom_point(aes(colour = consequence), size = 0.5) +
    facet_wrap(~measure, nrow = 1, scales = "free_x") +
    scale_fill_manual(values = consequence_colours, guide = "none") +
    scale_colour_manual(values = consequence_colours, guide = "none") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    scale_y_discrete(labels = display_edit) +
    labs(x = "Amplicon reads in gDNA (%)", y = NULL) +
    print_theme
}

# RNA allele fraction of each edit's alternative base at every edit's site,
# mean over the replicates; rows the libraries, columns the sites.
panel_site_editing <- function(alleles, order, controls, low_colour, high_colour) {
  rows <- c(order, controls)
  data <- alleles %>%
    filter(sample_condition %in% rows, site_condition %in% order) %>%
    group_by(sample_condition, site_condition) %>%
    summarise(percent = 100 * mean(alt_fraction), .groups = "drop") %>%
    mutate(sample_condition = factor(sample_condition, levels = rev(rows)),
           site_condition = factor(site_condition, levels = order))
  ggplot(data, aes(site_condition, sample_condition, fill = percent)) +
    geom_tile(colour = "grey85", linewidth = 0.15) +
    scale_fill_gradient(low = low_colour, high = high_colour, limits = c(0, NA),
                        name = "RNA reads with\nthe edit (%)") +
    scale_x_discrete(labels = display_edit) +
    scale_y_discrete(labels = display_edit) +
    labs(x = "Edit site", y = "Library") +
    coord_equal() +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom",
          legend.key.height = unit(2, "mm"), legend.key.width = unit(6, "mm"))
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
    scale_x_discrete(labels = display_edit) +
    print_theme + rotated_x
}

# Matched screen and bulk edit against every mismatched pairing, strongest
# first. The grey bar spans the mismatched pairings; the point is black when
# the matched edit beats all of them. With `consequence_of`, named by edit, the
# point takes its edit's consequence colour instead, filled when it beats them.
panel_concordance <- function(pairs, gene_set = "responsive", consequence_of = NULL,
                              consequence_colours = NULL) {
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
  ggplot(per_edit, aes(x = condition_id)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_linerange(aes(ymin = worst, ymax = best), colour = "grey80",
                   linewidth = 0.7) +
    {if (is.null(consequence_of)) geom_point(aes(y = rho, colour = beats), size = 1.5)
     else geom_point(aes(y = rho, colour = consequence_of[as.character(condition_id)],
                         shape = beats), size = 1.5, stroke = 0.6)} +
    geom_text(aes(y = pmax(rho, best), label = paste0(sprintf("%.2f", rho),
                                                      ifelse(beats, " *", ""))),
              angle = 90, hjust = -0.3, size = minor_mm, family = font) +
    {if (is.null(consequence_of))
       scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey55"), guide = "none")
     else list(scale_colour_manual(values = consequence_colours, guide = "none"),
               scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none"))} +
    scale_y_continuous(breaks = scales::breaks_pretty(4),
                       expand = expansion(mult = c(0.05, 0.65))) +
    labs(x = NULL, y = "Concordance with\nscPE-seq (Spearman rho)") +
    scale_x_discrete(labels = display_edit) +
    print_theme + rotated_x
}

# The five rMATS classes as exon boxes and junction arcs, one row each; with
# `classes`, only those.
panel_splicing_schematic <- function(event_colours,
                                     classes = c("SE", "A5SS", "A3SS", "MXE", "RI")) {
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
  class_levels <- classes
  exons <- exons %>% filter(class %in% classes)
  arcs <- arcs %>% filter(class %in% classes)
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
              hjust = 0, vjust = 0, size = minor_mm, family = font) +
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
    theme(text = element_text(family = font, size = minor_pt, colour = "black"),
          strip.text.y.left = element_text(size = major_pt, family = font, angle = 0,
                                           hjust = 1, colour = "black"),
          strip.placement = "outside",
          panel.spacing = unit(0, "pt"),
          plot.margin = margin(3, 3, 3, 3))
}

# White on a dark tile, black on a light one. The fill is recomputed the way
# the scale maps it, from `colours` low to high, so the two cannot drift apart.
tile_label_colour <- function(values, transform = log1p, span = NULL,
                              colours = scales::viridis_pal()(9)) {
  scaled <- transform(values)
  if (is.null(span)) span <- range(scaled, finite = TRUE)
  position <- if (diff(span) > 0) (scaled - span[1]) / diff(span) else rep(0.5, length(scaled))
  position[is.na(position)] <- 0
  fills <- grDevices::colorRampPalette(colours)(256)[1 + round(255 * position)]
  channels <- grDevices::col2rgb(fills) / 255
  luminance <- 0.299 * channels[1, ] + 0.587 * channels[2, ] + 0.114 * channels[3, ]
  ifelse(luminance < 0.55, "white", "black")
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

# Panels side by side in figure 4 share their rows, bottom first. An
# edit without calls keeps its row, so the rows of every panel line up.
row_scale <- function(rows) scale_y_discrete(limits = rows, expand = c(0, 0))
no_row_labels <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# One column per edit in `columns`, the classes top to bottom under the total,
# shaded from white to `count_colours`[2] on a log scale. With `editing`,
# named by edit, a top row gives each edit's gDNA editing in greys, so a low
# count can be read against a low dose.
panel_event_counts <- function(counts, columns, class_levels, editing = NULL,
                               legend_title = "Splicing events (count, log1p)",
                               editing_row = "Edited gDNA (%)",
                               count_colours = c("#ffffff", "#e1475e"),
                               editing_label_right = FALSE) {
  rows <- rev(c(if (!is.null(editing)) editing_row, "Total", class_levels))
  # The name of the editing row, on the right of the row and not among the classes.
  name_on_right <- editing_label_right && !is.null(editing)
  data <- with_total_column(counts, class_levels) %>%
    mutate(event = factor(event, levels = rows))
  data$label_colour <- tile_label_colour(data$n, colours = count_colours)
  strip <- tibble(condition_id = intersect(columns, names(editing))) %>%
    mutate(value = unname(editing[condition_id]),
           fill = grDevices::grey(1 - 0.6 * pmin(value, 100) / 100),
           text = ifelse(value > 60, "white", "black"))
  # Grey cell borders: the scale starts at white.
  ggplot(data, aes(condition_id, event, fill = n)) +
    geom_tile(colour = "grey85", linewidth = 0.15) +
    geom_text(aes(label = compact_count(n, digits = 0), colour = label_colour),
              size = minor_mm, family = font) +
    annotate("tile", x = strip$condition_id, y = editing_row, fill = strip$fill,
             colour = "white", linewidth = 0.15) +
    annotate("text", x = strip$condition_id, y = editing_row, label = round(strip$value),
             colour = strip$text, size = minor_mm, family = font) +
    scale_fill_gradient(low = count_colours[1], high = count_colours[2], trans = "log1p",
                        breaks = c(0, 10, 100, 1000), labels = scales::comma,
                        name = legend_title) +
    scale_colour_identity() +
    scale_x_discrete(limits = columns, labels = display_edit, expand = c(0, 0)) +
    scale_y_discrete(limits = rows, expand = c(0, 0),
                     labels = function(row) if (name_on_right) ifelse(row == editing_row, "", row) else row) +
    labs(x = NULL, y = "DSE type") +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(20, "mm"),
                                  title.position = "top", direction = "horizontal")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom", legend.box.spacing = unit(1, "pt")) +
    if (name_on_right) list(
      annotate("text", x = length(columns) + 0.7, y = editing_row, label = editing_row,
               hjust = 0, size = minor_mm, family = font),
      coord_cartesian(clip = "off"))
}

# Class fraction of each edit's called splicing events, one bar per edit in
# `columns`, drawn above panel_event_counts with the same columns.
panel_event_shares <- function(counts, columns, event_colours, legend_title = "DSE type") {
  data <- counts %>%
    group_by(condition_id) %>%
    mutate(total = sum(n_significant)) %>%
    ungroup() %>%
    filter(total > 0) %>%
    mutate(share = n_significant / total,
           event = factor(event, levels = rev(names(event_colours))))
  ggplot(data, aes(condition_id, share, fill = event)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(share >= 0.25, sprintf("%.0f", 100 * share), "")),
              position = position_stack(vjust = 0.5), size = minor_mm,
              family = font, colour = "white") +
    scale_fill_manual(values = event_colours, breaks = names(event_colours),
                      name = legend_title) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"),
                       expand = c(0, 0)) +
    scale_x_discrete(limits = columns, labels = display_edit) +
    # The tile range of panel_event_counts, so the bars sit over its columns.
    coord_cartesian(xlim = c(0.5, length(columns) + 0.5), expand = FALSE) +
    labs(x = NULL, y = "DSE type fraction (%)") +
    guides(fill = guide_legend(nrow = 1, title.position = "left")) +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          legend.position = "top", legend.box.spacing = unit(4, "pt"),
          legend.key.spacing.x = unit(4, "pt"),
          legend.text = element_text(size = minor_pt, margin = margin(l = 1.5)))
}

# The fill scale of a correlation matrix spans the r of the pairs of different
# edits, rounded out to 0.1; the diagonal is squished to the darkest colour.
# Without a negative pair the scale runs from `colours[2]` at the lowest r to
# `colours[3]`; with one it has `colours[2]` at 0 and `colours[1]` below, equally
# strong at equal distance from 0, and still spans only the r observed.
correlation_fill <- function(cells, colours, legend_title) {
  off_diagonal <- cells$value[cells$row != cells$column]
  lower <- floor(10 * min(off_diagonal, na.rm = TRUE)) / 10
  upper <- max(ceiling(10 * max(off_diagonal, na.rm = TRUE)) / 10, lower + 0.1)
  if (lower >= 0) {
    return(scale_fill_gradient(low = colours[2], high = colours[3], limits = c(lower, upper),
                               breaks = c(lower, upper), oob = scales::squish,
                               name = legend_title))
  }
  # The 0 label is dropped where it would run into the label of the low end.
  breaks <- if (-lower < 0.25 * (upper - lower)) c(lower, upper) else c(lower, 0, upper)
  scale_fill_gradient2(low = colours[1], mid = colours[2], high = colours[3], midpoint = 0,
                       limits = c(lower, upper), breaks = breaks,
                       oob = scales::squish, name = legend_title)
}

# The x layout shared by the clustered edit matrices (3c and 3h), in cells:
# the dendrogram, the edit names right aligned before the matrix, the matrix
# at 1 to n, and room for two value columns right of it. Both panels take
# their x range from here, so at one cell size they are equally wide and
# their matrices line up. `cell_mm`, the expected cell size, sets the room
# for the names.
# The r of the cells between two different edits at or above `label_from`,
# written as 100 r, since two digits at minor_pt fit a cell of 2.8 mm and
# ".62" does not; white on the darkest cells.
correlation_labels <- function(cells, label_from) {
  if (is.null(label_from)) return(NULL)
  off_diagonal <- cells %>% filter(row != column)
  shown <- off_diagonal %>%
    filter(value >= label_from) %>%
    mutate(label = round(100 * value),
           text = ifelse(value >= 0.8 * max(off_diagonal$value, na.rm = TRUE), "white", "black"))
  if (nrow(shown) == 0) return(NULL)
  annotate("text", x = shown$x, y = shown$y, label = shown$label, colour = shown$text,
           size = minor_mm, family = font)
}

clustered_matrix_frame <- function(order, cell_mm) {
  n <- length(order)
  name_right <- 0.5 - 1 / cell_mm
  leaf_x <- name_right - (1.1 * max(nchar(order)) + 1) / cell_mm
  dendrogram_room <- 3
  list(name_right = name_right, leaf_x = leaf_x, dendrogram_room = dendrogram_room,
       value_columns = n + c(1.45, 3.05), value_column_width = 1.5,
       xlim = c(leaf_x - dendrogram_room - 0.2, n + 3.85))
}

# Pearson correlation of the delta PSI profiles of two edits, lower triangle in
# the order of `tree`. Left to right: the dendrogram, the edit names, the
# matrix and each edit's gDNA editing, so similarity can be read against dose.
# `colours` gives the low, zero and high ends of the scale; `full` draws both
# triangles of the symmetric matrix.
panel_dpsi_similarity <- function(similarity, tree, editing,
                                  legend_title = "dPSI correlation (r)",
                                  cell_mm = 4, column_labels = TRUE,
                                  colours = c("#467db8", "#f7f7f7", "#e1475e"),
                                  full = FALSE, editing_label = "Edited gDNA (%)",
                                  label_from = NULL) {
  order <- tree$labels[tree$order]
  n <- length(order)
  cells <- expand_grid(row = seq_len(n), column = seq_len(n)) %>%
    filter(full | column <= row) %>%
    mutate(value = similarity[cbind(order[row], order[column])],
           x = column, y = n + 1 - row)
  strip <- tibble(y = n + 1 - seq_len(n), editing = unname(editing[order])) %>%
    mutate(fill = grDevices::grey(1 - 0.6 * pmin(editing, 100) / 100),
           text = ifelse(editing > 60, "white", "black"))
  frame <- clustered_matrix_frame(order, cell_mm)
  editing_x <- frame$value_columns[1]
  segments <- dendrogram_segments(tree)
  to_x <- function(height) frame$leaf_x - frame$dendrogram_room * height / max(tree$height)
  to_y <- function(position) n + 1 - position
  ggplot() +
    geom_tile(data = cells, aes(x, y, fill = value), colour = "white", linewidth = 0.15) +
    correlation_labels(cells, label_from) +
    annotate("tile", x = editing_x, y = strip$y, width = frame$value_column_width,
             height = 0.9, fill = strip$fill) +
    annotate("text", x = editing_x, y = strip$y, label = round(strip$editing),
             size = minor_mm, family = font, colour = strip$text) +
    annotate("text", x = frame$name_right, y = strip$y, label = display_edit(order), hjust = 1,
             size = minor_mm, family = font) +
    geom_segment(data = segments, aes(x = to_x(height), xend = to_x(height_end),
                                      y = to_y(position), yend = to_y(position_end)),
                 linewidth = 0.25, colour = "grey30") +
    correlation_fill(cells, colours, legend_title) +
    scale_x_continuous(breaks = c(if (column_labels) seq_len(n), editing_x),
                       labels = c(if (column_labels) display_edit(order), editing_label)) +
    coord_fixed(xlim = frame$xlim, ylim = c(0.5, n + 0.5), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(14, "mm"),
                                  title.position = "left", direction = "horizontal")) +
    print_theme + tile_axes + rotated_x +
    theme(axis.text.y = element_blank(), legend.position = "bottom",
          legend.box.spacing = unit(1, "pt"))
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
# The cells are literature_cell_mm wide and cell_mm tall: a value such as
# -.54 needs the width, and the rows stay those of the other grids.
literature_cell_mm <- 6
# One pie per literature gene and edit, one wedge per class. Every pie has the
# same radius. It used to grow with the events in the cell, which no key
# explained, so the pies now show the types of a cell and not how many events
# it holds.
PIE_RADIUS <- 0.34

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
# `count_title` names the bars; `class_key` adds a key of the event classes.
# `count_title_rise`, in cells above the top row, centres the title over the
# genes at that height; without it the title ends at the last gene.
panel_literature_classes <- function(calls, literature_symbols, rows, edits,
                                     event_colours, event_levels, min_edits = 4,
                                     count_title = "Edits (count)", class_key = FALSE,
                                     count_title_mm = minor_mm, count_title_rise = NULL) {
  gene_order <- literature_gene_order(calls, literature_symbols, edits, min_edits)
  per_cell <- calls %>%
    filter(gene %in% gene_order, condition_id %in% edits) %>%
    count(condition_id, gene, event, name = "events") %>%
    mutate(event = factor(event, levels = event_levels))
  totals <- per_cell %>%
    group_by(condition_id, gene) %>%
    summarise(total = sum(events), .groups = "drop")
  cells <- per_cell %>%
    left_join(totals, by = c("condition_id", "gene")) %>%
    arrange(condition_id, gene, event) %>%
    group_by(condition_id, gene) %>%
    mutate(end = cumsum(events) / total, start = end - events / total) %>%
    ungroup() %>%
    transmute(x = match(gene, gene_order), y = match(condition_id, rows),
              class = event, start, end, radius = PIE_RADIUS)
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
    geom_segment(data = tibble(y = unique(grid$y)),
                 aes(x = 0.75, xend = length(gene_order) + 0.25, y = y, yend = y),
                 colour = "grey92", linewidth = 0.2) +
    geom_polygon(data = wedges, aes(x, y, group = id, fill = class), colour = NA) +
    geom_rect(data = per_gene, aes(xmin = x - 0.35, xmax = x + 0.35, ymin = base,
                                   ymax = top), fill = "grey45") +
    geom_text(data = per_gene, aes(x, top, label = edits), vjust = -0.3,
              size = minor_mm, family = font) +
    (if (is.null(count_title_rise))
       annotate("text", x = length(gene_order) + 0.5, y = base + bar_room + 0.7,
                label = count_title, hjust = 1, vjust = 0, size = count_title_mm, family = font)
     else
       annotate("text", x = (length(gene_order) + 1) / 2, y = length(rows) + 0.5 + count_title_rise,
                label = count_title, size = count_title_mm, family = font)) +
    scale_fill_manual(values = event_colours, drop = FALSE, name = "DSE type",
                      guide = if (class_key) guide_legend(nrow = 1, title.position = "left")
                              else "none") +
    scale_x_continuous(breaks = seq_along(gene_order), labels = gene_order) +
    scale_y_continuous(breaks = seq_along(rows), labels = display_edit(rows)) +
    coord_fixed(xlim = c(0.5, length(gene_order) + 0.5),
                ylim = c(0.5, length(rows) + 0.5), expand = FALSE, clip = "off") +
    labs(x = "Known misspliced target", y = NULL) +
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

panel_literature_counts <- function(counts, rows,
                                    title = "Known targets\nmisspliced\n(count)",
                                    title_pt = minor_pt) {
  data <- counts %>%
    mutate(label = ifelse(is.na(genes), "no calls", genes))
  top <- max(data$genes, na.rm = TRUE)
  # The title is a grob in the top margin, beside the strips of the cohort and
  # pie panels, so the row scale and the row height stay those of the panels
  # beside it.
  title <- grid::textGrob(title, x = 0, y = 0, hjust = 0, vjust = 0,
                          gp = grid::gpar(fontsize = title_pt, fontfamily = font,
                                          lineheight = 0.9))
  ggplot(data, aes(y = condition_id)) +
    geom_col(aes(x = coalesce(genes, 0L)), width = 0.75, fill = "grey45") +
    geom_text(aes(x = coalesce(genes, 0L), label = label), hjust = -0.15,
              size = minor_mm, family = font) +
    annotation_custom(title, xmin = 0, xmax = 0, ymin = length(rows) + 0.8,
                      ymax = length(rows) + 0.8) +
    scale_x_continuous(limits = c(0, 1.9 * top), breaks = at_least_three_breaks,
                       expand = c(0, 0)) +
    scale_y_discrete(limits = rows, labels = display_edit) +
    # The rows of the cohort and pie panels, half a cell around the first and last.
    coord_cartesian(ylim = c(0.5, length(rows) + 0.5), expand = FALSE, clip = "off") +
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
# `cohort_order` and `cohort_labels`, named by cohort, set the columns and
# their names; `strip_names` and `strip_gap`, in cells, the strip rows;
# `size_title` the key of the shared counts. With `carriers_in_labels` the
# carriers follow each cohort's name in brackets and the strip keeps the
# events only, right over the grid. `class_box`, in cells above the top row,
# gives the bottom and top of a box with the class name.
panel_cohort_sharing <- function(pairs, klass, rows, q, samples = NULL,
                                 show_rows = TRUE, legend_title = NULL,
                                 legend_position = "bottom", exclude = character(),
                                 cohort_order = NULL, cohort_labels = NULL,
                                 strip_names = c("splicing events", "carriers"),
                                 strip_gap = 1.2,
                                 size_title = "Splicing events\nshared (count)",
                                 fill_colours = c("#ffffff", "#e1475e"),
                                 carriers_in_labels = FALSE, class_box = NULL,
                                 ring_label = sprintf("overlap\nFDR < %s", q)) {
  if (is.null(legend_title)) {
    klass_name <- if (klass == "joint") "" else paste0(klass, " ")
    legend_title <- sprintf("Cohort %ssplicing events\nshared with the edit (%%)",
                            klass_name)
  }
  data <- cohort_recovery(pairs, klass, rows, q) %>%
    filter(!cohort %in% exclude)
  cohorts <- if (is.null(cohort_order)) sort(unique(data$cohort)) else
    intersect(cohort_order, unique(data$cohort))
  data <- data %>% mutate(cohort = factor(cohort, levels = cohorts))
  tested <- cohort_tested_counts(pairs, klass, rows)
  carriers <- cohort_carrier_counts(samples)
  # Heights in cells. Rotated numbers of up to four characters, clear of the
  # panel tags that sit just above the grid. The long row name, splicing
  # events, takes the upper row so it clears the tag of the panel on the left.
  strip_y <- length(rows) + 1.6 + c(strip_gap, 0)
  strip <- tibble(cohort = factor(rep(cohorts, 2), levels = cohorts),
                  y = rep(strip_y, each = length(cohorts)),
                  label = c(compact_count(unname(tested[cohorts])),
                            if (is.null(carriers)) rep("", length(cohorts))
                            else compact_count(unname(carriers[cohorts]))))
  if (carriers_in_labels) {
    strip_y <- length(rows) + 1.7
    strip <- strip[seq_along(cohorts), ]
    strip$y <- strip_y
    strip_names <- strip_names[1]
    named <- if (is.null(cohort_labels)) setNames(cohorts, cohorts) else cohort_labels[cohorts]
    cohort_labels <- if (is.null(carriers)) named else
      setNames(sprintf("%s (%s)", named, compact_count(unname(carriers[cohorts]))), cohorts)
  }
  box <- if (is.null(class_box)) NULL else {
    box_y <- length(rows) + 0.5 + class_box
    list(annotate("rect", xmin = 0.5, xmax = length(cohorts) + 0.5, ymin = box_y[1],
                  ymax = box_y[2], fill = NA, colour = "black", linewidth = 0.25),
         annotate("text", x = (length(cohorts) + 1) / 2, y = mean(box_y), label = klass,
                  size = major_mm, family = font))
  }
  drawn <- data %>% filter(shared > 0)
  background <- expand_grid(cohort = factor(cohorts, levels = cohorts), edit = rows)
  figure <- ggplot() +
    box +
    geom_segment(data = tibble(y = seq_along(rows)),
                 aes(x = 0.75, xend = length(cohorts) + 0.25, y = y, yend = y),
                 inherit.aes = FALSE, colour = "grey92", linewidth = 0.2) +
    geom_point(data = drawn, aes(cohort, edit, size = shared, fill = recovered),
               shape = 21, stroke = 0.15, colour = "grey60") +
    geom_point(data = filter(drawn, significant),
               aes(cohort, edit, size = shared, colour = "ring"),
               shape = 21, fill = NA, stroke = 0.45) +
    geom_text(data = strip, aes(cohort, y, label = label), inherit.aes = FALSE,
              angle = 90, size = minor_mm, family = font) +
    annotate("text", x = 0.1, y = strip_y,
             label = if (show_rows) strip_names else "",
             hjust = 1, size = minor_mm, family = font) +
    scale_size(trans = "log10", range = c(0.8, 3.4),
               limits = c(1, max(100, drawn$shared)), breaks = c(1, 10, 100),
               name = size_title) +
    scale_fill_gradient(low = fill_colours[1], high = fill_colours[2], limits = c(0, NA),
                        breaks = c(0, 0.1, 0.2, 0.3, 0.4, 0.5),
                        labels = scales::label_percent(accuracy = 1),
                        name = legend_title) +
    scale_x_discrete(drop = FALSE,
                     labels = if (is.null(cohort_labels)) waiver() else cohort_labels) +
    scale_colour_manual(values = c(ring = "black"),
                        labels = display_level(ring_label), name = NULL) +
    scale_y_discrete(limits = rows, labels = display_edit) +
    labs(x = NULL, y = NULL) +
    coord_fixed(xlim = c(0.5, length(cohorts) + 0.5),
                ylim = c(0.5, length(rows) + 0.5), expand = FALSE, clip = "off") +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(20, "mm"),
                                  title.position = "top", direction = "horizontal",
                                  order = 1),
           size = guide_legend(title.position = "top", nrow = 1, order = 2,
                               override.aes = list(fill = "grey45", colour = NA)),
           colour = guide_legend(order = 3, override.aes = list(size = 2.4))) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = legend_position, legend.box.spacing = unit(1, "pt"),
          plot.margin = margin(3.3 * cell_mm, 1, 1, 1, "mm"))
  if (!show_rows) figure <- figure + no_row_labels
  figure
}

# One row per edit and gene called DE in `direction`, "up" or "down".
dge_direction_sets <- function(dge, edits, fdr, direction) {
  dge %>%
    filter(FDR < fdr, condition_id %in% edits,
           if (direction == "up") logFC > 0 else logFC < 0) %>%
    transmute(condition_id, item_id = gene_id, split = direction)
}

# Correlation of the expression shifts of every pair of edits over the genes
# DE in at least `min_edits` of them, and the tree clustered on it (average
# linkage on one minus r), with each edit's DEGs up and down. The shifts are
# mean log2 CPM differences from `counts` and the two edits of a pair are
# taken against different control conditions (split_control_correlation in
# similarity.R), so edits without an effect do not correlate through the
# shared controls. Genes DE in a single edit are noise in every other edit
# and are left out.
dge_similarity <- function(dge, edits, fdr, counts, samples, min_edits = 2) {
  called <- dge %>% filter(FDR < fdr, condition_id %in% edits)
  recurrent <- called %>% count(gene_id) %>% filter(n >= min_edits) %>% pull(gene_id)
  log_cpm <- library_log_cpm(counts[, c("gene_id", intersect(colnames(counts), samples$sample_id))])
  genes <- intersect(recurrent, rownames(log_cpm))
  similarity <- split_control_correlation(log_cpm[genes, , drop = FALSE], samples, edits)
  count_of <- function(direction) {
    table(factor(called$condition_id[sign(called$logFC) == direction], levels = edits))
  }
  list(similarity = similarity,
       tree = hclust(as.dist(1 - similarity), method = "average"),
       up = setNames(as.integer(count_of(1)), edits),
       down = setNames(as.integer(count_of(-1)), edits),
       genes = length(genes))
}

# The expression shift correlation in the order of its tree, on the frame of
# panel_dpsi_similarity: the dendrogram, the edit names, the full matrix, then
# each edit's up and down DEG counts, shaded by count on a log scale.
# `count_title`, when given, names the two count columns once, under their
# rotated "up" and "down".
panel_dge_similarity <- function(overlap, direction_colours, cell_mm = 4,
                                 colours = c("#882D77", "#f7f7f7", "#019E73"),
                                 legend_title = "Expression shift\ncorrelation (r)",
                                 count_title = NULL, label_from = NULL) {
  tree <- overlap$tree
  order <- tree$labels[tree$order]
  n <- length(order)
  cells <- expand_grid(row = seq_len(n), column = seq_len(n)) %>%
    mutate(value = overlap$similarity[cbind(order[row], order[column])],
           x = column, y = n + 1 - row)
  top <- log10(max(c(overlap$up, overlap$down)) + 1)
  shade <- function(count, colour) {
    strength <- log10(count + 1) / top
    grDevices::rgb(grDevices::colorRamp(c("white", colour))(strength), maxColorValue = 255)
  }
  frame <- clustered_matrix_frame(order, cell_mm)
  margin_x <- setNames(frame$value_columns, c("up", "down"))
  margin <- bind_rows(lapply(c("up", "down"), function(direction) {
    counts <- unname(overlap[[direction]][order])
    tibble(x = margin_x[[direction]], y = n + 1 - seq_len(n), count = counts,
           fill = shade(counts, direction_colours[[direction]]),
           text = ifelse(log10(counts + 1) / top > 0.6, "white", "black"))
  }))
  segments <- dendrogram_segments(tree)
  to_x <- function(height) frame$leaf_x - frame$dendrogram_room * height / max(tree$height)
  to_y <- function(position) n + 1 - position
  count_labels <- if (is.null(count_title)) c("DEGs up", "DEGs down") else c("Up", "Down")
  # Under the rotated "down", 6 pt text taking 1.1 mm a character.
  count_title_layer <- if (is.null(count_title)) NULL else
    annotate("text", x = mean(margin_x), y = 0.5 - (1.1 * nchar("down") + 2.4) / cell_mm,
             label = count_title, vjust = 1, size = minor_mm, family = font)
  ggplot() +
    geom_tile(data = cells, aes(x, y, fill = value), colour = "white", linewidth = 0.15) +
    correlation_labels(cells, label_from) +
    annotate("tile", x = margin$x, y = margin$y, width = frame$value_column_width,
             height = 0.9, fill = margin$fill) +
    annotate("text", x = margin$x, y = margin$y, label = compact_count(margin$count),
             size = minor_mm, family = font, colour = margin$text) +
    annotate("text", x = frame$name_right, y = n + 1 - seq_len(n), label = display_edit(order), hjust = 1,
             size = minor_mm, family = font) +
    geom_segment(data = segments, aes(x = to_x(height), xend = to_x(height_end),
                                      y = to_y(position), yend = to_y(position_end)),
                 linewidth = 0.25, colour = "grey30") +
    correlation_fill(cells, colours, legend_title) +
    count_title_layer +
    scale_x_continuous(breaks = margin_x, labels = count_labels) +
    coord_fixed(xlim = frame$xlim, ylim = c(0.5, n + 0.5), expand = FALSE, clip = "off") +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(14, "mm"),
                                  title.position = "left", direction = "horizontal")) +
    print_theme + tile_axes + rotated_x +
    theme(axis.text.y = element_blank(), legend.position = "bottom",
          legend.box.spacing = unit(1, "pt"))
}

# Genes with a called splicing event (DSE) that are also DE, against the count
# expected by chance, per edit and event class. The genes are those edgeR and
# rMATS both measured in the edit (`tested_events`: condition_id, event and gene
# of every tested event). Splicing calls depend on expression and on the
# number of events tested in a gene, so the expected count is summed over
# strata of `expression_bins` logCPM quantiles by tested events (capped at
# `max_events`), and the Mantel-Haenszel odds ratio and p are taken over the
# same strata. q is BH adjusted over the edits of a class. The rows of
# "all edits" pool the edits, with the edit as one more stratum.
dse_de_enrichment <- function(tested_events, calls, dge, edits, fdr, classes,
                              expression_bins = 10, max_events = 5) {
  genes_of <- function(edit, class) {
    tested <- tested_events %>%
      filter(condition_id == edit, class == "all" | event == class) %>%
      count(gene, name = "events")
    called <- calls %>%
      filter(condition_id == edit, class == "all" | event == class) %>%
      pull(gene)
    dge %>%
      filter(condition_id == edit) %>%
      distinct(gene_name, .keep_all = TRUE) %>%
      transmute(gene = gene_name, logCPM, de = FDR < fdr) %>%
      inner_join(tested, by = "gene") %>%
      mutate(dse = gene %in% called, edit = edit,
             stratum = paste(ntile(logCPM, expression_bins), pmin(events, max_events)))
  }
  enrichment <- function(genes) {
    expected <- genes %>%
      group_by(stratum) %>%
      summarise(expected = sum(dse) * sum(de) / n(), .groups = "drop")
    tables <- table(factor(genes$dse, c(TRUE, FALSE)), factor(genes$de, c(TRUE, FALSE)),
                    genes$stratum)
    informative <- apply(tables, 3, function(cells) sum(cells[1, ]) > 0 &&
                           sum(cells[, 1]) > 0 && sum(cells) > 1)
    test <- if (sum(informative) > 0)
      tryCatch(mantelhaen.test(tables[, , informative, drop = FALSE], exact = FALSE),
               error = function(e) NULL)
    counts <- c(genes = nrow(genes), dse = sum(genes$dse), de = sum(genes$de),
                observed = sum(genes$dse & genes$de))
    tibble(!!!as.list(counts), expected = sum(expected$expected),
           odds_ratio = if (is.null(test)) NA_real_ else unname(test$estimate),
           p = if (is.null(test)) NA_real_ else test$p.value)
  }
  bind_rows(lapply(classes, function(class) {
    per_edit <- lapply(edits, genes_of, class = class)
    pooled <- bind_rows(per_edit) %>% mutate(stratum = paste(edit, stratum))
    bind_rows(
      bind_rows(lapply(per_edit, enrichment)) %>%
        mutate(edit = edits, q = p.adjust(p, method = "BH")),
      enrichment(pooled) %>% mutate(edit = "all edits", q = p)) %>%
      mutate(class = class)
  }))
}

# The enrichment as a grid: edits in rows, the pooled row last, event classes
# in columns. Fill, log2 of observed over expected (0.5 added to both, limits
# +-`limit`), faded where q is at least `q_cut`; text, observed over expected
# genes, an asterisk at q < `q_cut`; grey, no test, the edit having no DSE or
# no DE gene in the class.
panel_dse_de_enrichment <- function(table, order, colours, limit = 2, q_cut = 0.05) {
  rows <- c(order, "all edits")
  data <- table %>%
    filter(edit %in% rows) %>%
    mutate(ratio = log2((observed + 0.5) / (expected + 0.5)),
           ratio = ifelse(is.na(odds_ratio), NA_real_, pmax(pmin(ratio, limit), -limit)),
           label = paste0(observed, "/", ifelse(expected < 10, sprintf("%.1f", expected),
                                                sprintf("%.0f", expected)),
                          ifelse(!is.na(q) & q < q_cut, "*", "")),
           significant = !is.na(q) & q < q_cut,
           row = factor(edit, levels = rev(rows)),
           column = factor(class, levels = unique(table$class)))
  ggplot(data, aes(column, row, fill = ratio)) +
    geom_tile(aes(alpha = significant), colour = "white", linewidth = 0.3) +
    geom_text(aes(label = label), size = minor_mm, family = font) +
    scale_alpha_manual(values = c(`FALSE` = 0.4, `TRUE` = 1), guide = "none") +
    geom_hline(yintercept = 1.5, linewidth = 0.4, colour = "grey30") +
    scale_fill_gradient2(low = colours[["low"]], mid = "white", high = colours[["high"]],
                         midpoint = 0, limits = c(-limit, limit), na.value = "grey85",
                         breaks = c(-limit, 0, limit),
                         name = "DSE genes also DE,\nlog2 observed\nover expected") +
    scale_x_discrete(position = "top") +
    scale_y_discrete(labels = display_edit) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(legend.position = "bottom", legend.key.height = unit(2, "mm"),
          legend.key.width = unit(6, "mm"))
}

# Every called splicing event in a gene that is DE in the same edit, among the
# genes edgeR and rMATS both measured there: one row per event, with its
# deltaPSI and refiltered rMATS FDR, the gene's edgeR statistics, and whether
# the gene is a known missplicing target.
dse_de_genes <- function(calls, dge, tested_events, edits, fdr, literature_symbols) {
  measured <- tested_events %>% distinct(condition_id, gene)
  de <- dge %>%
    filter(condition_id %in% edits, FDR < fdr) %>%
    distinct(condition_id, gene_name, .keep_all = TRUE) %>%
    transmute(condition_id, gene = gene_name, gene_id, logFC, logCPM, de_fdr = FDR)
  calls %>%
    filter(condition_id %in% edits) %>%
    semi_join(measured, by = c("condition_id", "gene")) %>%
    inner_join(de, by = c("condition_id", "gene")) %>%
    transmute(edit = condition_id, gene, gene_id, event, key, delta_psi, event_fdr,
              logFC, logCPM, de_fdr, known_target = toupper(gene) %in% literature_symbols) %>%
    arrange(factor(edit, levels = edits), gene, event)
}

# Genes with a DSE that are also DE: the known targets with any such edit and
# the other genes with at least `min_edits`. A dot per gene and edit, filled by
# the log2 fold change; the left column marks the known targets, the right one
# gives the classes of the gene's called events over the edits.
# `drop_empty_edits` leaves out the edits without a gene shown. Right of the
# edits, one column per event class in `class_colours`, filled where the gene
# has a called event of the class.
panel_dse_de_genes <- function(genes, order, direction_colours, class_colours, min_edits = 3,
                               limit = 0.5, drop_empty_edits = FALSE) {
  shown <- genes %>%
    group_by(gene) %>%
    summarise(edits = n_distinct(edit), known_target = first(known_target),
              .groups = "drop") %>%
    filter(known_target | edits >= min_edits) %>%
    arrange(!known_target, desc(edits), gene)
  if (drop_empty_edits) order <- intersect(order, genes$edit[genes$gene %in% shown$gene])
  # A blank column sets the classes apart from the edits.
  columns <- c("known target", order, " ", names(class_colours))
  rows <- rev(shown$gene)
  cells <- genes %>%
    filter(gene %in% shown$gene) %>%
    distinct(gene, edit, logFC) %>%
    mutate(row = factor(gene, levels = rows), column = factor(edit, levels = columns),
           fill = pmax(pmin(logFC, limit), -limit))
  marks <- shown %>%
    filter(known_target) %>%
    mutate(row = factor(gene, levels = rows), column = factor("known target", levels = columns))
  classes <- genes %>%
    filter(gene %in% shown$gene, event %in% names(class_colours)) %>%
    distinct(gene, event) %>%
    mutate(row = factor(gene, levels = rows), column = factor(event, levels = columns))
  ggplot(cells, aes(column, row)) +
    geom_tile(data = marks, fill = "grey30", width = 0.5, height = 0.7) +
    geom_point(aes(fill = fill), shape = 21, size = 2.2, stroke = 0.2, colour = "grey30") +
    geom_tile(data = classes, fill = unname(class_colours[classes$event]), width = 0.8,
              height = 0.8) +
    scale_fill_gradient2(low = direction_colours[["down"]], mid = "white",
                         high = direction_colours[["up"]], midpoint = 0,
                         limits = c(-limit, limit), breaks = c(-limit, 0, limit),
                         name = "LFC") +
    scale_x_discrete(drop = FALSE, labels = display_edit, position = "top",
                     expand = expansion(add = 0.6)) +
    scale_y_discrete(limits = rows) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    guides(fill = guide_colourbar(title.position = "top")) +
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.2),
          legend.position = "bottom", legend.key.height = unit(2, "mm"),
          legend.key.width = unit(6, "mm"))
}

# Per gene in `main_events` (gene, event, key), the event's PSI in every
# library of the controls and of the edits calling it, and the gene's log2
# fold change and DE call in those edits.
gene_event_usage <- function(library_psi, samples, main_events, calls, dge, edits, fdr) {
  controls <- samples$sample_id[samples$group == "control"]
  bind_rows(lapply(seq_len(nrow(main_events)), function(i) {
    main <- main_events[i, ]
    called_in <- intersect(edits, calls$condition_id[calls$key == main$key])
    library_psi %>%
      filter(key == main$key) %>%
      inner_join(samples %>% select(sample_id, condition_id), by = "sample_id") %>%
      filter(sample_id %in% controls | condition_id %in% called_in) %>%
      transmute(gene = main$gene, event = main$event, key = main$key, sample_id, psi,
                column = ifelse(sample_id %in% controls, "controls", condition_id))
  })) %>%
    left_join(dge %>%
                distinct(condition_id, gene_name, .keep_all = TRUE) %>%
                transmute(column = condition_id, gene = gene_name, logFC, de = FDR < fdr),
              by = c("column", "gene"))
}

# One column per gene: the class schematic, the event's PSI per library for the
# controls and the edits calling it (bar at the mean, a dot per library), and
# the gene's log2 fold change in those edits, an asterisk where DE at `fdr`
# (named in the caption). Only the first gene's axes carry titles.
panel_gene_events <- function(usage, genes, edits, event_colours, consequence_colours,
                              consequence_of, ncol = 4, fdr = 0.05) {
  one_gene <- function(this_gene) {
    first <- this_gene == genes[1]
    data <- usage %>% filter(gene == this_gene)
    columns <- c("controls", intersect(edits, data$column))
    data <- data %>% mutate(column = factor(column, levels = columns),
                            consequence = ifelse(column == "controls", "intergenic",
                                                 consequence_of[as.character(column)]))
    colours <- consequence_colours
    means <- data %>% group_by(column, consequence) %>% summarise(psi = mean(psi), .groups = "drop")
    changes <- data %>% filter(column != "controls") %>% distinct(column, consequence, logFC, de)
    coordinates <- wrapped_coordinate_label(data$key[1], data$event[1])
    schematic <- panel_splicing_schematic(event_colours, classes = unique(data$event)) +
      labs(title = this_gene, subtitle = coordinates) +
      theme(plot.title = element_text(size = major_pt, family = font, hjust = 0.5,
                                      margin = margin(b = 1, unit = "mm")),
            plot.subtitle = element_text(size = minor_pt, family = font, hjust = 0.5,
                                         margin = margin(b = 1, unit = "mm")),
            strip.text.y.left = element_blank(),
            plot.margin = margin(4, 3, 2, 3, "mm"))
    usage_plot <- ggplot(data, aes(column, 100 * psi)) +
      geom_col(data = means, aes(fill = consequence), width = 0.6) +
      geom_point(size = 0.5, colour = "black",
                 position = position_jitter(width = 0.12, height = 0, seed = 1)) +
      scale_fill_manual(values = colours, guide = "none") +
      scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
      labs(x = NULL, y = if (first) "PSI (%)" else NULL) +
      print_theme + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
    change_plot <- ggplot(changes, aes(column, logFC)) +
      geom_hline(yintercept = 0, linewidth = 0.25) +
      geom_col(aes(fill = consequence), width = 0.6) +
      # Over the bar when it rises and over the zero line when it falls, so
      # no asterisk reaches the edit names under the axis.
      geom_text(data = changes %>% filter(de), aes(y = pmax(logFC, 0), label = "*"),
                vjust = 0.3, size = asterisk_mm, family = font) +
      scale_fill_manual(values = colours, guide = "none") +
      scale_x_discrete(limits = columns, labels = display_edit, drop = FALSE) +
      scale_y_continuous(breaks = at_least_three_breaks,
                         expand = expansion(mult = c(0.1, 0.3))) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = if (first) "LFC" else NULL) +
      print_theme + rotated_x
    wrap_plots(schematic, usage_plot, change_plot, ncol = 1, heights = c(0.5, 1, 0.8))
  }
  wrap_plots(lapply(genes, one_gene), ncol = ncol)
}

# Each edit's day `day` fitness, the mean over the screen elements of the edit,
# as figure 4e reads it.
fitness_per_edit <- function(fitness, day) {
  fitness %>%
    filter(day == !!day) %>%
    group_by(condition_id) %>%
    summarise(fitness = mean(lfc_mean), .groups = "drop") %>%
    rename(edit = condition_id)
}

# Spearman rho of each edit's DSE class shares against fitness, with a
# permutation p over the edits.
class_share_fitness_tests <- function(features, fitness, permutations, seed) {
  classes <- c(events_se = "SE", events_a5ss = "A5SS", events_a3ss = "A3SS",
               events_mxe = "MXE", events_ri = "RI")
  shares <- features %>%
    filter(events_total > 0) %>%
    inner_join(fitness, by = "edit") %>%
    pivot_longer(all_of(names(classes)), names_to = "column", values_to = "events") %>%
    mutate(class = factor(classes[column], levels = classes),
           share = 100 * events / events_total)
  set.seed(seed)
  tests <- shares %>%
    group_by(class) %>%
    summarise(rho = cor(share, fitness, method = "spearman"),
              permutation_p = (1 + sum(replicate(permutations, abs(cor(
                share, sample(fitness), method = "spearman"))) >= abs(rho))) /
                (1 + permutations),
              edits = n(), .groups = "drop")
  list(shares = shares, tests = tests)
}

# One square scatter per class: the class share of each edit's DSEs against
# its fitness, rho and permutation p in the top right corner. `ncol` wraps the
# classes into that many columns, with the key in the empty last cell; one row
# with the key below otherwise. `label_edits` are named beside their points.
panel_class_share_fitness <- function(share_tests, consequence_colours, fitness_day,
                                      ncol = NULL, label_edits = character()) {
  stats <- share_tests$tests %>%
    transmute(strip = factor(class, levels = levels(share_tests$shares$class)),
              label = sprintf("rho %.2f\np %.2f", rho, permutation_p))
  data <- share_tests$shares %>% mutate(strip = class)
  ggplot(data, aes(share, fitness)) +
    geom_text(data = stats, aes(x = Inf, y = Inf, label = label), hjust = 1.05,
              vjust = 1.2, size = minor_mm, family = font, lineheight = 0.9) +
    geom_point(aes(colour = consequence), size = 1.1) +
    ggrepel::geom_text_repel(data = data %>% filter(edit %in% label_edits), aes(label = display_edit(edit)),
                             size = minor_mm, family = font, min.segment.length = 0,
                             segment.size = 0.2, segment.colour = "grey60",
                             box.padding = unit(0.6, "mm"), point.padding = unit(0.6, "mm"),
                             force = 2, max.overlaps = Inf, seed = 1) +
    facet_wrap(~ strip, nrow = if (is.null(ncol)) 1 else NULL, ncol = ncol,
               scales = "free_x") +
    scale_colour_manual(values = consequence_colours, labels = display_level,
                        name = "Consequence") +
    scale_x_continuous(breaks = at_least_three_breaks) +
    # Room above the points for the statistics.
    scale_y_continuous(breaks = scales::breaks_pretty(4),
                       expand = expansion(mult = c(0.05, 0.3))) +
    labs(x = "DSEs of the type (%)",
         y = sprintf("Fitness, day %d (LFC)", fitness_day)) +
    print_theme + square +
    if (is.null(ncol)) theme(legend.position = "bottom") else
      theme(legend.position = "inside", legend.position.inside = c(1, 0),
            legend.justification = c(1, 0), legend.margin = margin(0, 0, 0, 0),
            legend.key.spacing.y = unit(0, "pt"),
            # The strip text is wider than a narrow panel and runs into the gap.
            panel.spacing.x = unit(4, "mm"), strip.clip = "off")
}

# Edits ordered by fitness, most depleted first, with the values behind the
# variant classes of the text: HEAT 4-7 membership and splicing profile as
# strips, then editing, DEG and DSE counts and the class shares of the DSEs.
# Every cell prints its value, so the shading carries no legend.
panel_edit_classes <- function(features, fitness, heat_window, ramp, strip_colours) {
  data <- features %>%
    left_join(fitness, by = "edit") %>%
    mutate(region = ifelse(residue >= heat_window[["start"]] & residue <= heat_window[["end"]],
                           "HEAT 4-7", "outside HEAT 4-7"),
           profile = case_when(is.na(splicing_profile) ~ "no events",
                               splicing_profile == "A3SS upstream" ~ "A3SS upstream",
                               TRUE ~ "SE"))
  order <- data %>% arrange(fitness) %>% pull(edit)
  shares <- c(events_se = "SE", events_a5ss = "A5SS", events_a3ss = "A3SS",
              events_mxe = "MXE", events_ri = "RI")
  column_levels <- c("day 19", "gDNA (%)", "DEGs", "DSEs", shares, "A3SS up")
  percent <- function(x) ifelse(is.na(x), "", sprintf("%.0f", x))
  long <- bind_rows(
    data %>% transmute(edit, group = "fitness", column = "day 19", value = fitness,
                       label = sprintf("%.1f", fitness)),
    data %>% transmute(edit, group = "editing", column = "gDNA (%)", value = editing_gdna_pct,
                       label = percent(editing_gdna_pct)),
    data %>% transmute(edit, group = "magnitude", column = "DEGs", value = log10(de_total + 1),
                       label = compact_count(de_total)),
    data %>% transmute(edit, group = "magnitude", column = "DSEs",
                       value = log10(events_total + 1), label = compact_count(events_total)),
    data %>%
      pivot_longer(all_of(names(shares)), names_to = "key", values_to = "n") %>%
      transmute(edit, group = "DSE types (%)", column = shares[key],
                value = ifelse(events_total > 0, 100 * n / events_total, NA_real_),
                label = percent(value)),
    data %>% transmute(edit, group = "DSE types (%)", column = "A3SS up",
                       value = 100 * a3ss_upstream_share, label = percent(value))) %>%
    mutate(edit = factor(edit, levels = rev(order)),
           group = factor(group, levels = c("fitness", "editing", "magnitude",
                                            "DSE types (%)")),
           column = factor(column, levels = column_levels))
  tiles <- function(group_name, scale, names = FALSE) {
    ggplot(filter(long, group == group_name), aes(column, edit)) +
      geom_tile(aes(fill = value), colour = "white", linewidth = 0.3) +
      geom_text(aes(label = label), size = minor_mm, family = font) +
      scale +
      facet_grid(~ group) +
      labs(x = NULL, y = NULL) +
      print_theme + tile_axes + rotated_x +
      theme(strip.text = element_text(size = major_pt), legend.position = "none",
            axis.text.y = if (names) element_text(size = minor_pt) else element_blank())
  }
  strips <- data %>%
    transmute(edit = factor(edit, levels = rev(order)), `HEAT 4-7` = region, profile) %>%
    pivot_longer(-edit, names_to = "strip", values_to = "class") %>%
    mutate(strip = factor(strip, levels = c("HEAT 4-7", "profile")))
  strip_panel <- ggplot(strips, aes(strip, edit, fill = class)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    scale_fill_manual(values = strip_colours, labels = display_level, name = NULL) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes + rotated_x +
    theme(axis.text.y = element_blank(), axis.text.x = element_blank(),
          legend.position = "bottom", legend.direction = "vertical") +
    guides(fill = guide_legend(ncol = 1))
  wrap_plots(
    tiles("fitness", scale_fill_gradient2(low = ramp[["dpsi_low"]], mid = "white",
                                          high = ramp[["dpsi_high"]], midpoint = 0),
          names = TRUE),
    strip_panel,
    tiles("editing", scale_fill_gradient(low = "white", high = ramp[["editing_high"]],
                                         limits = c(0, 100))),
    tiles("magnitude", scale_fill_gradient(low = "white", high = "grey45")),
    tiles("DSE types (%)", scale_fill_gradient(low = "white", high = ramp[["viridis_25"]],
                                                 limits = c(0, 100), na.value = "grey95")),
    nrow = 1, widths = c(1, 2, 1, 2, 6))
}

# Genes DE in both edits of a pair: up in both below the diagonal, down in
# both above it, the count as the colour on a log scale, red
# for up and blue for down. Counts, not a ratio to a set size, so a pair of
# small sets does not reach the top of the scale. Two columns right of the
# grid give each edit's own up and down counts.
panel_dge_overlap <- function(dge, order, fdr, ramp) {
  sets <- lapply(c(up = "up", down = "down"), function(direction) {
    calls <- dge_direction_sets(dge, order, fdr, direction)
    split(calls$item_id, factor(calls$condition_id, levels = order))
  })
  n <- length(order)
  cells <- expand_grid(row = seq_len(n), column = seq_len(n)) %>%
    filter(row != column) %>%
    mutate(direction = ifelse(row > column, "up", "down"))
  cells$shared <- mapply(function(direction, row, column) {
    length(intersect(sets[[direction]][[order[row]]], sets[[direction]][[order[column]]]))
  }, cells$direction, cells$row, cells$column)
  top <- log10(max(cells$shared, 1) + 1)
  cells <- cells %>%
    mutate(signed = ifelse(direction == "up", 1, -1) * log10(shared + 1),
           x = column, y = n + 1 - row)
  steps <- c(10, 100, 1000)
  steps <- steps[log10(steps + 1) <= top]
  key_counts <- c(-rev(steps), 0, steps)
  key_labels <- scales::comma(abs(key_counts))
  key_labels[1] <- paste0(key_labels[1], "\ndown")
  key_labels[length(key_labels)] <- paste0(key_labels[length(key_labels)], "\nup")
  diagonal <- tibble(x = seq_len(n), y = n + 1 - seq_len(n))
  own_x <- n + c(up = 1.4, down = 3)
  own <- tibble(y = rep(n + 1 - seq_len(n), 2),
                x = rep(own_x, each = n),
                label = compact_count(c(lengths(sets$up), lengths(sets$down))),
                colour = rep(c(ramp[["dpsi_high"]], ramp[["dpsi_low"]]), each = n))
  ggplot() +
    geom_tile(data = cells, aes(x, y, fill = signed), colour = "white", linewidth = 0.15) +
    geom_tile(data = diagonal, aes(x, y), fill = "grey92", colour = "white", linewidth = 0.15) +
    annotate("text", x = own$x, y = own$y, label = own$label, colour = own$colour,
             size = minor_mm, family = font) +
    scale_fill_gradient2(low = ramp[["dpsi_low"]], mid = "white", high = ramp[["dpsi_high"]],
                         midpoint = 0, limits = c(-top, top), na.value = "grey97",
                         breaks = sign(key_counts) * log10(abs(key_counts) + 1),
                         labels = key_labels,
                         name = "Genes DE in both edits\n(count, log scale)") +
    scale_x_continuous(breaks = c(seq_len(n), own_x),
                       labels = c(display_edit(order), "DE up", "DE down"),
                       expand = c(0, 0), position = "top") +
    scale_y_continuous(breaks = n + 1 - seq_len(n), labels = display_edit(order), expand = c(0, 0)) +
    coord_fixed(clip = "off") +
    labs(x = NULL, y = NULL) +
    guides(fill = guide_colourbar(barheight = unit(2, "mm"), barwidth = unit(30, "mm"),
                                  title.position = "left", direction = "horizontal")) +
    print_theme + tile_axes +
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5),
          legend.position = "bottom", plot.margin = margin(3, 3, 3, 3))
}

# Figure 4 ---------------------------------------------------------------

# Gained cryptic acceptors against the cryptic acceptors of every tested A3SS
# event, in a window of `upstream_nt` before and `downstream_nt` after the AG.
# Left, one difference logo per edit with at least `min_logo` windows: letter
# height is the edit's base frequency minus the background's, in percentage
# points; an asterisk marks a position whose base composition differs from the
# background (chi-square, Bonferroni over the window). Right, the frequency of
# `base` at `position` per edit with at least `min_point` windows, Wilson 95%
# interval, filled where it passes the same Bonferroni threshold (binomial
# against the background); below, the power of that test at the frequency of
# the largest edit, by number of windows. Bits are left out: at these window
# counts they overstate information (ADR 0024).
panel_acceptor_logos <- function(windows, order_down, min_logo = 50, min_point = 10,
                                 upstream_nt = 30, downstream_nt = 5,
                                 position = -15, base = "A", window_upstream = 50,
                                 widths = c(3, 1.1), parts = FALSE) {
  bases <- c("A", "C", "G", "T")
  all_offsets <- c(seq(-window_upstream, -1), seq_len(downstream_nt))
  shown <- which(all_offsets >= -upstream_nt)
  offsets <- all_offsets[shown]
  windows <- windows %>% mutate(edit = sub("_vs_.*$", "", contrast))
  background <- windows$sequence[windows$role == "background_cryptic"]
  cryptic <- windows %>% filter(role == "cryptic")
  base_counts <- function(sequences) {
    letters_at <- do.call(rbind, strsplit(sequences, "", fixed = TRUE))[, shown, drop = FALSE]
    counts <- vapply(seq_along(shown), function(i)
      table(factor(letters_at[, i], levels = bases)), numeric(4))
    rownames(counts) <- bases
    counts
  }
  background_counts <- base_counts(background)
  background_frequency <- sweep(background_counts, 2, colSums(background_counts), "/")
  sizes <- sort(table(cryptic$edit), decreasing = TRUE)
  logo_edits <- names(sizes)[sizes >= min_logo]
  differences <- lapply(setNames(logo_edits, logo_edits), function(edit) {
    counts <- base_counts(cryptic$sequence[cryptic$edit == edit])
    p_values <- vapply(seq_along(shown), function(i) {
      table_i <- rbind(counts[, i], background_counts[, i])
      table_i <- table_i[, colSums(table_i) > 0, drop = FALSE]
      if (ncol(table_i) < 2) return(1)
      suppressWarnings(chisq.test(table_i)$p.value)
    }, numeric(1))
    list(height = 100 * (sweep(counts, 2, colSums(counts), "/") - background_frequency),
         marked = which(p_values < 0.05 / length(shown)), n = sum(cryptic$edit == edit))
  })
  limit <- max(abs(unlist(lapply(differences, function(x) colSums(pmax(x$height, 0))))),
               abs(unlist(lapply(differences, function(x) colSums(pmin(x$height, 0))))))
  limit <- ceiling(limit / 10) * 10
  breaks <- which(offsets %% 5 == 0 | offsets == 1)
  logos <- lapply(logo_edits, function(edit) {
    x <- differences[[edit]]
    ggseqlogo::ggseqlogo(x$height, method = "custom", seq_type = "dna") +
      geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
      annotate("text", x = x$marked, y = limit * 1.05, label = "*",
               size = logo_asterisk_mm, family = font, vjust = 0.6) +
      scale_x_continuous(breaks = breaks, labels = offsets[breaks],
                         expand = expansion(mult = 0.01)) +
      scale_y_continuous(limits = c(-limit, limit * 1.15), breaks = c(-limit, 0, limit)) +
      labs(title = sprintf("%s, gained cryptic acceptors (n = %s)\nagainst background (n = %s)",
                           edit, scales::comma(x$n), scales::comma(length(background))),
           x = "Position from the first exonic base (nt)",
           y = "Frequency over\nbackground (pp)") +
      print_theme +
      theme(legend.position = "none", plot.title = element_text(hjust = 0))
  })
  column <- which(all_offsets == position)
  alpha <- 0.05 / length(shown)
  background_share <- mean(substr(background, column, column) == base)
  at_position <- cryptic %>%
    group_by(edit) %>%
    summarise(n = n(), hits = sum(substr(sequence, column, column) == base), .groups = "drop") %>%
    filter(n >= min_point) %>%
    mutate(percent = 100 * hits / n,
           p_value = mapply(function(k, n) binom.test(k, n, background_share)$p.value, hits, n),
           detected = p_value < alpha) %>%
    bind_cols(wilson_percent(.$hits, .$n)) %>%
    mutate(edit = order_down(edit)) %>%
    filter(!is.na(edit))
  points <- ggplot(at_position, aes(percent, edit)) +
    geom_vline(xintercept = 100 * background_share, linetype = "dashed", linewidth = 0.25,
               colour = "grey40") +
    geom_linerange(aes(xmin = low, xmax = high), colour = "grey60", linewidth = 0.4) +
    geom_point(aes(shape = detected), size = 1.4, colour = "grey10", fill = "grey10") +
    geom_text(aes(x = 100, label = paste("n =", n)), hjust = 0, size = minor_mm,
              family = font) +
    annotate("text", x = 100 * background_share, y = nrow(at_position) + 0.7,
             label = "background", hjust = 0.5, vjust = 0, size = minor_mm, family = font) +
    scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1), guide = "none") +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    scale_y_discrete(labels = display_edit, drop = TRUE) +
    coord_cartesian(clip = "off") +
    labs(x = sprintf("%s at %d\n(%% of gained acceptors)", base, position), y = NULL) +
    print_theme +
    theme(plot.margin = margin(5, 14, 2, 3, "mm"))
  largest <- at_position %>% slice_max(n, n = 1, with_ties = FALSE)
  grid_n <- round(10^seq(log10(5), log10(500), length.out = 60))
  power_at <- function(n) power.prop.test(n = n, p1 = background_share,
                                          p2 = largest$hits / largest$n,
                                          sig.level = alpha)$power
  curve <- tibble(n = grid_n, power = 100 * vapply(grid_n, power_at, numeric(1)))
  at_position$power <- 100 * vapply(at_position$n, power_at, numeric(1))
  label_n <- min(grid_n)
  power <- ggplot(curve, aes(n, power)) +
    geom_line(colour = "grey50", linewidth = 0.4) +
    geom_point(data = at_position, aes(shape = detected), size = 1.4, colour = "grey10",
               fill = "grey10") +
    # The points follow the curve from bottom left to top right, so the names
    # are stacked in the empty corner above it, each tied to its point.
    ggrepel::geom_text_repel(data = at_position, aes(label = display_edit(edit)), size = minor_mm,
                             family = font, min.segment.length = 0, segment.size = 0.2,
                             segment.colour = "grey60", box.padding = 0.1, hjust = 0,
                             nudge_x = log10(label_n) - log10(at_position$n),
                             direction = "y", ylim = c(25, 100), max.overlaps = Inf,
                             seed = 1) +
    scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 1),
                       labels = display_level(c(`TRUE` = "detected", `FALSE` = "not detected")),
                       name = NULL) +
    scale_x_log10(breaks = c(10, 30, 100, 300)) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
    labs(x = "Gained acceptors (count)",
         y = sprintf("Power at %s frequency (%%)", display_edit(largest$edit))) +
    print_theme + square + scatter_key
  if (parts) return(list(logos = wrap_plots(logos, ncol = 1), points = points, power = power))
  # Neither plot is square: the upper one needs a text line per edit and the
  # lower one room for the edit names beside its curve.
  wrap_elements(full = wrap_plots(wrap_plots(logos, ncol = 1),
                                  wrap_plots(points, power, ncol = 1, heights = c(1, 1.15)),
                                  widths = widths))
}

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
# No significance mark: the permutation null over the event universe calls a
# pair sharing one event enriched, so the outlines said nothing about size.
panel_jaccard <- function(sharing, column, legend, values = "similarity",
                          transform = "identity") {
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

  as_long <- function(matrix_values, value_name) {
    as.data.frame(as.table(matrix_values)) %>%
      rename(edit_a = Var1, edit_b = Var2, !!value_name := Freq)
  }
  data <- as_long(similarity, "value") %>%
    left_join(as_long(shared, "shared"), by = c("edit_a", "edit_b")) %>%
    mutate(across(c(edit_a, edit_b), ~ factor(as.character(.x), levels = order)),
           diagonal = as.integer(edit_a) == as.integer(edit_b),
           shared = ifelse(diagonal, own_size[as.character(edit_a)], shared),
           value = ifelse(diagonal, 1, value))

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
             label = dplyr::case_when(
               is.na(value) | value < 0.005 ~ "",
               value >= 1 ~ "1",
               TRUE ~ sub("^0", "", sprintf("%.2f", value))))
    scale_fill <- scale_fill_viridis_c(name = legend, na.value = "grey93",
                                       limits = c(0, 1), trans = transform,
                                       breaks = c(0, 0.05, 0.2, 0.5, 1))
    transform_function <- scales::as.transform(transform)$transform
    text_colour <- tile_label_colour(data$shown, transform_function, c(0, 1))
  }
  data$label_colour <- text_colour

  ggplot(data, aes(edit_a, edit_b, fill = shown)) +
    geom_tile(colour = "white", linewidth = 0.15) +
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
# `flipped` puts the edits along x and the counts over the bars.
panel_shift_direction <- function(direction, order_down, ramp, min_shift, max_shift,
                                  flipped = FALSE) {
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
              inherit.aes = FALSE, hjust = if (flipped) 0.5 else -0.2,
              vjust = if (flipped) -0.4 else 0.5, size = minor_mm, family = font) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    scale_y_discrete(labels = display_edit) +
    (if (flipped) coord_flip()) +
    scale_fill_manual(values = fills, labels = display_level, name = "Gained acceptor") +
    labs(x = sprintf("A3SS splicing events shifted %d to %d nt (count)", min_shift, max_shift),
         y = NULL) +
    print_theme + (if (flipped) rotated_x) +
    theme(legend.position = "bottom") +
    guides(fill = guide_legend(ncol = 2, title.position = "top"))
}

# As the structure scope of config/palette.tsv.
structure_group_colours <- c(`HEAT 4-7` = "#882d77", `other` = "#a8a9aa")

# Each modelled edit against the RNA and the SF3b partners.
panel_structure_distances <- function(placement, order_down) {
  targets <- c(branch_point_A = "branch point A", pre_mrna_A = "pre-mRNA",
               u2_snrna_A = "U2 snRNA", phf5a_bound = "PHF5A")
  data <- placement %>%
    filter(as.logical(modelled_bound), condition_id %in% levels(order_down(condition_id))) %>%
    transmute(condition_id, heat = ifelse(as.logical(heat_4_7), "HEAT 4-7", "other"),
              across(all_of(names(targets)), as.numeric)) %>%
    pivot_longer(all_of(names(targets)), names_to = "target", values_to = "distance") %>%
    mutate(target = factor(targets[target], levels = targets),
           condition_id = order_down(condition_id))
  ggplot(data, aes(distance, condition_id, colour = heat)) +
    geom_vline(xintercept = c(4.5, 8), linetype = "dashed", linewidth = 0.25,
               colour = "grey60") +
    geom_point(size = 1.3) +
    geom_text(aes(label = sprintf("  %.0f", distance)), hjust = 0,
              size = minor_mm, family = font) +
    facet_wrap(~ target, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = structure_group_colours, labels = display_level,
                        name = NULL) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.02, 0.18))) +
    labs(x = "Nearest atom distance in PDB 9K1R (\u00c5)", y = NULL) +
    print_theme +
    theme(legend.position = "bottom", panel.spacing = unit(4, "pt"))
}


# Supplementary figures ---------------------------------------------------

# One point per library, every edit named at the mean of its libraries.
# Synonymous libraries are drawn last, so the missense points do not cover them.
# `box_padding` and `force` tune the name placement for smaller panels.
# `key_levels` are the consequences of the colour key, for a key shared with
# a panel that has more of them.
panel_allele_agreement <- function(alleles, consequence_colours, box_padding = 0.45,
                                   force = 4, key_levels = NULL) {
  data <- alleles %>%
    mutate(rna = 100 * alt_fraction) %>%
    arrange(consequence == "synonymous")
  # One name per edit at the centre of its replicates; the replicates carry
  # empty labels so the names are kept off them too.
  labels <- bind_rows(
    data %>%
      group_by(condition_id) %>%
      summarise(editing_eff = mean(editing_eff), rna = mean(rna), .groups = "drop") %>%
      # Spaced, so the name box measured for the layout reaches the printed ends.
      mutate(label = paste0(" ", display_edit(condition_id), " ")),
    data %>% transmute(condition_id, editing_eff, rna, label = "")) %>%
    # Names start away from the diagonal, on their side of it, where the dots
    # are fewer.
    mutate(side = ifelse(rna >= editing_eff, 1, -1),
           nudge_x = ifelse(label == "", 0, -5 * side),
           nudge_y = ifelse(label == "", 0, 5 * side),
           # Inside the axis limits, which drop a name nudged under zero.
           nudge_y = ifelse(rna + nudge_y < 3, 5, nudge_y))
  ggplot(data, aes(editing_eff, rna)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60",
                linewidth = 0.25) +
    geom_point(aes(colour = consequence), size = 1.2, alpha = 0.85, show.legend = TRUE) +
    ggrepel::geom_text_repel(data = labels, aes(label = label),
                             nudge_x = labels$nudge_x, nudge_y = labels$nudge_y,
                             size = minor_mm, family = font, min.segment.length = 0,
                             max.overlaps = Inf, box.padding = box_padding,
                             point.padding = 0.4, point.size = 2, force_pull = 0.3,
                             force = force, max.iter = 1e6, max.time = 10,
                             segment.colour = "grey50", segment.size = 0.2,
                             seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = consequence_colours, labels = display_level, name = NULL,
                        limits = if (is.null(key_levels)) waiver() else key_levels) +
    # Every replicate is under 80% on both axes.
    scale_x_continuous(limits = c(0, 80), breaks = seq(0, 80, 20)) +
    scale_y_continuous(limits = c(0, 80), breaks = seq(0, 80, 20)) +
    labs(x = "Editing in gDNA (%)", y = "RNA editing (%)") +
    print_theme + square + scatter_key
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
  strips <- data %>%
    group_by(condition_id) %>%
    summarise(label = sprintf("%s\nn = %d\n%.0f%% agree", display_edit(condition_id[1]), n(),
                              100 * mean(sign(logFC) == sign(delta_psi))),
              .groups = "drop")
  data$condition_id <- factor(strips$label[match(data$condition_id, strips$condition_id)],
                              levels = strips$label[match(levels(data$condition_id),
                                                          strips$condition_id)])
  named <- data %>%
    filter(literature == "literature") %>%
    group_by(condition_id) %>%
    slice_max(abs(delta_psi) + abs(logFC), n = 3, with_ties = FALSE) %>%
    ungroup()
  ggplot(data, aes(delta_psi, logFC)) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.2) +
    geom_vline(xintercept = 0, colour = "grey75", linewidth = 0.2) +
    ggrastr::rasterise(
      geom_point(data = filter(data, literature == "other"),
                 aes(colour = literature), size = 0.3, alpha = 0.35),
      dpi = 300) +
    geom_point(data = filter(data, literature == "literature"),
               aes(colour = literature), size = 0.6, alpha = 0.9) +
    ggrepel::geom_text_repel(data = named,
                             aes(label = gene), size = minor_mm, family = font,
                             min.segment.length = 0, segment.size = 0.2, force = 6,
                             segment.colour = "grey60", box.padding = 0.5,
                             max.overlaps = Inf, seed = 1) +
    facet_wrap(~ condition_id, ncol = ncol) +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5),
                       expand = expansion(mult = 0.12)) +
    scale_colour_manual(values = literature_colours, name = NULL,
                        labels = display_level(c(literature = "known missplicing target",
                                                 other = "other gene"))) +
    labs(x = "dPSI of the strongest called event (PSI)",
         y = "Expression LFC") +
    print_theme + square +
    theme(legend.position = "bottom", panel.spacing = unit(2, "pt"),
          legend.box.spacing = unit(1, "pt")) +
    guides(colour = guide_legend(override.aes = list(size = 1.4, alpha = 1)))
}

# Genes called DE on both platforms per edit, the matched screen edit as a dot
# and every mismatched screen edit as the grey range with its median as a
# tick, so the overlap is read against the overlap any edit pair gives. The
# columns on the right give the percentage of those genes with a fold change
# of the same sign, matched and median mismatched. Edits with no matched gene
# are left out.
panel_sign_agreement <- function(sign_pairs, edit_levels) {
  matched <- sign_pairs %>%
    filter(pair == "matched", screen_edit %in% edit_levels, genes_called_both > 0) %>%
    transmute(condition_id = screen_edit, genes = genes_called_both,
              same = fraction_same_sign)
  mismatched <- sign_pairs %>%
    filter(pair == "mismatched", screen_edit %in% matched$condition_id) %>%
    group_by(condition_id = screen_edit) %>%
    summarise(low = min(genes_called_both), high = max(genes_called_both),
              middle = median(genes_called_both),
              same = median(fraction_same_sign, na.rm = TRUE), .groups = "drop")
  levels_shown <- rev(intersect(edit_levels, matched$condition_id))
  matched$condition_id <- factor(matched$condition_id, levels = levels_shown)
  mismatched$condition_id <- factor(mismatched$condition_id, levels = levels_shown)
  # Counts of zero sit at 0.5 on the log axis, left of the first tick.
  floor_at <- function(x) pmax(x, 0.5)
  # The count is written right of the dot or the range, whichever ends later.
  matched <- matched %>%
    left_join(select(mismatched, condition_id, high), by = "condition_id") %>%
    mutate(label_x = pmax(genes, floor_at(coalesce(high, 0))))
  top <- max(c(matched$genes, mismatched$high))
  column_x <- 10^(log10(top) + c(1.1, 2))
  header_y <- length(levels_shown) + 0.9
  marks <- c(`same edit` = "grey10", `other edits, median` = "grey45",
             `other edits, range` = "grey80")
  ggplot() +
    geom_linerange(data = mismatched, aes(y = condition_id, xmin = floor_at(low),
                                          xmax = floor_at(high),
                                          colour = "other edits, range"),
                   linewidth = 1.6, key_glyph = "path") +
    geom_point(data = mismatched, aes(floor_at(middle), condition_id,
                                      colour = "other edits, median"),
               shape = 124, size = 2.2) +
    geom_point(data = matched, aes(genes, condition_id, colour = "same edit"), size = 1.4) +
    scale_colour_manual(values = marks, breaks = names(marks), labels = display_level,
                        name = "Screen edit") +
    guides(colour = guide_legend(nrow = 2, title.position = "top",
                                 override.aes = list(shape = c(16, 124, NA)))) +
    geom_text(data = matched, aes(label_x, condition_id, label = paste("n =", genes)),
              hjust = -0.2, size = minor_mm, family = font) +
    geom_text(data = matched, aes(column_x[1], condition_id,
                                  label = sprintf("%.0f", 100 * same)),
              size = minor_mm, family = font) +
    geom_text(data = mismatched, aes(column_x[2], condition_id,
                                     label = ifelse(is.na(same), "",
                                                    sprintf("%.0f", 100 * same))),
              size = minor_mm, family = font) +
    annotate("text", x = column_x, y = header_y,
             label = c("same\ndirection (%)\nsame", "\n\nothers"),
             vjust = 0, size = minor_mm, family = font, lineheight = 0.9) +
    scale_y_discrete(labels = display_edit) +
    scale_x_log10(breaks = c(1, 10, 100, 1000), labels = scales::comma,
                  expand = expansion(mult = c(0.02, 0.05))) +
    coord_cartesian(clip = "off") +
    labs(x = "DEGs in total RNA-seq\nand scPE-seq (count)", y = NULL) +
    print_theme + theme(plot.margin = margin(12, 3, 3, 3, "mm"), legend.position = "bottom")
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
                             min_reads, fill_colours = c("#ffffff", "#e1475e")) {
  totals <- calibration_slice(calibration, min_delta_psi)
  null <- totals %>%
    filter(contrast %in% control_contrast) %>%
    select(min_reads_per_replicate, null = calls)
  data <- totals %>%
    mutate(condition_id = sub("_vs_.*$", "", contrast)) %>%
    filter(condition_id %in% edit_levels) %>%
    inner_join(null, by = "min_reads_per_replicate") %>%
    mutate(false_rate = ifelse(calls > 0, 100 * null / calls, NA_real_),
           condition_id = factor(condition_id, levels = edit_levels),
           threshold = factor(min_reads_per_replicate))
  data$label_colour <- tile_label_colour(coalesce(data$false_rate, 0), colours = fill_colours)
  chosen <- data %>% filter(min_reads_per_replicate == min_reads)
  ggplot(data, aes(condition_id, threshold, fill = false_rate)) +
    geom_tile(colour = "grey85", linewidth = 0.15) +
    geom_tile(data = chosen, fill = NA, colour = "black", linewidth = 0.5) +
    geom_text(aes(label = ifelse(is.na(false_rate), "", sprintf("%.0f", false_rate)),
                  colour = label_colour),
              size = minor_mm, family = font) +
    scale_fill_gradient(low = fill_colours[1], high = fill_colours[2], trans = "log1p",
                        breaks = c(0, 5, 25, 100, 400), na.value = "grey93",
                        name = "Control/variant\nDSEs (%)") +
    scale_colour_identity() +
    scale_x_discrete(labels = display_edit, expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = "Min. reads/replicate") +
    coord_fixed() +
    guides(fill = guide_colourbar(barheight = unit(18, "mm"), barwidth = unit(2, "mm"),
                                  title.position = "top")) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "right")
}

# The design and the analysis steps as boxes: the libraries, then one column
# per readout. The two columns are kept apart so their text cannot meet.
panel_pipeline_schematic <- function() {
  left <- 0.95
  right <- 2.15
  boxes <- tibble(
    x = c(1.55, 1.55, left, left, right, right),
    y = c(4, 3, 2, 1, 2, 1),
    half_width = c(0.8, 0.8, 0.52, 0.52, 0.52, 0.52),
    label = c("16 edits, 2 controls\n3 replicates",
              "53 libraries\nSTAR two pass",
              "rMATS-turbo",
              "FDR 0.05\n|dPSI| >= 0.1",
              "gene counts",
              "edgeR\nFDR 0.05"))
  half_height <- 0.33
  arrows <- tibble(
    x = c(1.55, 1.3, 1.8, left, right), y = c(4, 3, 3, 2, 2) - half_height,
    xend = c(1.55, left, right, left, right), yend = c(3, 2, 2, 1, 1) + half_height)
  # Named beside the arrow that drops one library, which is where 54 becomes 53.
  steps <- tibble(x = 1.6, y = 3.5, label = "1 dropped")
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
              size = minor_mm, family = font,
              lineheight = 0.95) +
    scale_x_continuous(limits = c(0.4, 2.7)) +
    scale_y_continuous(limits = c(0.55, 4.45)) +
    theme_void() +
    theme(plot.margin = margin(3, 3, 3, 3))
}

# The wet lab steps before the libraries, as boxes in one column.
panel_experiment_schematic <- function() {
  boxes <- tibble(
    y = c(3, 2, 1),
    label = c("HAP1 dMLH1 PE7 cells",
              "pegRNA lentivirus,\n3 transductions",
              "day 6: gDNA amplicons\nand total RNA"))
  half_height <- 0.33
  arrows <- tibble(y = c(3, 2) - half_height, yend = c(2, 1) + half_height)
  ggplot() +
    geom_segment(data = arrows, aes(x = 1, xend = 1, y = y, yend = yend),
                 linewidth = 0.3, colour = "grey40",
                 arrow = arrow(length = unit(1.2, "mm"), type = "closed")) +
    geom_rect(data = boxes, aes(xmin = 0.05, xmax = 1.95, ymin = y - half_height,
                                ymax = y + half_height),
              fill = "white", colour = "grey40", linewidth = 0.3) +
    geom_text(data = boxes, aes(1, y, label = label), size = minor_mm, family = font,
              lineheight = 0.95) +
    scale_x_continuous(limits = c(0, 2)) +
    scale_y_continuous(limits = c(0.55, 3.45)) +
    theme_void() +
    theme(plot.margin = margin(3, 3, 3, 3))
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
           consequence = ifelse(group == "edited", consequence, "intergenic"),
           expression = log2(cpm))
  spans <- cpm %>%
    group_by(condition_id) %>%
    summarise(low = min(expression), high = max(expression), .groups = "drop")
  called <- dge %>%
    filter(sub("\\..*$", "", gene_id) == !!gene_id, FDR < fdr,
           condition_id %in% edit_levels) %>%
    transmute(condition_id = factor(condition_id, levels = levels),
              label = sprintf("%s: LFC %.2f, FDR %.1g", display_edit(condition_id),
                               logFC, FDR)) %>%
    inner_join(spans, by = "condition_id")
  ggplot(cpm, aes(condition_id, expression)) +
    geom_hline(yintercept = median(cpm$expression[cpm$group != "edited"]),
               linetype = "dashed", linewidth = 0.25, colour = "grey55") +
    geom_segment(data = spans, aes(x = condition_id, xend = condition_id,
                                   y = low, yend = high),
                 colour = "grey70", linewidth = 0.5) +
    geom_point(aes(colour = consequence), size = 1.1, alpha = 0.9) +
    # The asterisk over the column, its fold change and FDR in the corner.
    geom_text(data = called, aes(condition_id, high), label = "*", vjust = 0,
              size = asterisk_mm, family = font) +
    corner_text(paste(called$label, collapse = "\n")) +
    scale_colour_manual(values = consequence_colours, labels = display_level, name = NULL) +
    scale_x_discrete(labels = display_edit) +
    scale_y_continuous(breaks = scales::breaks_pretty(4),
                       expand = expansion(mult = c(0.08, 0.3))) +
    labs(x = NULL, y = "SF3B1 expression (log2 CPM)") +
    print_theme + rotated_x + scatter_key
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
    labs(x = "Called splicing events,\nall reads (count, log1p)",
         y = "Called splicing events,\n125 nt reads (count, log1p)") +
    print_theme + square +
    # Inside, in the empty corner of many calls on all reads and few on 125 nt.
    theme(legend.position = "inside", legend.position.inside = c(1, 0),
          legend.justification = c(1, 0)) +
    guides(colour = guide_legend(ncol = 1))
}

# Acceptor use panels drawn from the extracted tracks -----------------------

# The exons of an event as start-end boxes, from the exons column of the
# tracks table. An exon that contains another is the long form of an
# alternative site.
event_exons <- function(exons) {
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

# The two forms of an A3SS event and the exon they are joined to. The long
# form reaches further into the intron, so its acceptor lies upstream of the
# short form's by the shift, in transcript orientation on either strand.
a3ss_forms <- function(exons) {
  boxes <- event_exons(exons)
  long <- boxes[boxes$long_form, ][1, ]
  inside <- boxes$from >= long$from & boxes$to <= long$to
  short <- boxes[!boxes$long_form & inside, ][1, ]
  flank <- boxes[!boxes$long_form & !inside, ][1, ]
  stopifnot("an A3SS event needs a flanking exon and two forms of the other" =
              !anyNA(c(long$from, short$from, flank$from)))
  list(long = long, short = short, flank = flank,
       shift = (long$to - long$from) - (short$to - short$from))
}

# Per library, the junction reads from the flanking exon to each acceptor of
# an A3SS event, and the share reaching the upstream one. Reads on other
# junctions of the window are left out. A library with no read at either
# acceptor has no share.
acceptor_reads <- function(event_row, junctions) {
  forms <- a3ss_forms(event_row$exons)
  arcs <- junctions %>%
    filter(contrast == event_row$contrast, event == event_row$event,
           event_id == event_row$event_id)
  reaches <- function(box) {
    (arcs$junction_start == forms$flank$to & arcs$junction_end == box$from) |
      (arcs$junction_start == box$to & arcs$junction_end == forms$flank$from)
  }
  per_acceptor <- arcs %>%
    mutate(acceptor = case_when(reaches(forms$long) ~ "upstream",
                                reaches(forms$short) ~ "downstream")) %>%
    filter(!is.na(acceptor)) %>%
    group_by(sample_id, acceptor) %>%
    summarise(reads = sum(reads), .groups = "drop")
  at <- function(acceptor) {
    per_acceptor[per_acceptor$acceptor == acceptor, c("sample_id", "reads")]
  }
  arcs %>%
    distinct(sample_id, side) %>%
    left_join(rename(at("upstream"), upstream = reads), by = "sample_id") %>%
    left_join(rename(at("downstream"), downstream = reads), by = "sample_id") %>%
    mutate(upstream = coalesce(upstream, 0), downstream = coalesce(downstream, 0),
           reads = upstream + downstream,
           upstream_share = ifelse(reads > 0, 100 * upstream / reads, NA_real_),
           side = factor(side, levels = c("control", "edit")))
}

# The event not to scale, in transcript orientation: the flanking exon, the
# intron, the stretch between the two acceptors in the class colour, as the
# schematic of the classes draws it, and the exon both forms share.
acceptor_schematic <- function(shift, class_colour, title = NULL) {
  arc <- function(from, to, height) {
    t <- seq(0, 1, length.out = 40)
    tibble(x = from + (to - from) * t, y = 0.28 + height * 4 * t * (1 - t))
  }
  ggplot() +
    annotate("segment", x = 1, xend = 2.6, y = 0, yend = 0, linewidth = 0.3,
             colour = "grey45") +
    annotate("rect", xmin = c(0, 3), xmax = c(1, 4), ymin = -0.28, ymax = 0.28,
             fill = "grey30") +
    annotate("rect", xmin = 2.6, xmax = 3, ymin = -0.28, ymax = 0.28,
             fill = class_colour, alpha = 0.8) +
    geom_path(data = arc(1, 3, 1.05), aes(x, y), linewidth = 0.35, colour = "grey60") +
    geom_path(data = arc(1, 2.6, 0.7), aes(x, y), linewidth = 0.35, colour = class_colour) +
    annotate("text", x = 2.8, y = -0.45, label = sprintf("%d nt", shift), vjust = 1,
             size = minor_mm, family = font) +
    scale_x_continuous(limits = c(0, 4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1.5, 1.45), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_void() +
    theme(plot.title = element_text(size = major_pt, family = font, hjust = 0.5),
          plot.title.position = "plot", plot.margin = margin(1, 4, 0, 2))
}

# One event: the schematic above the share of the acceptor reads taken by
# the upstream acceptor, one point per library, the mean as a bar, the edit's
# libraries against the pooled controls. Under each group the median
# acceptor reads per library, the support behind the shares.
# `wrapped = FALSE` returns the two plots as a patchwork that a layout aligns
# with its other panels, instead of one wrapped element.
acceptor_event <- function(event_row, junctions, colours, class_colour, title = NULL,
                           reads_in_labels = TRUE, schematic_height = 1.3, wrapped = TRUE) {
  forms <- a3ss_forms(event_row$exons)
  usage <- acceptor_reads(event_row, junctions) %>% filter(!is.na(upstream_share))
  names_of <- c(control = "controls", edit = sub("_vs_.*$", "", event_row$contrast))
  support <- usage %>%
    group_by(side) %>%
    summarise(reads = median(reads), .groups = "drop")
  labels <- setNames(if (reads_in_labels) {
    sprintf("%s\n%s reads", names_of[as.character(support$side)], compact_count(support$reads))
  } else {
    names_of[as.character(support$side)]
  }, as.character(support$side))
  shares <- ggplot(usage, aes(side, upstream_share, colour = side)) +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "crossbar",
                 width = 0.45, linewidth = 0.25, colour = "grey20") +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
               size = 1.1) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_discrete(labels = labels, drop = FALSE) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    labs(x = NULL, y = "Upstream acceptor\nuse (%)") +
    print_theme + square +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          plot.margin = margin(0, 4, 1, 2))
  schematic <- acceptor_schematic(forms$shift, class_colour, title)
  stacked <- (schematic / shares) + plot_layout(heights = c(schematic_height, 2))
  if (wrapped) wrap_elements(full = stacked) else stacked
}

# The exons of a skipped exon event in genomic order: before, skipped, after.
skipped_exon_forms <- function(exons) {
  boxes <- arrange(event_exons(exons), from)
  stopifnot("a skipped exon event needs three exons" = nrow(boxes) == 3)
  list(before = boxes[1, ], skipped = boxes[2, ], after = boxes[3, ],
       length = boxes$to[2] - boxes$from[2])
}

# Per library, the junction reads into and out of the skipped exon and across
# it, and the share including the exon. Inclusion has two junctions and
# skipping one, so the inclusion reads are halved, as rMATS counts them.
exon_inclusion_reads <- function(event_row, junctions) {
  forms <- skipped_exon_forms(event_row$exons)
  arcs <- junctions %>%
    filter(contrast == event_row$contrast, event == event_row$event,
           event_id == event_row$event_id)
  joins <- function(left, right) {
    arcs$junction_start == left$to & arcs$junction_end == right$from
  }
  per_form <- arcs %>%
    mutate(form = case_when(joins(forms$before, forms$skipped) |
                              joins(forms$skipped, forms$after) ~ "inclusion",
                            joins(forms$before, forms$after) ~ "skipping")) %>%
    filter(!is.na(form)) %>%
    group_by(sample_id, form) %>%
    summarise(reads = sum(reads), .groups = "drop")
  at <- function(form) per_form[per_form$form == form, c("sample_id", "reads")]
  arcs %>%
    distinct(sample_id, side) %>%
    left_join(rename(at("inclusion"), inclusion = reads), by = "sample_id") %>%
    left_join(rename(at("skipping"), skipping = reads), by = "sample_id") %>%
    mutate(inclusion = coalesce(inclusion, 0), skipping = coalesce(skipping, 0),
           reads = inclusion + skipping,
           inclusion_share = ifelse(reads > 0,
                                    100 * (inclusion / 2) / (inclusion / 2 + skipping),
                                    NA_real_),
           side = factor(side, levels = c("control", "edit")))
}

# Per library, the reads behind the share an event panel draws: upstream
# acceptor use for an A3SS event, exon inclusion for a skipped exon.
track_event_reads <- function(event_row, junctions) {
  if (event_row$event == "SE") {
    exon_inclusion_reads(event_row, junctions) %>% mutate(share = inclusion_share)
  } else {
    acceptor_reads(event_row, junctions) %>% mutate(share = upstream_share)
  }
}

# A skipped exon not to scale: the exons on either side, the skipped exon in
# the class colour, the inclusion arcs in grey and the skipping arc in colour.
skipped_exon_schematic <- function(exon_length, class_colour, title = NULL) {
  arc <- function(from, to, height) {
    t <- seq(0, 1, length.out = 40)
    tibble(x = from + (to - from) * t, y = 0.28 + height * 4 * t * (1 - t))
  }
  ggplot() +
    annotate("segment", x = 1, xend = 3, y = 0, yend = 0, linewidth = 0.3,
             colour = "grey45") +
    annotate("rect", xmin = c(0, 3), xmax = c(1, 4), ymin = -0.28, ymax = 0.28,
             fill = "grey30") +
    annotate("rect", xmin = 1.75, xmax = 2.25, ymin = -0.28, ymax = 0.28,
             fill = class_colour) +
    geom_path(data = arc(1, 1.75, 0.5), aes(x, y), linewidth = 0.35, colour = "grey60") +
    geom_path(data = arc(2.25, 3, 0.5), aes(x, y), linewidth = 0.35, colour = "grey60") +
    geom_path(data = arc(1, 3, 1.05), aes(x, y), linewidth = 0.35, colour = class_colour) +
    annotate("text", x = 2, y = -0.45, label = sprintf("%d nt", exon_length), vjust = 1,
             size = minor_mm, family = font) +
    scale_x_continuous(limits = c(0, 4), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-1.5, 1.45), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = title) +
    theme_void() +
    theme(plot.title = element_text(size = major_pt, family = font, hjust = 0.5),
          plot.title.position = "plot", plot.margin = margin(1, 4, 0, 2))
}

# One skipped exon, laid out as acceptor_event: the schematic above the share
# of the junction reads including the exon, one point per library.
skipped_exon_event <- function(event_row, junctions, colours, class_colour, title = NULL,
                               reads_in_labels = TRUE, schematic_height = 1.3,
                               wrapped = TRUE) {
  forms <- skipped_exon_forms(event_row$exons)
  inclusion <- exon_inclusion_reads(event_row, junctions) %>% filter(!is.na(inclusion_share))
  names_of <- c(control = "controls", edit = sub("_vs_.*$", "", event_row$contrast))
  support <- inclusion %>%
    group_by(side) %>%
    summarise(reads = median(reads), .groups = "drop")
  labels <- setNames(if (reads_in_labels) {
    sprintf("%s\n%s reads", names_of[as.character(support$side)], compact_count(support$reads))
  } else {
    names_of[as.character(support$side)]
  }, as.character(support$side))
  shares <- ggplot(inclusion, aes(side, inclusion_share, colour = side)) +
    stat_summary(fun = mean, fun.min = mean, fun.max = mean, geom = "crossbar",
                 width = 0.45, linewidth = 0.25, colour = "grey20") +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
               size = 1.1) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_discrete(labels = labels, drop = FALSE) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    labs(x = NULL, y = "Exon inclusion\n(%)") +
    print_theme + square +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          plot.margin = margin(0, 4, 1, 2))
  schematic <- skipped_exon_schematic(forms$length, class_colour, title)
  stacked <- (schematic / shares) + plot_layout(heights = c(schematic_height, 2))
  if (wrapped) wrap_elements(full = stacked) else stacked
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
choose_track_events <- function(events, calls, junctions, literature_symbols,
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

# One event per edit, the edit's best by the ranking above.
choose_track_events_per_edit <- function(events, calls, junctions, literature_symbols,
                                         edits, prefer_genes, event_class = "A3SS") {
  bind_rows(lapply(edits, function(edit) {
    own <- events[sub("_vs_.*$", "", events$contrast) == edit, ]
    choose_track_events(own, calls, junctions, literature_symbols, prefer_edits = edit,
                        prefer_genes = prefer_genes, n = 1, event_class = event_class)
  }))
}

# "DLST, 755 control and 726 K700E reads; ...", the median acceptor reads per
# library behind each drawn event.
acceptor_reads_text <- function(chosen, junctions) {
  paste(vapply(seq_len(nrow(chosen)), function(i) {
    row <- chosen[i, ]
    support <- track_event_reads(row, junctions) %>%
      filter(!is.na(share)) %>%
      group_by(side) %>%
      summarise(reads = median(reads), .groups = "drop")
    reads_of <- setNames(support$reads, as.character(support$side))
    sprintf("%s, %s control and %s %s reads", row$gene, compact_count(reads_of[["control"]]),
            compact_count(reads_of[["edit"]]), sub("_vs_.*$", "", row$contrast))
  }, ""), collapse = "; ")
}

# `class_colour` is one colour, or colours named by event class when the
# chosen events mix acceptors and skipped exons.
acceptor_set <- function(chosen, junctions, colours, class_colour, ncol,
                         reads_in_labels = TRUE, schematic_height = 1.3) {
  panels <- lapply(seq_len(nrow(chosen)), function(i) {
    row <- chosen[i, ]
    draw <- if (row$event == "SE") skipped_exon_event else acceptor_event
    colour <- if (is.null(names(class_colour))) class_colour else class_colour[[row$event]]
    draw(row, junctions, colours, colour,
         title = sprintf("%s, %s", row$gene, sub("_vs_.*$", "", row$contrast)),
         reads_in_labels = reads_in_labels, schematic_height = schematic_height)
  })
  wrap_elements(full = wrap_plots(panels, ncol = ncol)) +
    theme(plot.margin = margin(0, 0, 0, 0))
}
