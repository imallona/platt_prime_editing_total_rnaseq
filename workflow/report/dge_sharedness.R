# DEGs shared across edits, sourced by figure_candidates.Rmd after figures.R.
# A gene is shared by k edits when it is called (FDR below the cut) in each of
# them with the same sign; up and down are counted separately, so a gene up in
# some edits and down in others is never shared.

sharedness_directions <- c("up", "down")
direction_sign <- function(direction) ifelse(direction == "up", 1, -1)

# Every edit against the control, from edgeR tables named
# edger_dge_results_<edit><suffix>.tsv, over the genes tested in all of them.
# `logfc` has every gene, called or not.
read_dge_calls <- function(files, suffix, fdr_cut = 0.05) {
  pattern <- paste0("^edger_dge_results_(.*)", suffix, "\\.tsv$")
  unnamed <- files[!grepl(pattern, basename(files))]
  if (length(files) == 0 || length(unnamed) > 0) {
    stop("expected edgeR tables named by ", pattern, ", got: ",
         paste(c(unnamed, if (length(files) == 0) "none"), collapse = ", "), call. = FALSE)
  }
  edits <- sub(pattern, "\\1", basename(files))
  tables <- setNames(lapply(files, read_tsv, show_col_types = FALSE), edits)
  universe <- Reduce(intersect, lapply(tables, `[[`, "gene_id"))
  logfc <- bind_rows(lapply(edits, function(edit) {
    tables[[edit]] %>%
      filter(gene_id %in% universe) %>%
      transmute(edit, gene_id, gene_name, logFC, FDR)
  }))
  calls <- logfc %>%
    filter(!is.na(FDR), FDR < fdr_cut) %>%
    transmute(edit, gene_id, gene_name, direction = if_else(logFC > 0, "up", "down")) %>%
    add_count(direction, gene_id, name = "k")
  list(edits = edits, universe = universe, logfc = logfc, calls = calls)
}

count_recurrence <- function(calls) {
  calls %>% count(direction, gene_id, name = "k") %>% count(direction, k, name = "genes")
}

# Each edit keeps its own numbers of up and down genes, drawn at random from the
# genes tested in all edits.
recurrence_null <- function(calls, universe, permutations, seed) {
  set.seed(seed)
  sizes <- calls %>% count(edit, direction)
  bind_rows(lapply(seq_len(permutations), function(draw) {
    drawn <- bind_rows(lapply(seq_len(nrow(sizes)), function(row) {
      tibble(edit = sizes$edit[row], direction = sizes$direction[row],
             gene_id = sample(universe, sizes$n[row]))
    }))
    count_recurrence(drawn) %>% mutate(draw = draw)
  }))
}

recurrence_table <- function(calls, null_draws) {
  observed <- count_recurrence(calls)
  k_max <- max(observed$k)
  expected <- null_draws %>%
    complete(draw, direction, k = seq_len(k_max), fill = list(genes = 0)) %>%
    group_by(direction, k) %>%
    summarise(expected = mean(genes), .groups = "drop")
  expand_grid(direction = sharedness_directions, k = seq_len(k_max)) %>%
    left_join(observed, by = c("direction", "k")) %>%
    left_join(expected, by = c("direction", "k")) %>%
    mutate(genes = coalesce(genes, 0L), expected = coalesce(expected, 0))
}

# Genes shared by at least `tail_k` edits against the same sum in each draw.
recurrence_tail_test <- function(recurrence, null_draws, tail_k) {
  permutations <- n_distinct(null_draws$draw)
  null_tail <- null_draws %>%
    filter(k >= tail_k) %>%
    group_by(draw, direction) %>%
    summarise(genes = sum(genes), .groups = "drop") %>%
    complete(draw = seq_len(permutations), direction = sharedness_directions,
             fill = list(genes = 0))
  recurrence %>%
    filter(k >= tail_k) %>%
    group_by(direction) %>%
    summarise(observed = sum(genes), expected = sum(expected), .groups = "drop") %>%
    rowwise() %>%
    mutate(permutation_p = (1 + sum(null_tail$genes[null_tail$direction == direction] >=
                                      observed)) / (1 + permutations)) %>%
    ungroup()
}

# Most shared edits first, then most DEGs.
sharing_order <- function(calls, edits) {
  tibble(edit = edits) %>%
    left_join(calls %>% filter(k >= 2) %>% count(edit, name = "shared"), by = "edit") %>%
    left_join(calls %>% count(edit, name = "total"), by = "edit") %>%
    mutate(shared = coalesce(shared, 0L), total = coalesce(total, 0L)) %>%
    arrange(desc(shared), desc(total)) %>%
    pull(edit)
}

# How each edit moves the genes shared by at least `min_k` edits: the fraction
# moved in the shared direction and the median logFC signed by that direction.
shared_core_by_edit <- function(dge, min_k) {
  core <- dge$calls %>% distinct(gene_id, direction, k) %>% filter(k >= min_k)
  dge$logfc %>%
    inner_join(core, by = "gene_id", relationship = "many-to-many") %>%
    mutate(aligned = direction_sign(direction) * logFC) %>%
    group_by(edit) %>%
    summarise(genes = n(), same_sign = mean(aligned > 0),
              median_aligned_logfc = median(aligned), .groups = "drop")
}

# One row per DEG and direction, and one row per bubble of the panel.
sharedness_gene_table <- function(calls, edit_order) {
  calls %>%
    group_by(gene_id, gene_name, direction, k) %>%
    summarise(edits = paste(edit[order(match(edit, edit_order))], collapse = ","),
              .groups = "drop") %>%
    arrange(desc(k), direction, gene_name)
}

sharedness_bubble_table <- function(calls, edit_order) {
  calls %>%
    group_by(edit, direction, k) %>%
    summarise(degs = n(), genes = paste(sort(gene_name), collapse = ","), .groups = "drop") %>%
    arrange(match(edit, edit_order), k, direction)
}

# Edits as columns, k as rows. Top: DEGs per edit. Middle: each edit's DEGs at
# each k, up left and down right. Right: DEGs per k against the null. The
# column and row sizes are absolute, so the panel keeps its shape in any slot.
panel_dge_sharedness <- function(calls, recurrence, edits, edit_order, direction_colours,
                                 column_mm = 3.5, row_mm = 3, counts_mm = 26, margin_mm = 24) {
  k_max <- max(recurrence$k)
  k_limits <- c(0.5, k_max + 0.5)
  column_limits <- c(0.5, length(edits) + 0.5)
  count_labels <- function(x) scales::comma(abs(x))
  direction_fill <- scale_fill_manual(values = direction_colours,
                                      breaks = sharedness_directions, name = "direction")
  direction_colour <- scale_colour_manual(values = direction_colours, guide = "none")

  per_edit <- calls %>%
    count(edit, direction) %>%
    complete(edit = edits, direction = sharedness_directions, fill = list(n = 0)) %>%
    mutate(column = match(edit, edit_order),
           direction = factor(direction, levels = sharedness_directions),
           signed = direction_sign(direction) * n)
  counts_limit <- max(per_edit$n) * 1.9
  bubbles <- calls %>%
    count(edit, direction, k, name = "genes") %>%
    mutate(direction = factor(direction, levels = sharedness_directions),
           position = match(edit, edit_order) - direction_sign(direction) * 0.2)
  per_k <- recurrence %>%
    mutate(direction = factor(direction, levels = sharedness_directions),
           signed = direction_sign(direction) * genes,
           signed_expected = direction_sign(direction) * expected,
           label = ifelse(genes == 0, "", scales::comma(genes)),
           label_at = direction_sign(direction) * (2.2 * pmax(genes, expected) + 2))

  counts_panel <- ggplot(per_edit, aes(column, signed)) +
    geom_col(aes(fill = direction), width = 0.48) +
    geom_hline(yintercept = 0, linewidth = 0.25) +
    geom_text(aes(y = signed + direction_sign(direction) * 0.05 * counts_limit,
                  label = scales::comma(n), hjust = ifelse(direction == "up", 0, 1)),
              angle = 90, size = minor_mm, family = font, colour = "grey15") +
    scale_x_continuous(limits = column_limits, expand = expansion(0)) +
    scale_y_continuous(limits = c(-counts_limit, counts_limit), breaks = c(-2000, 0, 2000),
                       labels = count_labels, expand = expansion(0)) +
    direction_fill +
    labs(x = NULL, y = "DEGs per edit") +
    print_theme +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.line.x = element_blank())

  bubble_panel <- ggplot(bubbles, aes(position, k)) +
    geom_point(aes(size = genes, colour = direction)) +
    scale_x_continuous(breaks = seq_along(edit_order), labels = edit_order,
                       limits = column_limits, expand = expansion(0)) +
    scale_y_reverse(breaks = seq_len(k_max), limits = rev(k_limits), expand = expansion(0)) +
    direction_colour +
    scale_size_area(max_size = 1.9, breaks = c(1, 10, 100, 1000), labels = scales::comma,
                    name = "DEGs per edit") +
    labs(x = NULL, y = "edits sharing the DEG (k)") +
    print_theme + rotated_x +
    theme(panel.grid.major.y = element_line(linewidth = 0.15, colour = "grey90"),
          axis.line.x = element_blank(), axis.ticks.x = element_blank())

  # The counts sit past the bar or the expected point, whichever is further out,
  # in the margins on either side.
  recurrence_panel <- ggplot(per_k, aes(signed, k)) +
    geom_col(aes(fill = direction), width = 0.48, orientation = "y") +
    geom_vline(xintercept = 0, linewidth = 0.25) +
    geom_point(aes(x = signed_expected, shape = "expected"),
               size = 0.9, stroke = 0.3, colour = "grey15", fill = "white") +
    geom_text(aes(x = label_at, label = label, hjust = ifelse(direction == "up", 0, 1)),
              size = minor_mm, family = font, colour = "grey15") +
    scale_y_reverse(breaks = seq_len(k_max), limits = rev(k_limits), expand = expansion(0)) +
    scale_x_continuous(trans = pseudo_log, breaks = c(-1000, -10, 0, 10, 1000),
                       labels = count_labels, limits = c(-2e4, 2e4), expand = expansion(0)) +
    coord_cartesian(clip = "off") +
    direction_fill +
    scale_shape_manual(values = c(expected = 21), name = NULL) +
    labs(x = "DEGs per k", y = NULL) +
    print_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          plot.margin = margin(1, 0, 1, 0) + unit(c(0, 6, 0, 6), "mm"))

  (counts_panel + plot_spacer() + bubble_panel + recurrence_panel) +
    plot_layout(ncol = 2, widths = unit(c(column_mm * length(edits), margin_mm), "mm"),
                heights = unit(c(counts_mm, row_mm * k_max), "mm"), guides = "collect") &
    theme(legend.position = "bottom", legend.justification = "left",
          legend.location = "plot", legend.box.spacing = unit(1, "mm"),
          legend.spacing.x = unit(2, "mm"), legend.key.spacing.x = unit(1.5, "mm"))
}
