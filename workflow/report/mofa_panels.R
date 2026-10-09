# Tables and panels of mofa.Rmd. Sourced after theme.R and figures.R, so the
# print theme, cell size and save_figure are the manuscript ones. ADR 0042.

is_splicing_view <- function(view) startsWith(view, "splicing") | startsWith(view, "other")

readout_colours <- c(expression = "#467db8", splicing = "#e1475e")
type_colours <- c(`splicing-led` = "#e1475e", joint = "#882d77", `expression-led` = "#467db8",
                  technical = "#999999", minor = "#dddddd")
diverging <- c(low = "#467db8", mid = "#ffffff", high = "#e1475e")
# Correlations, so their key differs from the one of scores and fold changes.
diverging_rho <- c(low = "#8c510a", mid = "#ffffff", high = "#01665e")

# Largest R2 of any view of each readout, per factor.
readout_variance <- function(variance) {
  variance %>%
    mutate(readout = ifelse(is_splicing_view(view), "splicing", "expression")) %>%
    group_by(factor, readout) %>%
    summarise(r2 = max(r2), .groups = "drop") %>%
    pivot_wider(names_from = readout, values_from = r2)
}

# A readout counts when its largest view R2 is at least min_r2 and at least
# min_ratio of the other readout's. A factor whose scores follow the top-up pool
# or the sequencing depth at |r| >= technical_r is technical whatever it explains.
factor_types <- function(readouts, library_r, min_r2 = 0.02, min_ratio = 0.25,
                         technical_r = 0.4) {
  readouts %>%
    left_join(library_r %>% select(factor, topped_up, depth), by = "factor") %>%
    mutate(expression_on = expression >= min_r2 & expression >= min_ratio * splicing,
           splicing_on = splicing >= min_r2 & splicing >= min_ratio * expression,
           technical_max = pmax(abs(topped_up), abs(depth), na.rm = TRUE),
           type = case_when(technical_max >= technical_r ~ "technical",
                            expression_on & splicing_on ~ "joint",
                            splicing_on ~ "splicing-led",
                            expression_on ~ "expression-led",
                            TRUE ~ "minor"),
           type = factor(type, levels = names(type_colours)))
}

# One row per library: top-up, depth, mapping, read length and editing dose.
# Controls have no edited site, so their editing and allele fraction are 0.
library_covariates <- function(samples, star, allele, libraries) {
  mapping <- star %>%
    filter(pass == "pass2") %>%
    group_by(sample_id) %>%
    summarise(uniquely_mapped = weighted.mean(uniquely_mapped_reads_percent,
                                              number_of_input_reads),
              input_reads = sum(number_of_input_reads), .groups = "drop")
  dose <- allele %>%
    filter(as.character(own_site) %in% c("True", "TRUE", "true")) %>%
    select(sample_id, alt_fraction)
  samples %>%
    filter(sample_id %in% libraries) %>%
    left_join(mapping, by = "sample_id") %>%
    left_join(dose, by = "sample_id") %>%
    transmute(sample_id, condition = condition_id,
              topped_up = as.numeric(grepl(",", pools)),
              depth = log10(input_reads),
              uniquely_mapped,
              read_length = as.numeric(read_length),
              gdna_editing = coalesce(as.numeric(editing_eff), 0),
              rna_allele_fraction = coalesce(alt_fraction, 0))
}

covariate_labels <- c(topped_up = "topped-up library (0/1)", depth = "input reads (log10)",
                      uniquely_mapped = "uniquely mapped reads (%)",
                      read_length = "read length (nt)", gdna_editing = "gDNA editing (%)",
                      rna_allele_fraction = "RNA allele fraction")

# Pearson r of each factor's library scores with each covariate; constant
# covariates are dropped.
library_correlations <- function(scores, covariates, factors) {
  joined <- scores %>% inner_join(covariates, by = "sample_id")
  varying <- names(covariate_labels)[sapply(names(covariate_labels), function(c)
    sd(joined[[c]], na.rm = TRUE) > 0)]
  expand.grid(factor = factors, covariate = varying, stringsAsFactors = FALSE) %>%
    rowwise() %>%
    mutate(r = cor(joined[[factor]], joined[[covariate]], use = "complete.obs")) %>%
    ungroup()
}

heat_repeat_of <- function(position, repeats) {
  if (is.null(repeats)) return(rep(NA_integer_, length(position)))
  sapply(position, function(p) {
    hit <- repeats$`repeat`[!is.na(p) & repeats$start <= p & repeats$end >= p]
    if (length(hit) == 0) NA_integer_ else as.integer(hit[1])
  })
}

# Per-edit context: dose, fitness, number of calls and structure.
edit_context <- function(features, placement, repeats, covariates, edits, hotspot) {
  if (is.null(placement)) {
    placement <- tibble(condition_id = character(), pre_mrna_A = numeric(),
                        branch_point_A = numeric(), u2_snrna_A = numeric(),
                        burial_percentile = numeric())
  }
  topped <- covariates %>% group_by(condition) %>%
    summarise(topped_up = mean(topped_up), libraries = n(), .groups = "drop")
  tibble(edit = edits) %>%
    left_join(features %>% select(edit, residue, consequence, editing_gdna_pct,
                                  rna_allele_fraction, fitness_score_d19, fitness_first_day,
                                  fitness_slope_only, de_total, events_total), by = "edit") %>%
    left_join(placement %>% transmute(edit = condition_id, pre_mrna_A = as.numeric(pre_mrna_A),
                                      branch_point_A = as.numeric(branch_point_A),
                                      u2_snrna_A = as.numeric(u2_snrna_A),
                                      burial_percentile = as.numeric(burial_percentile)),
              by = "edit") %>%
    left_join(topped, by = c("edit" = "condition")) %>%
    mutate(heat_repeat = heat_repeat_of(residue, repeats),
           hotspot = consequence == "missense" & residue >= hotspot[1] & residue <= hotspot[2])
}

# Rank-sum test of each gene set's weights against the other genes, per factor,
# as MOFA2's run_enrichment does with its parametric statistic. The universe is
# the genes of the expression and regulator views.
gene_set_tests <- function(weights, gene_sets, factors, min_size = 15, max_size = 500) {
  genes <- weights %>% filter(!is_splicing_view(view)) %>% distinct(label, .keep_all = TRUE)
  n <- nrow(genes)
  members <- lapply(gene_sets, function(s) which(genes$label %in% s))
  size <- lengths(members)
  members <- members[size >= min_size & size <= max_size]
  size <- lengths(members)
  bind_rows(lapply(factors, function(f) {
    ranks <- rank(genes[[f]])
    rank_sum <- vapply(members, function(i) sum(ranks[i]), numeric(1))
    u <- rank_sum - size * (size + 1) / 2
    z <- (u - size * (n - size) / 2) / sqrt(size * (n - size) * (n + 1) / 12)
    tibble(factor = f, set = names(members), size = size, z = z, p = 2 * pnorm(-abs(z))) %>%
      mutate(bh = p.adjust(p, "BH"))
  }))
}

short_set_name <- function(name, width = 38) {
  name <- tolower(gsub("_", " ", sub("^(GOBP|REACTOME|HALLMARK)_", "", name)))
  ifelse(nchar(name) > width, paste0(substr(name, 1, width - 3), "..."), name)
}

count_label <- function(x) ifelse(x >= 1000, sprintf("%.1fk", x / 1000), sprintf("%.0f", x))

# cNMF program usage per edit against the intergenic controls, as a centred
# log ratio. Rows are edits in the bulk naming.
cnmf_rise <- function(usage, labels) {
  usage <- usage[usage$subset == "all_moi1", ]
  log_usage <- log2(tapply(usage$mean_usage, list(usage$variant, usage$program), sum))
  clr <- log_usage - rowMeans(log_usage)
  controls <- grep("^inter_", rownames(clr))
  rise <- sweep(clr[-controls, , drop = FALSE], 2, colMeans(clr[controls, , drop = FALSE]))
  rownames(rise) <- sub("\\*$", "ter", rownames(rise))
  number <- as.integer(sub("program_", "", colnames(rise)))
  colnames(rise) <- paste(number, labels$label[match(colnames(rise), labels$program)])
  rise[, order(number), drop = FALSE]
}

spearman_table <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  if (sum(keep) < 4) return(tibble(n = sum(keep), rho = NA_real_, p = NA_real_))
  test <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
  tibble(n = sum(keep), rho = unname(test$estimate), p = test$p.value)
}

# Edit profiles on the kept factors, each factor weighted by the square root of
# the R2 it explains in the readout, so Euclidean distance follows variance.
edit_profile <- function(scores, readouts, kept, readout) {
  r2 <- readouts %>% filter(factor %in% kept)
  weight <- switch(readout, splicing = r2$splicing, expression = r2$expression,
                   joint = pmax(r2$splicing, r2$expression))
  sweep(as.matrix(scores[, r2$factor, drop = FALSE]), 2, sqrt(weight), `*`)
}

# Mean silhouette width; a singleton scores 0.
mean_silhouette <- function(distance, labels) {
  m <- as.matrix(distance)
  widths <- sapply(seq_along(labels), function(i) {
    own <- labels == labels[i]
    if (sum(own) == 1) return(0)
    a <- mean(m[i, own & seq_along(labels) != i])
    b <- min(sapply(setdiff(unique(labels), labels[i]), function(l) mean(m[i, labels == l])))
    (b - a) / max(a, b)
  })
  mean(widths)
}

silhouette_by_k <- function(profiles, ks = 2:8) {
  bind_rows(lapply(names(profiles), function(readout) {
    distance <- dist(profiles[[readout]])
    tree <- hclust(distance, method = "ward.D2")
    tibble(readout = readout, k = ks,
           silhouette = sapply(ks, function(k) mean_silhouette(distance, cutree(tree, k))))
  }))
}

# Libraries resampled with replacement within each edit; the share of
# resamples in which two edits fall in the same Ward cluster at k.
co_clustering <- function(library_scores, readouts, kept, k, resamples = 1000, seed = 1) {
  set.seed(seed)
  by_edit <- split(library_scores, library_scores$condition)
  edits <- names(by_edit)
  together <- matrix(0, length(edits), length(edits), dimnames = list(edits, edits))
  for (b in seq_len(resamples)) {
    means <- t(sapply(by_edit, function(d) {
      d <- d[sample(nrow(d), replace = TRUE), kept, drop = FALSE]
      colMeans(d)
    }))
    profile <- edit_profile(as.data.frame(means), readouts, kept, "joint")
    labels <- cutree(hclust(dist(profile), method = "ward.D2"), k)
    together <- together + outer(labels, labels, `==`)
  }
  together / resamples
}

cophenetic_r <- function(first, second) {
  a <- as.matrix(cophenetic(first))
  b <- as.matrix(cophenetic(second))[rownames(a), rownames(a)]
  cor(a[lower.tri(a)], b[lower.tri(a)])
}

# Correlation of the cophenetic distances of two trees over the same edits, and
# the share of label permutations of the second tree that reach it.
tree_agreement <- function(first, second, permutations = 10000, seed = 1) {
  set.seed(seed)
  a <- as.matrix(cophenetic(first))
  b <- as.matrix(cophenetic(second))[rownames(a), rownames(a)]
  lower <- lower.tri(a)
  observed <- cophenetic_r(first, second)
  null <- replicate(permutations, {
    shuffled <- sample(nrow(b))
    cor(a[lower], b[shuffled, shuffled][lower])
  })
  list(r = observed, p = (1 + sum(null >= observed)) / (1 + permutations))
}

# Spearman of every column of `left` with every column of `right`, rows paired;
# BH over the whole table.
pairwise_spearman <- function(left, right) {
  bind_rows(lapply(colnames(left), function(row) bind_rows(lapply(colnames(right),
    function(column) spearman_table(left[, row], right[, column]) %>%
      mutate(row = row, column = column))))) %>%
    mutate(bh = p.adjust(p, "BH"))
}

# Percent of an edit's significant events in each class. NA below min_events,
# where a share rests on too few events.
event_class_shares <- function(features, edits, min_events = 20) {
  classes <- c(events_a3ss = "A3SS (% of events)", events_a5ss = "A5SS (% of events)",
               events_se = "SE (% of events)", events_ri = "RI (% of events)",
               events_mxe = "MXE (% of events)")
  chosen <- features[match(edits, features$edit), ]
  enough <- !is.na(chosen$events_total) & chosen$events_total >= min_events
  shares <- do.call(cbind, lapply(names(classes), function(column)
    ifelse(enough, 100 * chosen[[column]] / chosen$events_total, NA_real_)))
  colnames(shares) <- classes
  shares <- cbind(shares,
                  `upstream A3SS (% of A3SS)` = ifelse(enough, 100 * chosen$a3ss_upstream_share,
                                                       NA_real_),
                  `events (count)` = chosen$events_total)
  rownames(shares) <- edits
  shares
}

# Ward trees over the edits the screen also holds, and the agreement of the
# screen tree with each bulk tree. `range` is the agreement with each edit left
# out in turn: one distant edit can carry a cophenetic correlation.
screen_agreement <- function(profiles, rise) {
  shared <- intersect(rownames(profiles$splicing), rownames(rise))
  ward <- function(values, edits = shared) {
    hclust(dist(values[edits, , drop = FALSE]), method = "ward.D2")
  }
  trees <- list(splicing = ward(profiles$splicing), expression = ward(profiles$expression),
                screen = ward(rise))
  against_screen <- function(profile) {
    left_out <- sapply(shared, function(edit) {
      rest <- setdiff(shared, edit)
      cophenetic_r(ward(profile, rest), ward(rise, rest))
    })
    c(tree_agreement(ward(profile), trees$screen),
      list(range = range(left_out), lowest_without = names(which.min(left_out))))
  }
  list(trees = trees, edits = shared, splicing = against_screen(profiles$splicing),
       expression = against_screen(profiles$expression))
}

# Regulator logFC against factor scores over edits, BH over every regulator
# and factor, not only the ones drawn.
regulator_correlations <- function(logfc, edit_scores, factors) {
  edits <- intersect(edit_scores$edit, colnames(logfc))
  changes <- t(as.matrix(logfc[, edits]))
  colnames(changes) <- logfc$gene_name
  scores <- as.matrix(edit_scores[match(edits, edit_scores$edit), factors, drop = FALSE])
  pairwise_spearman(changes, scores) %>% rename(gene_name = row, factor = column)
}

# event_consequence.tsv with the edit named and two flags per event.
# stop_prone: a frameshift or a retained intron in the CDS. toward: PSI moves
# toward the form the annotated CDS does not have; NA where that form is
# ambiguous.
read_consequence <- function(consequence, edits) {
  consequence %>%
    mutate(edit = sub("_vs_.*$", "", contrast),
           stop_prone = consequence %in% c("frameshift", "retained intron"),
           kind = case_when(stop_prone ~ "stop-prone", consequence == "in frame" ~ "in frame",
                            TRUE ~ "outside CDS"),
           toward = case_when(toward_nonproductive %in% c(TRUE, "True") ~ TRUE,
                              toward_nonproductive %in% c(FALSE, "False") ~ FALSE)) %>%
    filter(edit %in% edits)
}

# One row per edit and gene with a stop-prone event of known direction: whether
# the gene's event with the largest |delta PSI| moves toward the stop-prone form.
stop_prone_genes <- function(events, regulators) {
  events %>% filter(stop_prone, !is.na(toward)) %>%
    group_by(edit, gene_name) %>% slice_max(abs(delta_psi), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(edit, gene_name, toward, regulator = gene_name %in% regulators)
}

# Wilson 95% interval of a proportion, in percent.
wilson_percent <- function(moved, n, z = 1.96) {
  p <- moved / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  tibble(low = 100 * (centre - half), high = 100 * (centre + half))
}

# Genes moved toward the form absent from the annotated CDS, per edit and level
# of `group` (a column of events), one call per gene from its strongest event
# within the group. Events without a direction are left out.
direction_by <- function(events, group) {
  events %>% filter(!is.na(toward)) %>%
    group_by(edit, .data[[group]], gene_name) %>%
    slice_max(abs(delta_psi), n = 1, with_ties = FALSE) %>%
    group_by(edit, .data[[group]]) %>%
    summarise(genes = n(), moved = sum(toward), .groups = "drop") %>%
    mutate(percent = 100 * moved / genes) %>%
    bind_cols(wilson_percent(.$moved, .$genes))
}

# Per edit: genes moved toward the stop-prone form, among regulators and among
# the other genes, with Fisher's test between the two and BH over edits.
stop_prone_summary <- function(genes, edits) {
  bind_rows(lapply(edits, function(e) {
    own <- genes[genes$edit == e, ]
    counts <- table(factor(own$regulator, c(TRUE, FALSE)), factor(own$toward, c(TRUE, FALSE)))
    testable <- all(rowSums(counts) > 0)
    tibble(edit = e, genes = nrow(own), toward = sum(own$toward),
           regulators = sum(counts["TRUE", ]), regulators_toward = counts["TRUE", "TRUE"],
           others = sum(counts["FALSE", ]), others_toward = counts["FALSE", "TRUE"],
           p = if (testable) fisher.test(counts)$p.value else NA_real_)
  })) %>% mutate(bh = p.adjust(p, "BH"))
}

# Edits in which a regulator is DE, has a significant event of any kind, and
# has a stop-prone event moving toward the stop-prone form.
regulator_calls <- function(genes, logcpm, events) {
  spliced <- events %>% group_by(gene_name) %>%
    summarise(spliced = n_distinct(edit),
              frame_disrupting = n_distinct(edit[stop_prone & toward %in% TRUE]),
              .groups = "drop")
  tibble(gene_name = genes) %>%
    left_join(logcpm %>% distinct(gene_name, de = n_edits), by = "gene_name") %>%
    left_join(spliced, by = "gene_name") %>%
    mutate(across(c(spliced, frame_disrupting), ~ coalesce(.x, 0L)))
}

# Rank of each gene among all genes of a program, as a percentile of the
# spectra score.
program_percentiles <- function(spectra, genes) {
  scores <- as.matrix(spectra[, -1])
  rownames(scores) <- spectra[[1]]
  ranks <- t(apply(scores, 1, function(x) 100 * rank(x) / length(x)))
  held <- intersect(genes, colnames(ranks))
  as.data.frame(ranks[, held, drop = FALSE]) %>%
    tibble::rownames_to_column("program") %>%
    pivot_longer(-program, names_to = "gene_name", values_to = "percentile") %>%
    mutate(program = as.integer(sub("program_", "", program)))
}

# Segments of an hclust tree: leaves at 1..n along `position`, merges at their
# height.
tree_segments <- function(tree) {
  n <- length(tree$order)
  leaf_position <- match(seq_len(n), tree$order)
  node_position <- numeric(nrow(tree$merge))
  node_height <- tree$height
  place <- function(child) if (child < 0) leaf_position[-child] else node_position[child]
  lift <- function(child) if (child < 0) 0 else node_height[child]
  segments <- vector("list", nrow(tree$merge))
  for (i in seq_len(nrow(tree$merge))) {
    left <- tree$merge[i, 1]
    right <- tree$merge[i, 2]
    node_position[i] <- mean(c(place(left), place(right)))
    segments[[i]] <- tibble(
      position = c(place(left), place(right), place(left)),
      position_end = c(place(left), place(right), place(right)),
      height = c(lift(left), lift(right), node_height[i]),
      height_end = c(node_height[i], node_height[i], node_height[i]))
  }
  bind_rows(segments)
}

# Figures ------------------------------------------------------------------

no_axes <- theme(axis.line = element_blank(), axis.ticks = element_blank(),
                 axis.text = element_blank(), axis.title = element_blank())

panel_variance <- function(variance, types, factors) {
  views <- unique(variance$view)
  views <- c(views[!is_splicing_view(views)], sort(views[is_splicing_view(views)]))
  data <- variance %>% mutate(factor = factor(factor, levels = factors),
                              view = factor(view, levels = rev(views)), r2 = 100 * r2)
  ggplot(data, aes(factor, view, fill = r2)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(r2 >= 1, sprintf("%.0f", r2), "")), size = minor_mm,
              family = font, colour = ifelse(data$r2 > 30, "white", "black")) +
    scale_fill_gradient(low = "#f7f7f7", high = "#882d77", limits = c(0, NA),
                        name = "variance explained (%)") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

panel_type_strip <- function(types, factors) {
  ggplot(types %>% mutate(factor = factor(factor, levels = factors)),
         aes(factor, "factor type", fill = type)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = type_colours, drop = TRUE, name = "factor type",
                      guide = guide_legend(nrow = 2)) +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(axis.text.x = element_blank(), legend.position = "bottom",
          legend.title.position = "top")
}

# The edit tree drawn to the left of a heatmap whose rows are in tree order.
panel_tree_left <- function(tree) {
  segments <- tree_segments(tree)
  ggplot(segments) +
    geom_segment(aes(x = -height, xend = -height_end, y = position, yend = position_end),
                 linewidth = 0.25, lineend = "square") +
    scale_y_continuous(limits = c(0.5, length(tree$order) + 0.5), expand = c(0, 0)) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0))) +
    print_theme + no_axes + theme(plot.margin = margin(3, 0, 3, 3))
}

# Scores standardised within each factor, so a factor with one extreme edit
# does not wash out the others.
panel_edit_scores <- function(edit_scores, rows, factors) {
  data <- edit_scores %>%
    pivot_longer(all_of(factors), names_to = "factor", values_to = "score") %>%
    group_by(factor) %>% mutate(score = (score - mean(score)) / sd(score)) %>% ungroup() %>%
    mutate(edit = factor(edit, levels = rows), factor = factor(factor, levels = factors))
  limit <- max(abs(data$score))
  ggplot(data, aes(factor, edit, fill = score)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = diverging[["low"]], mid = diverging[["mid"]],
                         high = diverging[["high"]], limits = c(-limit, limit),
                         name = "factor score (z across edits)") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

# Context columns, each shaded by its rank among the edits and printed with its
# value, so one key serves columns of different units.
context_columns <- c(pre_mrna_A = "pre-mRNA (\u00c5)",
                     editing_gdna_pct = "gDNA editing (%)",
                     rna_allele_fraction = "RNA allele (%)", topped_up = "topped up (%)",
                     de_total = "DE genes",
                     events_total = "splicing events")

panel_edit_context <- function(context, rows) {
  data <- context %>%
    transmute(edit, pre_mrna_A, editing_gdna_pct,
              rna_allele_fraction = 100 * rna_allele_fraction, topped_up = 100 * topped_up,
              de_total, events_total) %>%
    pivot_longer(-edit, names_to = "column", values_to = "value") %>%
    group_by(column) %>%
    mutate(percentile = 100 * (rank(value, na.last = "keep") - 1) /
             pmax(sum(!is.na(value)) - 1, 1)) %>%
    ungroup() %>%
    mutate(label = case_when(is.na(value) ~ "",
                             column %in% c("de_total", "events_total") ~ count_label(value),
                             TRUE ~ sprintf("%.0f", value)),
           column = factor(context_columns[column], levels = context_columns),
           edit = factor(edit, levels = rows))
  ggplot(data, aes(column, edit, fill = percentile)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = label), size = minor_mm, family = font,
              colour = ifelse(!is.na(data$percentile) & data$percentile > 70, "white", "black")) +
    scale_fill_gradient(low = "#f7f7f7", high = "#238b45", na.value = "white",
                        limits = c(0, 100), name = "rank among edits (percentile)") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(axis.text.y = element_blank(), axis.text.x.top = element_text(angle = 90, hjust = 0,
                                                                      vjust = 0.5),
          legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

# One column per HEAT repeat that holds an edit: whether the edit lies in it.
panel_edit_heat <- function(context, rows) {
  hit <- sort(unique(na.omit(context$heat_repeat)))
  data <- expand.grid(edit = context$edit, heat = hit, stringsAsFactors = FALSE) %>%
    left_join(context %>% select(edit, heat_repeat), by = "edit") %>%
    mutate(inside = ifelse(!is.na(heat_repeat) & heat_repeat == heat, "yes", "no"),
           heat = factor(paste("HEAT", heat), levels = paste("HEAT", hit)),
           edit = factor(edit, levels = rows))
  ggplot(data, aes(heat, edit, fill = inside)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = c(yes = "#6f42a3", no = "#f2f2f2"), name = "edit in repeat",
                      guide = guide_legend(nrow = 2)) +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(axis.text.y = element_blank(), axis.text.x.top = element_text(angle = 90, hjust = 0,
                                                                      vjust = 0.5),
          legend.position = "bottom", legend.title.position = "top")
}

# Earliest screen day with a fitness defect; depleted by slope alone otherwise.
fitness_defect <- function(first_day, slope_only) {
  day <- suppressWarnings(as.integer(as.character(first_day)))
  slope <- as.character(slope_only) %in% c("True", "TRUE", "true")
  label <- ifelse(!is.na(day), paste("day", day), ifelse(slope, "slope only", "none"))
  days <- sort(unique(day[!is.na(day)]))
  factor(label, levels = c(paste("day", days), "slope only", "none"))
}

panel_edit_fitness <- function(context, rows) {
  data <- context %>%
    transmute(edit = factor(edit, levels = rows), column = "fitness defect",
              defect = fitness_defect(fitness_first_day, fitness_slope_only))
  ramp <- grDevices::colorRampPalette(c("#1d3f6e", "#9bbbe0"))(nlevels(data$defect) - 1)
  ggplot(data, aes(column, edit, fill = defect)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = setNames(c(ramp, "#f2f2f2"), levels(data$defect)),
                      name = "earliest fitness defect", guide = guide_legend(nrow = 2)) +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(axis.text.y = element_blank(), axis.text.x.top = element_text(angle = 90, hjust = 0,
                                                                      vjust = 0.5),
          legend.position = "bottom", legend.title.position = "top")
}

# Two trees facing each other with each edit joined across. The right tree is
# rotated, not rebuilt, to follow the left leaf order, so fewer lines cross.
panel_tanglegram <- function(left, right, left_title, right_title) {
  right <- as.hclust(reorder(as.dendrogram(right),
                             wts = match(right$labels, left$labels[left$order]),
                             agglo.FUN = mean))
  edits <- left$labels
  n <- length(edits)
  scale_tree <- function(tree, flip) {
    tree_segments(tree) %>%
      mutate(across(c(height, height_end), ~ .x / max(tree$height)),
             x = if (flip) 2.6 + height else -height,
             xend = if (flip) 2.6 + height_end else -height_end)
  }
  left_y <- match(edits, left$labels[left$order])
  right_y <- match(edits, right$labels[right$order])
  links <- tibble(edit = edits, y = left_y, yend = right_y)
  ggplot() +
    geom_segment(data = scale_tree(left, FALSE),
                 aes(x = x, xend = xend, y = position, yend = position_end), linewidth = 0.25) +
    geom_segment(data = scale_tree(right, TRUE),
                 aes(x = x, xend = xend, y = position, yend = position_end), linewidth = 0.25) +
    geom_segment(data = links, aes(x = 0.95, xend = 1.65, y = y, yend = yend),
                 linewidth = 0.25, colour = "grey55") +
    annotate("text", x = 0.08, y = left_y, label = edits, hjust = 0, size = minor_mm,
             family = font) +
    annotate("text", x = 2.52, y = right_y, label = edits, hjust = 1, size = minor_mm,
             family = font) +
    annotate("text", x = c(-0.5, 3.1), y = n + 1.1, label = c(left_title, right_title),
             size = major_mm, family = font) +
    scale_y_continuous(limits = c(0.5, n + 1.7), expand = c(0, 0)) +
    scale_x_continuous(limits = c(-1.05, 3.65), expand = c(0, 0)) +
    print_theme + no_axes
}

panel_silhouette <- function(silhouettes, chosen_k) {
  ggplot(silhouettes, aes(k, silhouette, colour = readout)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0.25, fill = "grey93") +
    geom_vline(xintercept = chosen_k, linewidth = 0.25, colour = "grey30") +
    geom_hline(yintercept = c(0.25, 0.5), linetype = "dashed", linewidth = 0.25,
               colour = "grey55") +
    geom_line(linewidth = 0.4) +
    geom_point(size = 1) +
    scale_colour_manual(values = c(readout_colours, joint = "#882d77"), name = "edit profile") +
    scale_x_continuous(breaks = unique(silhouettes$k)) +
    scale_y_continuous(limits = c(0, max(0.6, max(silhouettes$silhouette) + 0.05)),
                       expand = c(0, 0)) +
    labs(x = "number of edit clusters (k)", y = "mean silhouette width") +
    print_theme + square +
    theme(legend.position = "bottom", legend.title.position = "top")
}

panel_co_clustering <- function(together, rows) {
  data <- as.data.frame(as.table(together)) %>%
    setNames(c("edit", "other", "share")) %>%
    mutate(edit = factor(edit, levels = rows), other = factor(other, levels = rows),
           share = 100 * share)
  ggplot(data, aes(other, edit, fill = share)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.0f", share)), size = minor_mm, family = font,
              colour = ifelse(data$share > 60, "white", "black")) +
    scale_fill_gradient(low = "#f7f7f7", high = "#882d77", limits = c(0, 100),
                        name = "resamples in the same cluster (%)") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes + rotated_x +
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

# The splicing factor along SF3B1, with the HEAT repeats and the hotspot window.
panel_along_sf3b1 <- function(context, edit_scores, repeats, hotspot, factor_name,
                              consequence_colours, length_aa = 1304) {
  data <- context %>% select(edit, residue, consequence) %>%
    left_join(edit_scores %>% select(edit, score = all_of(factor_name)), by = "edit")
  span <- range(data$score)
  pad <- 0.08 * diff(span)
  band <- c(span[1] - pad, span[2] + pad)
  ggplot(data, aes(residue, score)) +
    annotate("rect", xmin = hotspot[1], xmax = hotspot[2], ymin = band[1], ymax = band[2],
             fill = "#efe6f5") +
    annotate("rect", xmin = repeats$start, xmax = repeats$end, ymin = band[1] - 3 * pad,
             ymax = band[1] - 1.8 * pad, fill = "grey70") +
    annotate("text", x = hotspot[1] + diff(hotspot) / 2, y = band[2], vjust = -0.4,
             label = sprintf("hotspot window %d-%d", hotspot[1], hotspot[2]),
             size = minor_mm, family = font, colour = "#6f42a3") +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
    geom_segment(aes(xend = residue, y = 0, yend = score), linewidth = 0.25, colour = "grey45") +
    geom_point(aes(colour = consequence), size = 1.4) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             min.segment.length = 0, segment.size = 0.2, box.padding = 0.2,
                             max.overlaps = Inf, seed = 1) +
    scale_colour_manual(values = consequence_colours, name = NULL) +
    scale_x_continuous(limits = c(1, length_aa), breaks = seq(0, 1300, 100),
                       expand = c(0.01, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = "SF3B1 residue (HEAT repeats as grey blocks)",
         y = sprintf("%s mean score (a.u.)", factor_name)) +
    print_theme + theme(legend.position = "bottom")
}

panel_score_against <- function(data, x, y, x_label, y_label, colour, colours,
                                 colour_name, size = NULL, size_name = NULL, log_x = FALSE) {
  mapping <- aes(.data[[x]], .data[[y]], colour = .data[[colour]])
  if (!is.null(size)) mapping$size <- aes(size = .data[[size]])$size
  keep <- data %>% filter(!is.na(.data[[x]]), !is.na(.data[[y]]))
  p <- ggplot(keep, mapping) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
    geom_point(alpha = 0.9) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             colour = "black", min.segment.length = 0, segment.size = 0.2,
                             box.padding = 0.2, max.overlaps = Inf, seed = 1,
                             show.legend = FALSE) +
    scale_colour_manual(values = colours, name = colour_name) +
    labs(x = x_label, y = y_label, subtitle = spearman_label(keep[[x]], keep[[y]])) +
    print_theme + square +
    theme(legend.position = "bottom", legend.box = "vertical", legend.title.position = "top",
          legend.box.just = "left", legend.spacing.y = unit(1, "pt"),
          plot.subtitle = element_text(hjust = 0))
  if (!is.null(size)) p <- p + scale_size_continuous(range = c(0.6, 2.6), name = size_name)
  else p <- p + geom_point(size = 1.4)
  if (log_x) p <- p + scale_x_continuous(transform = pseudo_log, breaks = count_breaks,
                                         labels = scales::label_comma())
  p
}

panel_library_r <- function(correlations, factors) {
  data <- correlations %>%
    mutate(factor = factor(factor, levels = factors),
           covariate = factor(covariate_labels[covariate], levels = rev(covariate_labels)))
  ggplot(data, aes(factor, covariate, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(abs(r) >= 0.3, sprintf("%.1f", r), "")), size = minor_mm,
              family = font) +
    scale_fill_gradient2(low = diverging_rho[["low"]], mid = diverging_rho[["mid"]],
                         high = diverging_rho[["high"]], limits = c(-1, 1),
                         name = "Pearson r over libraries") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

panel_library_scores <- function(library_scores, covariates, story, order_by) {
  data <- library_scores %>%
    select(sample_id, condition, fitted, all_of(story)) %>%
    left_join(covariates %>% select(sample_id, topped_up), by = "sample_id") %>%
    pivot_longer(all_of(story), names_to = "factor", values_to = "score") %>%
    mutate(pool = ifelse(topped_up == 1, "topped up", "one pool"),
           library = ifelse(fitted, "edited, fitted", "control, projected"))
  levels <- data %>% filter(factor == order_by) %>% group_by(condition) %>%
    summarise(m = mean(score), .groups = "drop") %>% arrange(m) %>% pull(condition)
  data <- data %>% mutate(condition = factor(condition, levels = levels),
                          factor = factor(paste(factor, "score (a.u.)"),
                                          levels = paste(story, "score (a.u.)")))
  ggplot(data, aes(condition, score, colour = pool, shape = library)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
    stat_summary(fun = mean, geom = "crossbar", width = 0.6, linewidth = 0.2,
                 colour = "grey40") +
    geom_point(size = 0.9, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
    facet_wrap(~ factor, ncol = 1, scales = "free_y", strip.position = "left") +
    scale_colour_manual(values = c(`one pool` = "#467db8", `topped up` = "#b5700a"),
                        name = NULL) +
    scale_shape_manual(values = c(`edited, fitted` = 16, `control, projected` = 1), name = NULL) +
    labs(x = NULL, y = NULL) +
    print_theme + rotated_x +
    theme(legend.position = "bottom", strip.placement = "outside")
}

# Largest weights of one factor, per readout.
panel_top_weights <- function(weights, factor_name, n = 10) {
  data <- weights %>%
    mutate(readout = ifelse(is_splicing_view(view), "splicing", "expression"),
           w = .data[[factor_name]],
           name = ifelse(readout == "splicing",
                         paste0(label, " (", sub("^splicing |^other splicing$", "", view), ")"),
                         label),
           direct = ifelse(as.character(direct) %in% c("True", "TRUE", "true"),
                           "direct SF3B1 event", "other")) %>%
    group_by(readout) %>%
    slice_max(abs(w), n = n, with_ties = FALSE) %>%
    arrange(w, .by_group = TRUE) %>%
    mutate(name = make.unique(name, sep = " #")) %>%
    ungroup() %>%
    mutate(key = factor(paste(readout, name), levels = paste(readout, name)))
  ggplot(data, aes(w, key, colour = readout, shape = direct)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey70") +
    geom_segment(aes(x = 0, xend = w, yend = key), linewidth = 0.3) +
    geom_point(size = 1.3, fill = "white") +
    facet_wrap(~ readout, ncol = 1, scales = "free_y") +
    scale_y_discrete(labels = function(x) sub("^(splicing|expression) ", "", x)) +
    scale_colour_manual(values = readout_colours, guide = "none") +
    scale_shape_manual(values = c(`direct SF3B1 event` = 16, other = 21),
                       limits = c("direct SF3B1 event", "other"), name = NULL) +
    labs(x = sprintf("%s weight (a.u.)", factor_name), y = NULL,
         title = factor_name) +
    print_theme + theme(legend.position = "bottom")
}

# Spearman rho tiles, printed where BH < 0.1.
panel_rho_tiles <- function(data, column, row) {
  ggplot(data, aes(.data[[column]], .data[[row]], fill = rho)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(!is.na(bh) & bh < 0.1, sprintf("%.1f", rho), "")),
              size = minor_mm, family = font) +
    scale_fill_gradient2(low = diverging_rho[["low"]], mid = diverging_rho[["mid"]],
                         high = diverging_rho[["high"]], limits = c(-1, 1), na.value = "grey93",
                         name = "Spearman rho over edits") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes +
    theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
          legend.title.position = "top")
}

panel_external <- function(external, factors) {
  panel_rho_tiles(external %>% mutate(factor = factor(factor, levels = factors),
                                      measure = factor(measure, levels = rev(unique(measure)))),
                  "factor", "measure")
}

upright_top <- theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5))
bottom_key <- theme(legend.position = "bottom", legend.key.width = unit(6, "mm"),
                    legend.title.position = "top")

panel_program_classes <- function(tests, programs) {
  panel_rho_tiles(tests %>% mutate(row = factor(row, levels = rev(programs)),
                                   column = factor(column, levels = unique(column))),
                  "column", "row") + upright_top
}

# The regulator panels share their rows: `genes` from top to bottom.
panel_regulator_logfc <- function(logfc, genes, edits) {
  data <- logfc %>% filter(gene_name %in% genes) %>%
    pivot_longer(-gene_name, names_to = "edit", values_to = "logfc") %>%
    mutate(gene_name = factor(gene_name, levels = rev(genes)),
           edit = factor(edit, levels = edits))
  limit <- max(abs(data$logfc))
  ggplot(data, aes(edit, gene_name, fill = logfc)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    scale_fill_gradient2(low = diverging[["low"]], mid = diverging[["mid"]],
                         high = diverging[["high"]], limits = c(-limit, limit),
                         name = "bulk log2 fold change") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes + upright_top + bottom_key
}

panel_regulator_rho <- function(correlations, genes, factors) {
  data <- correlations %>% filter(gene_name %in% genes, factor %in% factors) %>%
    mutate(gene_name = factor(gene_name, levels = rev(genes)),
           factor = factor(factor, levels = factors))
  panel_rho_tiles(data, "factor", "gene_name") + upright_top +
    theme(axis.text.y = element_blank())
}

panel_regulator_calls <- function(calls, genes) {
  columns <- c(de = "DE", spliced = "differentially spliced",
               frame_disrupting = "frame-disrupted")
  data <- calls %>% pivot_longer(all_of(names(columns)), names_to = "column",
                                 values_to = "edits") %>%
    mutate(gene_name = factor(gene_name, levels = rev(genes)),
           column = factor(columns[column], levels = columns))
  ggplot(data, aes(column, gene_name, fill = edits)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = ifelse(is.na(edits) | edits == 0, "", edits)), size = minor_mm,
              family = font) +
    scale_fill_gradient(low = "#f7f7f7", high = "#9a9a9a",
                        limits = c(0, max(1, data$edits, na.rm = TRUE)),
                        breaks = function(limits) unique(round(pretty(limits))),
                        na.value = "#f7f7f7", name = "number of edits") +
    scale_x_discrete(position = "top") +
    coord_fixed(expand = FALSE) +
    labs(x = "edits with the gene", y = NULL) +
    print_theme + tile_axes + upright_top + bottom_key +
    theme(axis.text.y = element_blank(),
          axis.title.x.top = element_text(margin = margin(b = 2, unit = "mm")))
}

panel_regulator_programs <- function(percentiles, genes, top = 99) {
  # A regulator the screen did not measure keeps its row, in grey.
  data <- percentiles %>% filter(gene_name %in% genes) %>%
    mutate(gene_name = factor(gene_name, levels = rev(genes)),
           program = factor(program, levels = sort(unique(program)))) %>%
    complete(gene_name, program)
  ggplot(data, aes(program, gene_name, fill = percentile)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_point(data = data %>% filter(percentile >= top),
               aes(shape = sprintf("top %d%%", 100 - top)), size = 0.9,
               fill = "white", colour = "black", stroke = 0.2) +
    scale_shape_manual(values = 21, name = NULL) +
    scale_fill_gradient(low = "#f7f7f7", high = "#882d77", limits = c(0, 100),
                        na.value = "grey85", name = "rank in cNMF program (percentile)") +
    scale_x_discrete(position = "top") +
    scale_y_discrete(drop = FALSE) +
    coord_fixed(expand = FALSE) +
    labs(x = "cNMF program", y = NULL) +
    print_theme + tile_axes + bottom_key +
    theme(axis.text.y = element_blank())
}

# The four regulator panels for one set of genes. row_order: "alphabetical" or
# "given". Returns the figure and its height in mm.
figure_regulators <- function(genes, logfc, correlations, logcpm, events, spectra,
                              edits, factors, row_order = "alphabetical") {
  percentiles <- if (!is.null(spectra)) program_percentiles(spectra, genes)
  genes <- switch(row_order, alphabetical = sort(genes), given = genes)
  programs <- if (is.null(percentiles)) placeholder_panel("no cNMF spectra") else
    panel_regulator_programs(percentiles, genes) + labs(tag = "d")
  n_programs <- if (is.null(percentiles)) 15 else length(unique(percentiles$program))
  figure <- wrap_plots(
    A = panel_regulator_logfc(logfc, genes, edits) + labs(tag = "a"),
    B = panel_regulator_rho(correlations, genes, factors) + labs(tag = "b"),
    C = panel_regulator_calls(regulator_calls(genes, logcpm, events), genes) +
      labs(tag = "c"),
    D = programs,
    design = "ABCD", widths = cells(c(length(edits), length(factors), 3, n_programs)),
    heights = cells(length(genes)), guides = "collect") &
    print_tags & theme(legend.position = "bottom", legend.box = "horizontal")
  list(figure = figure, height_mm = cell_mm * length(genes) + 52)
}

# Percent of genes moved toward the stop-prone form per edit, all genes and
# regulators; blank under min_genes, where a percent rests on too few genes.
panel_stop_prone <- function(summary, edits, min_genes = 10) {
  data <- bind_rows(
    summary %>% transmute(edit, set = "all genes", n = genes, moved = toward),
    summary %>% transmute(edit, set = "splicing regulators", n = regulators,
                          moved = regulators_toward)) %>%
    filter(n >= min_genes) %>%
    mutate(percent = 100 * moved / n, edit = factor(edit, levels = rev(edits))) %>%
    bind_cols(wilson_percent(.$moved, .$n))
  ggplot(data, aes(percent, edit, colour = set)) +
    geom_vline(xintercept = 50, linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    geom_linerange(aes(xmin = low, xmax = high), linewidth = 0.25) +
    geom_point(size = 1.4) +
    geom_text(aes(x = ifelse(set == "all genes", 103, 116), label = n), size = minor_mm,
              family = font, hjust = 0, show.legend = FALSE) +
    scale_colour_manual(values = c(`all genes` = "grey25", `splicing regulators` = "#e1475e"),
                        name = NULL) +
    scale_x_continuous(limits = c(0, 126), breaks = seq(0, 100, 25),
                       expand = expansion(mult = c(0.02, 0))) +
    scale_y_discrete(drop = FALSE) +
    labs(x = "genes moved toward the stop-prone form (%); right: genes", y = NULL) +
    print_theme + theme(legend.position = "bottom")
}

# Stop-prone against in-frame events of the same edit: points on the diagonal
# move both kinds alike. Edits under min_genes in either kind are left out.
panel_direction_control <- function(by_kind, min_genes = 10) {
  wide <- by_kind %>% filter(kind %in% c("stop-prone", "in frame"), genes >= min_genes) %>%
    mutate(kind = ifelse(kind == "in frame", "frame", "stop")) %>%
    pivot_wider(id_cols = edit, names_from = kind,
                values_from = c(percent, low, high)) %>%
    filter(!is.na(percent_frame), !is.na(percent_stop))
  ggplot(wide, aes(percent_frame, percent_stop)) +
    geom_abline(linewidth = 0.25, linetype = "dashed", colour = "grey60") +
    geom_linerange(aes(xmin = low_frame, xmax = high_frame), linewidth = 0.2,
                   colour = "grey55") +
    geom_linerange(aes(ymin = low_stop, ymax = high_stop), linewidth = 0.2, colour = "grey55") +
    geom_point(size = 1.2) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             min.segment.length = 0, segment.size = 0.2, box.padding = 0.2,
                             max.overlaps = Inf, seed = 1) +
    scale_x_continuous(limits = c(0, 100)) + scale_y_continuous(limits = c(0, 100)) +
    labs(x = "in-frame events: genes moved toward\nthe unannotated form (%)",
         y = "stop-prone events: genes moved toward\nthe stop-prone form (%)") +
    print_theme + square
}

# Percent of genes moved toward the stop-prone form by rMATS class, genes printed.
panel_direction_classes <- function(by_class, edits, min_genes = 10) {
  data <- by_class %>% filter(genes >= min_genes) %>%
    mutate(edit = factor(edit, levels = rev(edits)))
  ggplot(data, aes(event, edit, fill = percent)) +
    geom_tile(colour = "white", linewidth = 0.2) +
    geom_text(aes(label = genes), size = minor_mm, family = font) +
    scale_fill_gradient2(low = diverging[["low"]], mid = diverging[["mid"]],
                         high = diverging[["high"]], midpoint = 50, limits = c(0, 100),
                         name = "genes moved toward\nthe stop-prone form (%)") +
    scale_x_discrete(position = "top") + scale_y_discrete(drop = FALSE) +
    coord_fixed(expand = FALSE) +
    labs(x = NULL, y = NULL) +
    print_theme + tile_axes + upright_top + bottom_key
}

# Cells behind each variant's mean usage, named as the edits are.
usage_cells <- function(usage) {
  cells <- usage %>% filter(subset == "all_moi1") %>% distinct(variant, n_cells)
  setNames(cells$n_cells, sub("\\*$", "ter", cells$variant))
}

# The points behind the factor to program correlations: one facet per pair,
# factor score against program usage, one point per edit.
panel_program_scatter <- function(pairs, rise, edit_scores, cells) {
  data <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
    edits <- intersect(edit_scores$edit, rownames(rise))
    tibble(edit = edits, pair = pairs$label[i],
           score = edit_scores[[pairs$factor[i]]][match(edits, edit_scores$edit)],
           usage = rise[edits, pairs$program[i]], cells = cells[edits])
  })) %>% mutate(pair = factor(pair, levels = pairs$label))
  ggplot(data, aes(score, usage)) +
    geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
    geom_point(aes(size = cells), alpha = 0.8) +
    ggrepel::geom_text_repel(aes(label = edit), size = minor_mm, family = font,
                             min.segment.length = 0, segment.size = 0.2, box.padding = 0.15,
                             max.overlaps = Inf, seed = 1) +
    scale_size_continuous(range = c(0.4, 2.4), name = "cells of the variant") +
    facet_wrap(~pair, ncol = 3, scales = "free") +
    labs(x = "mean factor score (a.u.)",
         y = "program usage against controls (centred log2 ratio)") +
    print_theme + theme(legend.position = "bottom", strip.text = element_text(hjust = 0))
}
