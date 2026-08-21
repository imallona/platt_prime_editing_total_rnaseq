# Reading rMATS MATS tables, shared by the reports that count events.
#
# The coverage rule, the near-constitutive filter and the FDR recomputation are
# the R half of the ones in workflow/scripts/collect_rmats.py. Changing one
# without the other makes a report disagree with the summary table. ADR 0007
# and ADR 0008.

# Lowest inclusion plus skipping count over the replicates of both groups. rMATS
# writes those counts comma separated, one value per replicate.
informative_reads <- function(table) {
  lowest <- function(inclusion, skipping) {
    left <- strsplit(inclusion, ",", fixed = TRUE)
    right <- strsplit(skipping, ",", fixed = TRUE)
    vapply(seq_along(left),
           function(i) min(as.numeric(left[[i]]) + as.numeric(right[[i]])),
           numeric(1))
  }
  pmin(lowest(table$IJC_SAMPLE_1, table$SJC_SAMPLE_1),
       lowest(table$IJC_SAMPLE_2, table$SJC_SAMPLE_2))
}

# Event keys worth testing, from results/splicing/rmats/event_stats.tsv.
#
# An event whose PSI sits at one extreme in every library carries no splicing
# difference to find. Deciding that once over all libraries, rather than inside
# each comparison, keeps every contrast correcting across the same family.
# ADR 0008.
variable_events <- function(stats, psi_floor = 0.05, min_mean_reads = 0) {
  keep <- stats$mean_reads >= min_mean_reads
  if (psi_floor > 0) {
    ceiling <- 1 - psi_floor
    keep <- keep & !(stats$psi_q95 < psi_floor | stats$psi_q05 > ceiling)
  }
  stats$key[keep]
}

# The coordinate columns that define an event, so the same event is recognised
# across contrasts: rMATS renumbers IDs in every run. They differ between the
# classes, so they are taken by name pattern rather than listed.
rmats_coordinate_pattern <- "(Start_0base|End|ES|EE)$"

rmats_event_key <- function(table) {
  coordinates <- sort(grep(rmats_coordinate_pattern, names(table), value = TRUE))
  do.call(paste, c(list(table$chr, table$strand), table[coordinates],
                   list(sep = ":")))
}

# Two columns aligned to the rows of one MATS table: the FDR recomputed over the
# events that pass the filters, and whether the event is called.
#
# rMATS corrects across every event it could count, most of which carry too few
# reads to read. Selecting on that FDR and filtering afterwards does not control
# the false discovery rate of what is left, so the filters run first and
# Benjamini-Hochberg is recomputed over the survivors. One MATS file is one
# event class of one contrast, which is the family rMATS itself corrects within.
#
# A filtered out event gets NA rather than its rMATS FDR, so a report cannot use
# the two interchangeably by accident.
rmats_call_table <- function(table, fdr, min_delta_psi, min_reads,
                             keys = NULL) {
  pvalue <- as.numeric(table$PValue)
  delta <- as.numeric(table$IncLevelDifference)
  keep <- !is.na(pvalue) & !is.na(delta) & informative_reads(table) >= min_reads
  if (!is.null(keys)) keep <- keep & rmats_event_key(table) %in% keys

  refiltered <- rep(NA_real_, nrow(table))
  if (any(keep)) refiltered[keep] <- stats::p.adjust(pvalue[keep], method = "BH")
  data.frame(
    refiltered_fdr = refiltered,
    significant = !is.na(refiltered) & refiltered <= fdr &
                  abs(delta) >= min_delta_psi)
}

