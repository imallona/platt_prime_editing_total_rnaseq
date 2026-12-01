# The A3SS fraction inside and outside HEAT 4-7, for the numbers the text
# quotes beside figure 3g.
#
# One value per edit: its A3SS calls over all its calls, as in
# panel_hd_a3ss_share of heat_severity_panels.R. Nonsense and synonymous edits
# are left out for the reasons given in hd_group_test. Prints the per edit
# table, the mean, median and interquartile range of each group, the Wilcoxon
# rank-sum test the panel reports, the Hodges-Lehmann shift and the fractions
# obtained by pooling the events of a group.
#
# Run by hand; it is not a Snakemake rule.
#
# Rscript workflow/scripts/a3ss_share_query.R \
#   --features results/reports/edit_features.tsv \
#   --repeats config/sf3b1_heat_repeats_cretu2016.tsv

option <- function(args, name, fallback = NULL) {
  hit <- which(args == name)
  if (length(hit) == 0) return(fallback)
  args[hit[1] + 1]
}

args <- commandArgs(trailingOnly = TRUE)
features_path <- option(args, "--features", "results/reports/edit_features.tsv")
repeats_path <- option(args, "--repeats", "config/sf3b1_heat_repeats_cretu2016.tsv")
region <- option(args, "--region", "HEAT 4-7")

features <- read.delim(features_path, check.names = FALSE)
repeats <- read.delim(repeats_path)
inside_repeats <- repeats[!is.na(repeats$region) & repeats$region == region, ]
if (!nrow(inside_repeats)) stop("no repeat carries region ", region, call. = FALSE)
window <- c(start = min(inside_repeats$start), end = max(inside_repeats$end))

data <- features[!features$consequence %in% c("nonsense", "synonymous") &
                   !is.na(features$events_total) & features$events_total > 0, ]
data$share <- 100 * data$events_a3ss / data$events_total
data$group <- ifelse(data$residue >= window[["start"]] & data$residue <= window[["end"]],
                     region, paste("outside", region))

cat(sprintf("%s spans residues %d to %d (Cretu et al. 2016)\n\n",
            region, window[["start"]], window[["end"]]))
print(data[order(data$group, -data$share),
           c("edit", "residue", "group", "events_a3ss", "events_total", "share")],
      row.names = FALSE, digits = 3)

cat("\n")
for (name in unique(data$group)) {
  value <- data$share[data$group == name]
  pooled <- 100 * sum(data$events_a3ss[data$group == name]) /
    sum(data$events_total[data$group == name])
  cat(sprintf("%s: n = %d, mean %.1f, median %.1f, IQR %.1f to %.1f, range %.1f to %.1f, pooled %.1f\n",
              name, length(value), mean(value), median(value),
              quantile(value, 0.25), quantile(value, 0.75),
              min(value), max(value), pooled))
}

test <- wilcox.test(share ~ group, data = data, conf.int = TRUE)
cat(sprintf("\nWilcoxon rank-sum W = %g, p = %.4f\n", test$statistic, test$p.value))
cat(sprintf("Hodges-Lehmann shift %.1f points, 95%% CI %.1f to %.1f\n",
            test$estimate, test$conf.int[1], test$conf.int[2]))
