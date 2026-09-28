"""expression_splicing_functions.R on synthetic data with a known answer."""

import os
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
FUNCTIONS = ROOT / "workflow" / "scripts" / "expression_splicing_functions.R"


def edger_rscript():
    candidates = [os.environ.get("RSCRIPT"),
                  Path.home() / "miniconda3" / "envs" / "sf3b1-edger" / "bin" / "Rscript"]
    return next((str(c) for c in candidates if c and Path(c).exists()), None)


RSCRIPT = edger_rscript()
pytestmark = pytest.mark.skipif(RSCRIPT is None, reason="needs an Rscript")


def run_r(tmp_path, body):
    script = tmp_path / "probe.R"
    script.write_text(f'source("{FUNCTIONS}")\nset.seed(7)\n' + body)
    result = subprocess.run([RSCRIPT, str(script)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr[-2500:]
    return result.stdout.split()


# 16 edits, 300 genes, 80 events. A latent edit score drives the first 40 genes
# and the first 20 events; the rest is noise.
PLANTED = r"""
n <- 16; latent <- rnorm(n)
x_raw <- matrix(rnorm(n * 300), n); y_raw <- matrix(rnorm(n * 80), n)
x_raw[, 1:40] <- x_raw[, 1:40] + 3 * latent
y_raw[, 1:20] <- y_raw[, 1:20] - 3 * latent
dimnames(x_raw) <- list(paste0("e", 1:n), paste0("g", 1:300))
dimnames(y_raw) <- list(paste0("e", 1:n), paste0("k", 1:80))
x <- zscore(x_raw); y <- zscore(y_raw)
fit <- pls_fit(x, y)
"""


def test_the_thin_form_equals_the_direct_svd(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
direct <- svd(crossprod(x, y) / (n - 1))
k <- 5
cat(max(abs(fit$d[1:k] - direct$d[1:k])),
    min(abs(sapply(1:k, function(a) cor(fit$u[, a], direct$u[, a])))),
    min(abs(sapply(1:k, function(a) cor(fit$v[, a], direct$v[, a])))))
""")
    assert float(out[0]) < 1e-8
    assert float(out[1]) > 0.999999
    assert float(out[2]) > 0.999999


def test_a_planted_axis_is_found_on_the_right_variables(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
p <- pls_permutation(x, y, 500)$p
top_genes <- order(-abs(fit$u[, 1]))[1:40]
top_events <- order(-abs(fit$v[, 1]))[1:20]
cat(p[1], mean(top_genes <= 40), mean(top_events <= 20),
    sign(cor(fit$u[1:40, 1], rep(1, 40)) ), abs(cor(fit$x_scores[, 1], latent)))
""")
    assert float(out[0]) < 0.01
    assert float(out[1]) > 0.9
    assert float(out[2]) > 0.9
    assert float(out[4]) > 0.9


def test_the_planted_genes_and_events_load_with_opposite_signs(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
cat(sign(mean(fit$u[1:40, 1])) * sign(mean(fit$v[1:20, 1])))
""")
    assert out == ["-1"]


def test_the_permutation_p_is_roughly_uniform_on_independent_views(tmp_path):
    out = run_r(tmp_path, r"""
p <- replicate(60, {
  x <- zscore(matrix(rnorm(16 * 100), 16)); y <- zscore(matrix(rnorm(16 * 50), 16))
  pls_permutation(x, y, 200, seed = sample(1e6, 1))$p[1]
})
cat(mean(p < 0.05), mean(p < 0.5))
""")
    assert float(out[0]) < 0.15
    assert 0.3 < float(out[1]) < 0.7


def test_the_bootstrap_ratios_follow_the_planted_variables(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
b <- pls_bootstrap(x, y, fit, 1:2, 200)
cat(median(abs(b$u[1:40, 1])), median(abs(b$u[41:300, 1])),
    all(sign(b$u[, 1]) == sign(fit$u[, 1])))
""")
    assert float(out[0]) > 3
    assert float(out[1]) < 2
    assert out[2] == "TRUE"


def test_leaving_an_edit_out_keeps_a_planted_axis(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
loo <- pls_leave_one_out(x_raw, y_raw, fit, 1:2)
cat(nrow(loo), min(loo[, 1]))
""")
    assert out[0] == "16"
    assert float(out[1]) > 0.8


def test_per_allele_scaling_divides_each_edit(tmp_path):
    out = run_r(tmp_path, r"""
m <- matrix(c(1, 2, 3, 4), 2, dimnames = list(c("a", "b"), NULL))
s <- per_allele(m, c(a = 0.5, b = 0.25))
cat(s["a", ], s["b", ])
bad <- tryCatch(per_allele(m, c(a = 0.5)), error = function(e) "stopped")
cat("", bad)
""")
    assert out == ["2", "6", "8", "16", "stopped"]


def test_a_constant_column_is_dropped_before_scaling(tmp_path):
    out = run_r(tmp_path, r"""
m <- cbind(a = c(1, 2, 3), b = c(5, 5, 5))
cat(colnames(zscore(m)))
""")
    assert out == ["a"]


def test_the_agreement_of_an_analysis_with_itself_is_one(tmp_path):
    out = run_r(tmp_path, PLANTED + r"""
cat(salience_agreement(fit, fit, 1:2))
""")
    assert [round(float(v), 6) for v in out] == [1.0, 1.0]


def test_delta_psi_is_edit_mean_minus_control_mean(tmp_path):
    out = run_r(tmp_path, r"""
psi_long <- data.frame(key = rep(c("k1", "k2"), each = 5),
                       sample_id = rep(c("a1", "a2", "b1", "c1", "c2"), 2),
                       psi = c(0.8, 0.6, 0.5, 0.2, 0.4, 0.1, NA, 0.2, 0.5, 0.5))
condition <- c(a1 = "A", a2 = "A", b1 = "B", c1 = "ctrl", c2 = "ctrl")
d <- delta_psi_matrix(psi_long, condition, c("A", "B"))
cat(round(d["k1", ], 3), round(d["k2", ], 3))
""")
    assert out == ["0.4", "0.2", "-0.4", "-0.3"]


def test_an_event_missing_in_an_edit_is_dropped(tmp_path):
    out = run_r(tmp_path, r"""
psi_long <- data.frame(key = c("k1", "k1", "k1", "k2", "k2"),
                       sample_id = c("a1", "b1", "c1", "a1", "c1"),
                       psi = c(0.8, 0.5, 0.2, 0.3, 0.1))
condition <- c(a1 = "A", b1 = "B", c1 = "ctrl")
cat(rownames(delta_psi_matrix(psi_long, condition, c("A", "B"))))
""")
    assert out == ["k1"]


def test_the_partial_test_uses_the_design_df_and_is_calibrated(tmp_path):
    out = run_r(tmp_path, r"""
condition <- factor(rep(1:18, each = 3))
design <- model.matrix(~ condition)
p <- replicate(2000, partial_test(rnorm(54) + as.numeric(condition),
                                  rnorm(54) + as.numeric(condition), design)[["p"]])
cat(partial_test(rnorm(54), rnorm(54), design)[["df"]], mean(p < 0.05), mean(p < 0.01))
""")
    assert out[0] == "35"
    assert 0.03 < float(out[1]) < 0.07
    assert float(out[2]) < 0.02


def test_a_planted_within_edit_coupling_is_found(tmp_path):
    out = run_r(tmp_path, r"""
condition <- factor(rep(1:18, each = 3))
shared <- rnorm(54)
scores <- rbind(M1 = shared + rnorm(54, sd = 0.3) + as.numeric(condition), M2 = rnorm(54))
psi <- rbind(k1 = shared + as.numeric(condition))
colnames(scores) <- colnames(psi) <- paste0("s", 1:54)
w <- within_edit(scores, psi, data.frame(condition = condition))
cat(w$p[w$module == "M1"] < 1e-6, w$p[w$module == "M2"] > 1e-3)
""")
    assert out == ["TRUE", "TRUE"]


def test_modules_group_genes_with_shared_profiles(tmp_path):
    out = run_r(tmp_path, r"""
base <- rnorm(16)
profile <- rbind(t(replicate(20, base + rnorm(16, sd = 0.1))),
                 t(replicate(20, -base + rnorm(16, sd = 0.1))),
                 t(replicate(5, rnorm(16))))
rownames(profile) <- paste0("g", 1:45)
m <- expression_modules(profile, cut = 0.5, min_genes = 15)
cat(length(unique(m[1:20])), length(unique(m[21:40])), m[1] != m[21], all(is.na(m[41:45])))
""")
    assert out == ["1", "1", "TRUE", "TRUE"]


CIS = r"""
genes <- paste0("g", 1:60)
log_fc <- cbind(A = c(rep(-1, 20), rep(0, 20), rep(0.1, 20)),
                B = c(rep(-0.8, 20), rep(0.1, 20), rep(0, 20)))
fdr <- cbind(A = c(rep(0.001, 20), rep(0.5, 40)), B = c(rep(0.001, 20), rep(0.5, 40)))
rownames(log_fc) <- rownames(fdr) <- genes
consequence <- data.frame(
  contrast = rep(c("A_vs_intergenic", "B_vs_intergenic"), each = 40),
  gene_id = rep(genes[1:40], 2),
  delta_psi = rep(c(rep(0.3, 20), rep(0.2, 20)), 2),
  consequence = rep(c(rep("frameshift", 20), rep("in frame", 20)), 2),
  toward_nonproductive = rep(c(rep("True", 20), rep("", 20)), 2))
cis <- cis_groups(consequence, log_fc, fdr, 0.05)
"""


def test_genes_moved_toward_a_premature_stop_are_grouped(tmp_path):
    out = run_r(tmp_path, CIS + r"""
cat(sum(cis$group == "toward premature stop"), sum(cis$group == "in frame"))
""")
    assert out == ["40", "40"]


def test_the_cis_test_finds_lower_expression(tmp_path):
    out = run_r(tmp_path, CIS + r"""
t <- cis_tests(cis)
toward <- t$pooled[t$pooled$comparison == "toward premature stop minus in frame", ]
cat(nrow(t$pooled), toward$difference < 0, toward$p < 1e-6, all(t$per_edit$p < 1e-4))
""")
    assert out == ["1", "TRUE", "TRUE", "TRUE"]


def test_genes_moved_away_from_a_premature_stop_are_compared_too(tmp_path):
    out = run_r(tmp_path, r"""
genes <- data.frame(edit = rep(c("A", "B"), each = 30),
                    group = rep(c(rep("in frame", 10), rep("away from premature stop", 10),
                                  rep("toward premature stop", 10)), 2),
                    logFC = rep(c(rnorm(10, 0, 0.05), rnorm(10, 0.5, 0.05),
                                  rnorm(10, -0.5, 0.05)), 2))
t <- cis_tests(genes)
away <- t$pooled[t$pooled$comparison == "away from premature stop minus in frame", ]
toward <- t$pooled[t$pooled$comparison == "toward premature stop minus in frame", ]
cat(away$difference > 0.4, toward$difference < -0.4, away$genes, away$in_frame_genes)
""")
    assert out == ["TRUE", "TRUE", "20", "20"]


def test_the_share_of_down_genes_with_a_premature_stop(tmp_path):
    out = run_r(tmp_path, CIS + r"""
s <- cis_share(cis, fdr, log_fc, 0.05)
cat(s$down_genes, s$share)
""")
    assert out == ["20", "20", "1", "1"]


def test_the_strongest_event_of_a_gene_decides_its_group(tmp_path):
    out = run_r(tmp_path, r"""
log_fc <- cbind(A = c(g1 = -1)); fdr <- cbind(A = c(g1 = 0.01))
consequence <- data.frame(contrast = "A_vs_x", gene_id = c("g1", "g1"),
                          delta_psi = c(0.1, -0.5), consequence = c("in frame", "frameshift"),
                          toward_nonproductive = c("", "True"))
cat(cis_groups(consequence, log_fc, fdr, 0.05)$group)
""")
    assert out == ["toward", "premature", "stop"]


def test_regulator_enrichment_is_matched_on_expression(tmp_path):
    out = run_r(tmp_path, r"""
universe <- paste0("g", 1:2000)
log_cpm <- setNames(seq(0, 10, length.out = 2000), universe)
members <- universe[seq(1, 2000, by = 10)]
# Flagged genes are the highly expressed ones: raw overlap follows expression only.
flagged_expression <- universe[1500:2000]
flagged_members <- union(members[1:100], universe[1500:1600])
a <- matched_enrichment(universe, flagged_expression, members, log_cpm)
b <- matched_enrichment(universe, flagged_members, members, log_cpm)
cat(abs(log(a$odds_ratio)) < 0.5, b$odds_ratio > 3, b$p < 1e-6)
""")
    assert out == ["TRUE", "TRUE", "TRUE"]


def test_ntile_splits_evenly(tmp_path):
    out = run_r(tmp_path, r"""
cat(as.vector(table(dplyr_ntile(1:100, 10))))
""")
    assert out == ["10"] * 10
