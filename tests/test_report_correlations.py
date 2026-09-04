"""The rank correlation and editing dose helpers the reports share.

These are numerical and silent when wrong: a partial correlation that ignores
its covariate, or a dose that averages over libraries the analysis excluded,
still renders a figure with a plausible number on it.

Skipped when Rscript is absent.
"""

import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
HELPERS = ROOT / "workflow" / "report" / "correlations.R"

pytestmark = pytest.mark.skipif(shutil.which("Rscript") is None,
                                reason="Rscript not on PATH")

PREAMBLE = f"""
suppressMessages(library(dplyr))
source("{HELPERS}")
set.seed(1)
"""


def run_r(body):
    result = subprocess.run(["Rscript", "-e", PREAMBLE + textwrap.dedent(body)],
                            capture_output=True, text=True, timeout=600)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout.strip()


def test_a_correlation_over_three_points_is_not_reported():
    assert run_r("cat(is.na(spearman_or_na(1:3, c(2, 1, 3))))") == "TRUE"
    assert run_r("cat(is.na(spearman_or_na(1:4, c(2, 1, 3, 4))))") == "FALSE"


def test_a_monotone_pair_is_one_whatever_the_shape():
    assert run_r("cat(spearman_or_na(1:10, exp(1:10)))") == "1"


def test_the_partial_correlation_removes_a_shared_driver():
    """x and y are both z plus noise, so nothing is left once z is out."""
    out = run_r("""
        z <- rnorm(200)
        x <- z + rnorm(200, sd = 0.1)
        y <- z + rnorm(200, sd = 0.1)
        cat(round(spearman_or_na(x, y), 2), round(partial_spearman(x, y, z), 2))
    """)
    raw, partial = (float(value) for value in out.split())
    assert raw > 0.9
    assert abs(partial) < 0.3


def test_the_partial_correlation_keeps_a_real_association():
    out = run_r("""
        z <- rnorm(200)
        x <- rnorm(200)
        y <- x + 0.2 * z + rnorm(200, sd = 0.1)
        cat(round(partial_spearman(x, y, z), 2))
    """)
    assert float(out) > 0.8


def test_the_partial_correlation_needs_six_points():
    assert run_r("cat(is.na(partial_spearman(1:5, 1:5, 1:5)))") == "TRUE"


def test_the_permutation_p_is_bounded_and_finds_a_real_signal():
    out = run_r("""
        x <- 1:12
        cat(spearman_permutation_p(x, x, draws = 2000),
            spearman_permutation_p(x, c(5, 2, 9, 1, 12, 3, 7, 4, 11, 6, 8, 10),
                                   draws = 2000))
    """)
    perfect, shuffled = (float(value) for value in out.split())
    assert perfect == pytest.approx(1 / 2001)
    assert shuffled > 0.05


def test_the_permutation_p_repeats_on_the_same_seed():
    out = run_r("""
        y <- c(3, 1, 4, 1, 5, 9, 2, 6)
        cat(spearman_permutation_p(1:8, y, draws = 500, seed = 7),
            spearman_permutation_p(1:8, y, draws = 500, seed = 7))
    """)
    first, second = out.split()
    assert first == second


SAMPLES = """
samples <- tibble::tibble(
  sample_id = c("a1", "a2", "b1", "b2"),
  condition_id = c("A", "A", "B", "B"),
  editing_eff = c(10, 30, 50, 50),
  pf_clusters = c(100, 200, 300, 300))
fractions <- tibble::tibble(
  sample_id = c("a1", "a2", "b1", "b2", "a1"),
  sample_condition = c("A", "A", "B", "B", "A"),
  own_site = c(TRUE, TRUE, TRUE, TRUE, FALSE),
  alt_fraction = c(0.1, 0.2, 0.4, 0.6, 0.99))
"""


def test_the_dose_averages_the_two_measurements_per_condition():
    out = run_r(SAMPLES + """
        dose <- editing_dose(samples, fractions)
        row <- dose[dose$condition_id == "A", ]
        cat(row$libraries, row$gdna_editing, row$gdna_editing_min,
            row$gdna_editing_max, row$rna_allele_fraction, row$depth)
    """)
    libraries, gdna, low, high, rna, depth = out.split()
    assert (libraries, gdna, low, high, rna, depth) == \
        ("2", "20", "10", "30", "15", "150")


def test_an_off_target_site_is_not_part_of_the_dose():
    """The same library appears again at another condition's site."""
    out = run_r(SAMPLES + """
        cat(editing_dose(samples, fractions)$rna_allele_fraction)
    """)
    assert out.split() == ["15", "50"]


def test_a_library_left_out_of_the_analysis_is_left_out_of_the_dose():
    out = run_r(SAMPLES + """
        kept <- samples[samples$sample_id != "a2", ]
        dose <- editing_dose(kept, fractions)
        row <- dose[dose$condition_id == "A", ]
        cat(row$libraries, row$gdna_editing, row$rna_allele_fraction)
    """)
    assert out.split() == ["1", "10", "10"]


def test_the_correlation_table_has_a_row_per_effect_and_dose():
    out = run_r("""
        table <- data.frame(effect_a = 1:10, effect_b = c(2, 1, 4, 3, 6, 5, 8, 7, 10, 9),
                            gdna_editing = 1:10, depth = c(1, 3, 2, 5, 4, 7, 6, 9, 8, 10))
        got <- dose_correlations(table, c("effect_a", "effect_b"),
                                 c("gdna_editing"), draws = 500)
        cat(nrow(got), names(got), round(got$rho[1], 3))
    """)
    parts = out.split()
    assert parts[0] == "2"
    assert parts[1:7] == ["effect", "dose", "n", "rho", "rho_given_depth",
                          "p_permutation"]
    assert parts[7] == "1"
