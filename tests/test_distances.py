"""The distance functions the two reports share.

These are numerical and silent when wrong: a distance matrix with a NaN, or one
whose MDS spreads its variation evenly over every axis, still renders a figure.
Both happened before these tests existed.

Skipped when Rscript is absent. Only the base R functions in distances.R are
exercised, so no R packages are needed.
"""

import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
DISTANCES = ROOT / "workflow" / "report" / "distances.R"

pytestmark = pytest.mark.skipif(shutil.which("Rscript") is None,
                                reason="Rscript not on PATH")

# A matrix with real structure: five of the fifty columns are shifted on two
# hundred of the rows. An MDS worth drawing puts that on its first axis.
PREAMBLE = f"""
source("{DISTANCES}")
set.seed(1)
m <- matrix(rnorm(5000 * 50), nrow = 5000,
            dimnames = list(NULL, paste0("s", seq_len(50))))
m[1:200, 1:5] <- m[1:200, 1:5] + 3
"""


def run_r(body):
    result = subprocess.run(["Rscript", "-e", PREAMBLE + textwrap.dedent(body)],
                            capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout.strip()


@pytest.mark.parametrize("fn", ["common_logfc_distance", "leading_logfc_distance"])
def test_distance_is_well_formed(fn):
    out = run_r(f"""
        d <- as.matrix({fn}(m, 200))
        cat(any(is.na(d)), all(diag(d) == 0), isSymmetric(d), all(d >= 0))
    """)
    assert out == "FALSE TRUE TRUE TRUE", out


def test_common_distance_concentrates_the_structure():
    """cmdscale on a non-euclidean distance spreads variation over every axis.

    The pairwise leading logFC does exactly that, which is why it is not the
    default for the MDS.
    """
    out = run_r("""
        share <- function(d) {
            e <- cmdscale(d, k = 2, eig = TRUE)$eig
            100 * e[1] / sum(e[e > 0])
        }
        cat(round(share(common_logfc_distance(m, 200)), 1),
            round(share(leading_logfc_distance(m, 200)), 1))
    """)
    common, leading = (float(x) for x in out.split())
    assert common > 10, f"common distance put {common}% on dim 1"
    assert common > 2 * leading, f"common {common}%, leading {leading}%"


def test_identical_columns_are_at_distance_zero():
    out = run_r("""
        m2 <- cbind(m, s1copy = m[, "s1"])
        d <- as.matrix(common_logfc_distance(m2, 200))
        cat(d["s1", "s1copy"] < 1e-8)
    """)
    assert out == "TRUE", out


def test_mds_shares_are_finite():
    out = run_r("""
        suppressPackageStartupMessages(library(tibble))
        p <- mds_points(common_logfc_distance(m, 200))
        cat(nrow(p), is.finite(p$share1[1]), is.finite(p$share2[1]))
    """)
    assert out == "50 TRUE TRUE", out


def test_distance_breaks_cover_every_pair():
    """Evenly spaced up to the 99th percentile, with the top break at the maximum.

    A break vector that stops below the largest distance leaves those cells
    outside the scale, and pheatmap draws them blank.
    """
    out = run_r("""
        d <- as.matrix(common_logfc_distance(m, 200))
        b <- distance_breaks(d, 50)
        off <- d[upper.tri(d)]
        steps <- diff(b[-length(b)])
        cat(length(b) > 2, !is.unsorted(b), !any(duplicated(b)),
            b[1] <= min(off), b[length(b)] >= max(off),
            max(steps) - min(steps) < 1e-9)
    """)
    assert out == "TRUE TRUE TRUE TRUE TRUE TRUE", out


def test_distance_legend_is_evenly_spaced():
    out = run_r("""
        d <- as.matrix(common_logfc_distance(m, 200))
        ticks <- distance_legend(d)
        steps <- diff(unname(ticks))
        cat(length(ticks) == 5, max(steps) - min(steps) < 1e-9)
    """)
    assert out == "TRUE TRUE", out
