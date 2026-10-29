"""Text sizes of the assembled manuscript figures.

Titles, strips and panel tags are 7 pt and every other text 6 pt. Text geoms
take their size in mm, so a bare number there is a size nobody checked, and a
text geom without the family falls back to the device's own font.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
REPORT = ROOT / "workflow" / "report"
RSCRIPT = os.environ.get("RSCRIPT") or shutil.which("Rscript")
PACKAGES = ["ggplot2", "dplyr", "tidyr", "readr", "patchwork", "svglite", "systemfonts"]
SOURCES = ["theme.R", "outliers.R", "figures.R"]

# segment.size and label.size are line widths, not text sizes.
BARE_SIZE = re.compile(r"(?<![\w.])size\s*=\s*[0-9.]")
TEXT_CALLS = re.compile(r"(geom_text|geom_label|geom_text_repel|geom_label_repel|"
                        r"annotate\(\s*\"text\")\s*\(?")


def r_available():
    if RSCRIPT is None:
        return False
    check = "quit(status = !all(sapply(c(%s), requireNamespace, quietly = TRUE)))" % \
        ", ".join(f'"{p}"' for p in PACKAGES)
    return subprocess.run([RSCRIPT, "-e", check], capture_output=True).returncode == 0


needs_r = pytest.mark.skipif(not r_available(), reason="needs Rscript with ggplot2")


def run_r(code):
    prelude = "suppressMessages({library(ggplot2); library(dplyr); library(tidyr); " \
              "library(readr); library(patchwork)});"
    prelude += "".join(f'source("{REPORT / name}");' for name in SOURCES)
    result = subprocess.run([RSCRIPT, "-e", prelude + code], capture_output=True,
                            text=True, cwd=ROOT)
    assert result.returncode == 0, result.stderr
    return result.stdout


@needs_r
def test_theme_text_is_six_or_seven_points():
    elements = ["text", "axis.text", "axis.text.x", "axis.text.y", "axis.title",
                "axis.title.x", "axis.title.y", "legend.text", "legend.title",
                "strip.text", "strip.text.x", "strip.text.y", "strip.text.y.left",
                "plot.title", "plot.subtitle", "plot.caption", "plot.tag"]
    code = ("th <- print_theme + print_tags;"
            "for (e in c(%s)) cat(e, calc_element(e, th)$size, '\\n')" %
            ", ".join(f'"{e}"' for e in elements))
    sizes = dict(line.split() for line in run_r(code).splitlines())
    sizes = {name: float(value) for name, value in sizes.items()}
    assert set(sizes.values()) <= {6.0, 7.0}, sizes
    for major in ("axis.title", "strip.text", "plot.title", "plot.tag", "legend.title"):
        assert sizes[major] == 7, major
    for minor in ("axis.text", "legend.text"):
        assert sizes[minor] == 6, minor


@needs_r
def test_label_constants_are_six_and_seven_points_in_mm():
    out = run_r("cat(minor_mm * .pt, major_mm * .pt, minor_mm, major_mm)").split()
    minor_pt, major_pt, minor, major = map(float, out)
    assert minor_pt == pytest.approx(6)
    assert major_pt == pytest.approx(7)
    # ggplot takes 72.27 points to the inch.
    assert minor == pytest.approx(6 * 25.4 / 72.27)
    assert major == pytest.approx(7 * 25.4 / 72.27)


def text_calls(text):
    """Each text geom call, from its name to the matching parenthesis."""
    calls = []
    for match in TEXT_CALLS.finditer(text):
        start = text.index("(", match.start())
        depth = 0
        for index in range(start, len(text)):
            depth += {"(": 1, ")": -1}.get(text[index], 0)
            if depth == 0:
                calls.append(text[match.start():index + 1])
                break
    return calls


@pytest.mark.parametrize("name", ["figures.R", "outliers.R", "figure4_panels.R"])
def test_no_text_geom_takes_a_bare_size(name):
    calls = text_calls((REPORT / name).read_text())
    assert calls, f"no text geoms found in {name}"
    bare = [call for call in calls if BARE_SIZE.search(call)]
    assert not bare, bare


@pytest.mark.parametrize("name", ["figures.R", "outliers.R", "figure4_panels.R"])
def test_every_text_geom_passes_the_family(name):
    missing = [call for call in text_calls((REPORT / name).read_text())
               if "family" not in call]
    assert not missing, missing


def test_the_scanner_catches_a_bare_size_and_skips_line_widths():
    calls = text_calls('p + geom_text(aes(label = x), size = 1.9, family = font) + '
                       'geom_label(aes(label = y), size = minor_mm, label.size = 0, '
                       'family = font)')
    assert len(calls) == 2
    assert BARE_SIZE.search(calls[0])
    assert not BARE_SIZE.search(calls[1])


@needs_r
def test_the_font_falls_through_to_an_installed_family():
    out = run_r('installed <- systemfonts::system_fonts()$family[1];'
                'cat(resolve_font(c("No Such Family", installed)) == installed)')
    assert out.strip() == "TRUE"


@needs_r
def test_no_installed_candidate_warns_and_keeps_the_first():
    out = run_r('chosen <- withCallingHandlers(resolve_font("No Such Family"),'
                ' warning = function(w) { cat("warned;"); invokeRestart("muffleWarning") });'
                'cat(chosen)')
    assert out.strip() == "warned;No Such Family"


def test_the_report_env_ships_liberation_sans():
    env = (ROOT / "workflow" / "envs" / "qc-report.yaml").read_text()
    deploy = (ROOT / "workflow" / "envs" / "qc-report.post-deploy.sh").read_text()
    assert "r-fontliberation" in env
    assert "LiberationSans" in deploy and "$CONDA_PREFIX/fonts" in deploy


@needs_r
def test_svg_text_names_helvetica(tmp_path):
    code = (f'p <- ggplot() + annotate("text", x = 1, y = 1, label = "a", '
            f'size = minor_mm, family = font) + print_theme;'
            f'save_figure(p, "probe", "{tmp_path}", 1, 1)')
    run_r(code)
    svg = (tmp_path / "probe.svg").read_text()
    families = set(re.findall(r'font-family: "?([^";]+)"?;', svg))
    assert families == {"Helvetica"}, families


SCALED_SIZE = re.compile(r"(minor|major)_mm\s*\*")


@pytest.mark.parametrize("name", ["figures.R", "figure4_panels.R", "heat_severity_panels.R",
                                  "mofa_panels.R"])
def test_no_text_is_scaled_below_the_print_sizes(name):
    """Every text is minor_mm or major_mm; a fraction of it is a third size."""
    text = (REPORT / name).read_text()
    assert not SCALED_SIZE.search(text), f"{name} scales a text size"
