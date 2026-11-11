"""A path an Rmd declares as its default is the path its rule passes.

The defaults are only used when a report is rendered by hand, so a stale one
never fails a run. It sends the reader to a file the workflow does not write,
and the numbers come out of whatever is at that path. `cryptic/acceptor_sites`
moved under a stringency directory in ADR 0019 and both defaults naming it were
left behind, which is how this test came about.

test_report_params checks that every param passed is declared. This checks the
declared value, which needs the paths resolved, so snakemake formats the
commands rather than the expressions being read out of the rules.
"""

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RENDER = "rmarkdown::render("
RMD = re.compile(r"input = normalizePath\('([^']+\.Rmd)'\)")
SETTING = re.compile(r"^\s+(\w+) = '([^']*)',?\s*$", re.M)

# Their values come from the run, not from a path, so a placeholder default is
# what these are for.
DYNAMIC = {"commit", "report_commits", "excluded", "collections", "screen_sources",
           "dispersion_from", "stringency", "metadata_source", "dge_tables"}

# umbrella_file() puts the pinned commit in the path, so no fixed default can
# match one. Repinning moves them and this test would report the move as a
# fault every time.
COMMIT_PINNED = {"fitness", "mixscape", "amplicons"}

# Screen tables named in config.euler.yaml, outside the repository; the overlay
# points them at a temporary directory, so no fixed default can match either.
SCREEN_CONFIG_PATHS = {"screen_de_padj", "pertperm_stats"}


def single_cell_overlay(tmp_path):
    """The arm is off by default, so its report is otherwise never formatted."""
    directory = tmp_path / "sc"
    directory.mkdir()
    # The two screen DE tables as well: gene_concordance_report is forced
    # below, and on a tree with no results the plan reaches gene_concordance,
    # whose inputs are empty strings without them.
    for name in ("usage", "top_genes", "assignments", "pegrna", "lfc", "padj"):
        (directory / f"{name}.tsv").write_text("")
    overlay = tmp_path / "overlay.yaml"
    overlay.write_text("\n".join([
        "single_cell:",
        "  enabled: true",
        f"  cnmf_usage: {directory / 'usage.tsv'}",
        f"  cnmf_top_genes: {directory / 'top_genes.tsv'}",
        f"  guide_assignments: {directory / 'assignments.tsv'}",
        f"  pegrna_names: {directory / 'pegrna.tsv'}",
        f"  screen_de_lfc: {directory / 'lfc.tsv'}",
        f"  screen_de_padj: {directory / 'padj.tsv'}",
        "  h5ad: ''",
    ]) + "\n")
    return overlay


def render_calls(text):
    """Rmd path and its formatted params, one per rmarkdown::render command."""
    for chunk in text.split(RENDER)[1:]:
        end = chunk.find('))"')
        call = chunk if end == -1 else chunk[:end]
        rmd = RMD.search(call)
        if rmd:
            yield rmd.group(1), dict(SETTING.findall(call))


def declared_defaults(rmd):
    """The quoted defaults of one Rmd's YAML params block."""
    out = {}
    inside = False
    for line in (ROOT / rmd).read_text().splitlines():
        if line.startswith("params:"):
            inside = True
            continue
        if inside:
            if not line.startswith("  "):
                break
            match = re.match(r'  (\w+):\s*"([^"]*)"', line)
            if match:
                out[match.group(1)] = match.group(2)
    return out


@pytest.fixture(scope="module")
def formatted(tmp_path_factory):
    """Every report command, with its inputs resolved to real paths."""
    tmp_path = tmp_path_factory.mktemp("defaults")
    result = subprocess.run(
        ["snakemake", "-n", "-p", "-s", "workflow/Snakefile",
         "--configfile", "config/config.yaml",
         "--configfile", str(single_cell_overlay(tmp_path)),
         # sf3b1_mutant_structures_report renders on a laptop from the PDB
        # files alone, so its output is often already up to date locally and
        # would otherwise be planned on a clean tree only.
        "--forcerun", "cnmf_program_report", "gene_concordance_report",
        "sf3b1_mutant_structures_report",
         "--", "all", "literature_all", "single_cell_all"],
        cwd=ROOT, capture_output=True, text=True, timeout=1800)
    assert result.returncode == 0, (result.stdout + result.stderr)[-2500:]
    # One Rmd is rendered once per MOFA fit, so each Rmd has a list of calls.
    calls = {}
    for rmd, passed in render_calls(result.stdout):
        calls.setdefault(rmd, []).append(passed)
    return calls


def test_the_reports_are_all_reached(formatted):
    """A report missing from the plan would pass every check below vacuously."""
    expected = {path.name for path in (ROOT / "workflow" / "report").glob("*.Rmd")}
    seen = {Path(rmd).name for rmd in formatted}
    assert expected - seen == set(), f"never formatted: {sorted(expected - seen)}"


def test_a_default_path_is_the_path_the_rule_passes(formatted):
    wrong = []
    for rmd, calls in formatted.items():
        defaults = declared_defaults(rmd)
        for name in calls[0]:
            values = {passed[name] for passed in calls}
            if name in DYNAMIC or name in COMMIT_PINNED or name in SCREEN_CONFIG_PATHS:
                continue
            if name not in defaults:
                continue
            if "/" not in defaults[name] and not any("/" in value for value in values):
                continue
            if defaults[name] not in values:
                wrong.append(f"{rmd} {name}: declares {defaults[name]!r}, "
                             f"gets {sorted(values)!r}")
    assert not wrong, "\n".join(wrong)
