"""Every rmarkdown::render call is given an output directory that already exists.

normalizePath returns its argument unchanged when the path does not resolve, so a
path to a report that has not been rendered yet stays relative, and rmarkdown 2.29
then reads it against the Rmd's own directory. Snakemake creates the parent
directory of an output before the job runs, so normalizePath(dirname(...))
resolves and basename carries the file name.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RULES = sorted((ROOT / "workflow" / "rules").glob("*.smk"))

# From the call to the end of the shell block that holds it.
RENDER = re.compile(r'rmarkdown::render\((.*?)"""', re.S)


def render_calls():
    for path in RULES:
        for match in RENDER.finditer(path.read_text()):
            yield path.name, match.group(1)


CALLS = list(render_calls())


def test_some_calls_are_found():
    assert CALLS


@pytest.mark.parametrize("name,call", CALLS, ids=[f"{n}:{i}" for i, (n, _) in enumerate(CALLS)])
def test_output_path_is_absolute(name, call):
    assert "output_file = basename(" in call
    assert "output_dir = normalizePath(dirname(" in call
    assert "mustWork = FALSE" not in call
