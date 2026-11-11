"""Every param an rmarkdown::render call passes is declared in that Rmd's YAML.

knitr stops with `render params not declared in YAML` on a param it was not
told about, and only when the job runs. test_rule_placeholders covers the other
direction, that {input.x} names an input.

The sbatch scripts that render a report outside snakemake are held to more than
that: a param they omit takes the Rmd's default, which is a path from someone's
laptop, so their set has to match exactly.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RULES = sorted((ROOT / "workflow" / "rules").glob("*.smk"))

RULE_START = re.compile(r"^(?:rule|checkpoint)\s+(\w+)\s*:", re.M)
RENDER = re.compile(r'rmarkdown::render\((.*?)"""', re.S)
RMD_PLACEHOLDER = re.compile(r"input\s*=\s*normalizePath\('\{input\.(\w+)\}'\)")
# From `params = list(` to the end of the render call.
PARAMS = re.compile(r"params\s*=\s*list\((.*)", re.S)
PASSED = re.compile(r"(\w+)\s*=")


def rule_blocks(text):
    starts = [(match.start(), match.group(1)) for match in RULE_START.finditer(text)]
    for index, (position, name) in enumerate(starts):
        end = starts[index + 1][0] if index + 1 < len(starts) else len(text)
        yield name, text[position:end]


# A shell given as the name of a module level string, shared by several rules.
NAMED_SHELL = re.compile(r"^    shell:\n\s+([A-Z_]+)\s*$", re.M)


def shell_text(block, text):
    """The rule block with its named shell, if any, spelled out."""
    name = NAMED_SHELL.search(block)
    if not name:
        return block
    value = re.search(r'^%s = (""".*?""")' % name.group(1), text, re.M | re.S)
    assert value, f"shell {name.group(1)} is not a module level string"
    return block + value.group(1)


def render_calls():
    """Rule name, the Rmd it renders, and its render call."""
    for path in RULES:
        text = path.read_text()
        for rule, block in rule_blocks(text):
            block = shell_text(block, text)
            for match in RENDER.finditer(block):
                call = match.group(1)
                key = RMD_PLACEHOLDER.search(call)
                if not key:
                    continue
                rmd = re.search(r'^        %s\s*=\s*"([^"]+)"' % key.group(1),
                                block, re.M)
                assert rmd, f"{rule}: input.{key.group(1)} is not a literal path"
                yield rule, rmd.group(1), call


CALLS = list(render_calls())


def declared_params(rmd_path):
    """The keys of the YAML params block of one Rmd."""
    out = set()
    inside = False
    for line in (ROOT / rmd_path).read_text().splitlines():
        if line.startswith("params:"):
            inside = True
            continue
        if inside:
            if not line.startswith("  "):
                break
            key = re.match(r"  (\w+):", line)
            if key:
                out.add(key.group(1))
    return out


def passed_params(call):
    body = PARAMS.search(call)
    return set(PASSED.findall(body.group(1))) if body else set()


@pytest.mark.parametrize("rule,rmd,call", CALLS, ids=[c[0] for c in CALLS])
def test_passed_params_are_declared(rule, rmd, call):
    undeclared = sorted(passed_params(call) - declared_params(rmd))
    assert not undeclared, f"{rule} passes {undeclared} to {rmd}, not in its YAML"


def test_every_report_rule_was_parsed():
    expected = 0
    for path in RULES:
        text = path.read_text()
        for _, block in rule_blocks(text):
            expected += shell_text(block, text).count("rmarkdown::render(")
    assert len(CALLS) == expected


def script_render_calls():
    """Rmd path and params of every render an sbatch script runs itself."""
    for path in sorted((ROOT / "slurm").glob("*.sh")):
        text = path.read_text()
        for chunk in text.split("rmarkdown::render(")[1:]:
            end = chunk.find('))"')
            call = chunk if end == -1 else chunk[:end]
            rmd = re.search(r"input = normalizePath\('([^']+\.Rmd)'\)", call)
            if rmd:
                yield path.name, rmd.group(1), call


SCRIPT_CALLS = list(script_render_calls())


@pytest.mark.parametrize("script,rmd,call", SCRIPT_CALLS,
                         ids=[c[0] for c in SCRIPT_CALLS])
def test_a_script_render_passes_every_param(script, rmd, call):
    """An omitted param silently takes the Rmd default, which is a local path."""
    passed = set(re.findall(r"^\s+(\w+) = ", call, re.M)) - {
        "input", "output_file", "output_dir", "knit_root_dir", "params"}
    declared = declared_params(rmd)
    assert passed == declared, (
        f"{script} renders {rmd} with {sorted(passed ^ declared)} out of step")
