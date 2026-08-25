"""Every {params.x} in a shell block has a matching entry in that rule's params.

Snakemake resolves those names when it formats the command, which a dry run only
does with --printshellcmds. The Euler profile sets it and a plain local dry run
does not, so a rule whose params were renamed without its shell block can pass
here and fail on the cluster. That happened on 2026-08-25 to
fetch_umbrella_metadata and cost a submitted job.

The same check covers input, output and wildcards.
"""

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RULES = sorted((ROOT / "workflow" / "rules").glob("*.smk"))

RULE_START = re.compile(r"^(?:rule|checkpoint)\s+(\w+)\s*:", re.M)
SECTION = re.compile(r"^    (\w+):\s*$", re.M)
# A keyword entry of a section: eight spaces, a name, then '='.
ENTRY = re.compile(r"^        (\w+)\s*=", re.M)
PLACEHOLDER = re.compile(r"\{(params|input|output|wildcards)\.(\w+)")


def rule_blocks(text):
    """Rule name to its source, from one rule header to the next."""
    starts = [(match.start(), match.group(1)) for match in RULE_START.finditer(text)]
    for index, (position, name) in enumerate(starts):
        end = starts[index + 1][0] if index + 1 < len(starts) else len(text)
        yield name, text[position:end]


def sections(block):
    """Section name to its body, for the directives of one rule."""
    found = [(match.start(), match.group(1)) for match in SECTION.finditer(block)]
    out = {}
    for index, (position, name) in enumerate(found):
        end = found[index + 1][0] if index + 1 < len(found) else len(block)
        out[name] = block[position:end]
    return out


# A section built from unpack() or ** has keys only at run time, so its
# placeholders cannot be checked against the source.
DYNAMIC = ("unpack(", "**")


def declared(block, name):
    """The keyword names a section defines, or None when they are dynamic."""
    body = sections(block).get(name, "")
    if any(marker in body for marker in DYNAMIC):
        return None
    return set(ENTRY.findall(body))


def referenced(block):
    """The {section.name} placeholders the shell and run bodies use."""
    body = sections(block).get("shell", "") + sections(block).get("run", "")
    return set(PLACEHOLDER.findall(body))


@pytest.mark.parametrize("path", RULES, ids=lambda p: p.name)
def test_every_placeholder_is_declared(path):
    text = path.read_text()
    problems = []
    for name, block in rule_blocks(text):
        available = {section: declared(block, section)
                     for section in ("params", "input", "output", "wildcards")}
        for section, key in sorted(referenced(block)):
            names = available[section]
            # Dynamic sections, and wildcards, which come from the output paths.
            if names is None or section == "wildcards":
                continue
            if key not in names:
                problems.append(f"{name}: {{{section}.{key}}} is not in {section}")
    assert not problems, path.name + "\n" + "\n".join(problems)


def test_the_check_finds_a_renamed_param():
    """The failure this guards against, as a fixture."""
    block = '''rule broken:
    output:
        table="out.tsv",
    params:
        renamed=lambda w: 1,
    shell:
        """
        script.py --file "{params.old_name}"
        """
'''
    name, body = next(rule_blocks(block))
    assert name == "broken"
    assert declared(body, "params") == {"renamed"}
    assert ("params", "old_name") in referenced(body)


def test_a_dynamic_section_is_not_flagged():
    """unpack() supplies its keys at run time, as star_pass1 does."""
    block = '''rule dynamic:
    input:
        unpack(some_function),
        index="i",
    shell:
        """
        script.py {input.r1_list}
        """
'''
    _, body = next(rule_blocks(block))
    assert declared(body, "input") is None


def test_the_check_accepts_a_matching_rule():
    block = '''rule fine:
    params:
        files=lambda w: "x",
    shell:
        """
        script.py {params.files}
        """
'''
    _, body = next(rule_blocks(block))
    assert ("params", "files") in referenced(body)
    assert "files" in declared(body, "params")
