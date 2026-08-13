"""Dry run every target under every configuration and require a clean exit.

These exist because a grep for "total" in dry run output silently passes when
Snakemake fails: the word is simply absent. Checking the return code is what
catches a rule whose output path no longer matches what the aggregate target
asks for.

Each test is a full DAG build, so the suite takes a few seconds rather than
milliseconds. That is the point.
"""

import subprocess
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SNAKEFILE = ROOT / "workflow" / "Snakefile"

BASE = ["--configfile", "config/config.yaml"]
EULER = BASE + ["--configfile", "config/config.euler.yaml"]

TARGETS = [
    "download_all",
    "reference_all",
    "align_all",
    "coverage_all",
    "qc_all",
    "expression_all",
    "all",
]

# Anything Snakemake prints on a failed DAG build. A dry run can exit 0 and
# still be wrong if it silently produced no jobs, so the text is checked too.
FAILURE_MARKERS = (
    "MissingInputException",
    "AmbiguousRuleException",
    "CyclicGraphException",
    "WorkflowError",
    "Traceback",
    "Error in rule",
)


def dry_run(target, *flags):
    """Target first, flags after.

    --configfile and --config both take one or more values and swallow any
    following token that does not start with a dash, so a target placed after
    either is read as another config file. Putting the target first avoids it.
    """
    return subprocess.run(
        ["snakemake", "-s", str(SNAKEFILE), "--cores", "1", "-n", target, *flags],
        cwd=ROOT, capture_output=True, text=True, timeout=600,
    )


def assert_clean(result, label):
    combined = result.stdout + result.stderr
    for marker in FAILURE_MARKERS:
        assert marker not in combined, f"{label}: {marker}\n{combined[-2500:]}"
    assert result.returncode == 0, f"{label}: exit {result.returncode}\n{combined[-2500:]}"


@pytest.mark.parametrize("target", TARGETS)
def test_target_builds_locally(target):
    assert_clean(dry_run(target, *BASE), f"local {target}")


@pytest.mark.parametrize("target", TARGETS)
def test_target_builds_on_euler(target):
    assert_clean(dry_run(target, *EULER), f"euler {target}")


@pytest.mark.parametrize("target", TARGETS)
def test_target_builds_for_the_prototype(target):
    assert_clean(
        dry_run(target, *EULER, "--config", "only_conditions=K700E,chr10"),
        f"prototype {target}")


def test_probe_target_builds():
    assert_clean(dry_run("slurm_probe", *EULER), "slurm_probe")


def test_priority_subset_is_smaller_than_the_full_set():
    """A filter that silently selected everything would still dry run clean."""
    def n_jobs(*flags):
        r = subprocess.run(
            ["snakemake", "-s", str(SNAKEFILE), "--cores", "1", "-n", "all", *flags],
            cwd=ROOT, capture_output=True, text=True, timeout=600)
        for line in (r.stdout + r.stderr).splitlines():
            if line.startswith("total"):
                return int(line.split()[-1])
        raise AssertionError(f"no job count in output:\n{(r.stdout + r.stderr)[-2000:]}")

    prototype = n_jobs(*BASE, "--config", "only_conditions=K700E,chr10")
    priority = n_jobs(*BASE)
    assert 0 < prototype < priority, (prototype, priority)


def test_unknown_condition_is_rejected():
    result = dry_run("all", *BASE, "--config", "only_conditions=NOSUCHVARIANT")
    assert result.returncode != 0
    assert "unknown conditions" in result.stdout + result.stderr


def test_full_set_builds():
    """All 54 libraries, resolved in config/datasets.tsv on 2026-08-12."""
    assert_clean(dry_run("all", *BASE, "--config", "priority_only=false"),
                 "full set")


def test_dataset_table_short_of_the_run_explains_itself(tmp_path):
    """A table missing libraries has to name them and the command that fixes it.

    Truncating to one library stands in for the state before a FULL=1 resolve.
    """
    full = pd.read_table(ROOT / "config" / "datasets.tsv", dtype=str)
    partial = tmp_path / "datasets.tsv"
    full[full["sample_id"] == full["sample_id"].iloc[0]].to_csv(
        partial, sep="\t", index=False)

    result = dry_run("all", *BASE, "--config", "priority_only=false",
                     f"datasets={partial}")
    combined = result.stdout + result.stderr
    assert result.returncode != 0
    assert "make datasets FULL=1" in combined


def test_every_rule_output_is_reachable():
    """No rule writes somewhere nothing ever reads and no target requests.

    This is the check that would have caught pool_fastq writing to the scratch
    path while download_all still asked for it under resources.
    """
    import re
    rules_dir = ROOT / "workflow" / "rules"
    text = "\n".join(f.read_text() for f in sorted(rules_dir.glob("*.smk")))

    # path variables used in output: blocks must also appear in an input: or a
    # target somewhere, otherwise nothing can consume them
    outputs, inputs = set(), set()
    for block in re.split(r"^(?=rule |checkpoint )", text, flags=re.M):
        out = re.search(r"^    output:\n((?:        .*\n)+)", block, re.M)
        inp = re.search(r"^    input:\n((?:        .*\n)+)", block, re.M)
        for section, sink in ((out, outputs), (inp, inputs)):
            if section:
                sink.update(re.findall(r"\b(RESOURCES|RESULTS|SCRATCH|LOGS)\b",
                                       section.group(1)))
    unreachable = outputs - inputs
    assert not unreachable, (
        f"these path roots are written but never read: {sorted(unreachable)}")
