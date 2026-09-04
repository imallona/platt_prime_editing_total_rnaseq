"""Outputs land on the filesystem the config names for them.

Two silent faults. A subtree misspelled in `durable_paths` matches nothing
and every file it meant to keep goes to scratch. And a rule that builds a path
from a parent directory constant could route a durable child to the parent's
root. Both are caught by formatting the whole plan and reading where each
output resolved.
"""

import re
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]

OUTPUT = re.compile(r"^\s+output: (.+)$", re.M)
JOB = re.compile(r"^rule (\w+):\n(.*?)(?=^\[|\Z)", re.M | re.S)
FIELD = "^\\s+{}: (.+)$"
EULER = yaml.safe_load((ROOT / "config" / "config.euler.yaml").read_text())
DURABLE_PATHS = EULER["paths"]["durable_paths"]


def under(path, subtree):
    return path == subtree or path.startswith(subtree + "/")


@pytest.fixture(scope="module")
def planned_outputs(tmp_path_factory):
    """Every output path of every target, with a separate durable root.

    The single cell arm is off by default and is the only producer of one
    subtree, so it is switched on with empty stand-in inputs, the way
    test_report_defaults does it.
    """
    durable = tmp_path_factory.mktemp("durable")
    stand_in = tmp_path_factory.mktemp("sc")
    for name in ("usage", "top_genes", "assignments", "pegrna", "lfc", "padj"):
        (stand_in / f"{name}.tsv").write_text("")
    overlay = tmp_path_factory.mktemp("cfg") / "overlay.yaml"
    overlay.write_text(yaml.safe_dump({
        "paths": {"durable": str(durable), "durable_paths": DURABLE_PATHS},
        "single_cell": {
            "enabled": True,
            "cnmf_usage": str(stand_in / "usage.tsv"),
            "cnmf_top_genes": str(stand_in / "top_genes.tsv"),
            "guide_assignments": str(stand_in / "assignments.tsv"),
            "pegrna_names": str(stand_in / "pegrna.tsv"),
            "screen_de_lfc": str(stand_in / "lfc.tsv"),
            "screen_de_padj": str(stand_in / "padj.tsv"),
            "h5ad": ""}}))
    result = subprocess.run(
        ["snakemake", "-n", "-p", "-s", "workflow/Snakefile",
         "--configfile", "config/config.yaml",
         "--configfile", str(overlay),
         "--", "all", "literature_all", "single_cell_all"],
        capture_output=True, text=True, cwd=ROOT, timeout=900)
    assert result.returncode == 0, result.stderr[-3000:]
    outputs = set()
    for line in OUTPUT.findall(result.stdout):
        outputs.update(part.strip() for part in line.split(","))
    return str(durable), outputs, result.stdout


def test_the_plan_has_outputs(planned_outputs):
    _, outputs, _ = planned_outputs
    assert len(outputs) > 50


def test_durable_outputs_go_to_the_durable_root(planned_outputs):
    durable, outputs, _ = planned_outputs
    misrouted = [o for o in outputs if o.startswith("results/")
                 and any(under(o[len("results/"):], s) for s in DURABLE_PATHS)]
    assert not misrouted, misrouted[:10]


def test_scratch_outputs_stay_on_scratch(planned_outputs):
    durable, outputs, _ = planned_outputs
    misrouted = [o for o in outputs if o.startswith(durable)
                 and not any(under(o[len(durable) + 1:], s) for s in DURABLE_PATHS)]
    assert not misrouted, misrouted[:10]


def test_every_configured_subtree_is_produced(planned_outputs):
    """A misspelled subtree matches nothing and silently keeps nothing."""
    durable, outputs, _ = planned_outputs
    relative = [o[len(durable) + 1:] for o in outputs if o.startswith(durable)]
    unmatched = [s for s in DURABLE_PATHS if not any(under(r, s) for r in relative)]
    assert not unmatched, unmatched


def test_a_sibling_with_the_same_prefix_is_not_claimed(planned_outputs):
    """`splicing/rmats` must not take `splicing/rmats_something`."""
    durable, outputs, _ = planned_outputs
    for output in outputs:
        if output.startswith(durable):
            rest = output[len(durable) + 1:]
            assert any(under(rest, s) for s in DURABLE_PATHS), output


def test_the_laptop_config_is_one_tree():
    paths = yaml.safe_load((ROOT / "config" / "config.yaml").read_text())["paths"]
    assert not paths["durable"]
    assert paths["durable_paths"] == []


def test_logs_are_off_scratch_on_the_cluster():
    assert "/cluster/scratch" not in EULER["paths"]["logs"]
    assert EULER["paths"]["durable"] != EULER["paths"]["results"]


def jobs(plan):
    """Rule name, inputs and outputs of every job in a -n -p plan."""
    for name, body in JOB.findall(plan):
        fields = {}
        for field in ("input", "output"):
            match = re.search(FIELD.format(field), body, re.M)
            fields[field] = [p.strip() for p in match.group(1).split(",")] \
                if match else []
        yield name, fields["input"], fields["output"]


def test_a_report_reads_durable_inputs_only(planned_outputs):
    """The property the split exists for: a report is rebuildable after the purge.

    Anything under results/ here is scratch, since the durable root is the
    separate directory. config/ and resources/ are not outputs and are not
    judged here.
    """
    _, _, plan = planned_outputs
    offenders = {}
    for name, inputs, outputs in jobs(plan):
        if not any(o.startswith(("results/reports/", )) or "/reports/" in o
                   for o in outputs):
            continue
        scratch = sorted(i for i in inputs if i.startswith("results/"))
        if scratch:
            offenders[name] = scratch[:5]
    assert not offenders, offenders
