"""The sbatch entry points must plan before they are submitted.

A target that names a path rather than a rule matches nothing once
config.euler.yaml moves results/ to scratch, and the failure only shows up
inside the batch job. Job 11412194 died that way.
"""

import importlib.util
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = sorted((ROOT / "slurm").glob("*.sh"))

# make euler-dry loads the Euler profile, which names the slurm executor, so
# those tests need the plugin. The arms test below plans without the profile and
# needs nothing.
HAS_SLURM_PLUGIN = importlib.util.find_spec(
    "snakemake_executor_plugin_slurm") is not None


def script_settings(path):
    """The make variables a script passes, read out of the script itself."""
    text = path.read_text()
    targets = re.search(r'^TARGETS="([^"]*)"', text, re.M)
    args = re.search(r"^args=\(([^)]*)\)", text, re.M)
    if not args:
        return None
    settings = []
    for token in args.group(1).split():
        token = token.strip('"')
        if token.startswith("TARGETS="):
            continue
        if "=" in token and not token.startswith("$"):
            settings.append(token)
    if targets:
        settings.append(f"TARGETS={targets.group(1)}")
    return settings


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_the_script_is_valid_bash(script):
    assert subprocess.run(["bash", "-n", str(script)]).returncode == 0


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_the_targets_are_rule_names_not_paths(script):
    """config.euler.yaml moves results/ elsewhere, so a path target is unbuildable."""
    settings = script_settings(script)
    if settings is None:
        pytest.skip(f"{script.name} passes no make variables")
    for setting in settings:
        if not setting.startswith("TARGETS="):
            continue
        for target in setting[len("TARGETS="):].split():
            assert "/" not in target, (
                f"{script.name} asks for '{target}'. Name the rule instead; "
                "results/ is not where the Euler config puts it.")


@pytest.mark.skipif(not HAS_SLURM_PLUGIN, reason="slurm executor plugin absent")
@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_the_plan_builds(script, tmp_path):
    """Snakemake must be able to build the DAG the script asks for.

    Against the Euler config, whose paths do not exist here; only the graph is
    checked, not what is out of date. EULER_PREFIX is redirected because
    --conda-prefix is created eagerly.
    """
    settings = script_settings(script)
    if settings is None:
        pytest.skip(f"{script.name} passes no make variables")

    result = subprocess.run(
        ["make", "euler-dry", f"EULER_PREFIX={tmp_path}", *settings],
        cwd=ROOT, capture_output=True, text=True, timeout=900)
    assert result.returncode == 0, (
        f"{script.name}: the plan does not build\n"
        + (result.stdout + result.stderr)[-2500:])


def dummy_single_cell(tmp_path):
    """Stand-ins for the screen outputs, which exist only on the cluster."""
    directory = tmp_path / "sc"
    directory.mkdir()
    for name in ("usage", "top_genes", "assignments", "pegrna"):
        (directory / f"{name}.tsv").write_text("")
    return "\n".join([
        "single_cell:",
        "  enabled: true",
        f"  cnmf_usage: {directory / 'usage.tsv'}",
        f"  cnmf_top_genes: {directory / 'top_genes.tsv'}",
        f"  guide_assignments: {directory / 'assignments.tsv'}",
        f"  pegrna_names: {directory / 'pegrna.tsv'}",
        "  h5ad: ''",
    ]) + "\n"


def test_the_optional_arms_plan_and_format_their_commands(tmp_path):
    """The single cell arm is off by default, so nothing else plans its rules.

    Its shell commands are therefore never formatted, and a params name that no
    longer exists surfaces only on the cluster. That happened on 2026-08-25.
    -p formats every command the way the Euler profile does, and no executor is
    involved because a dry run submits nothing.
    """
    overlay = tmp_path / "overlay.yaml"
    overlay.write_text(dummy_single_cell(tmp_path))

    # Forced, because a working tree that has already fetched the metadata
    # plans neither rule and the commands are then never formatted, which is
    # the whole point of the check.
    result = subprocess.run(
        ["snakemake", "-n", "-p", "-s", "workflow/Snakefile",
         "--configfile", "config/config.yaml", "--configfile", str(overlay),
         "--forcerun", "fetch_umbrella_metadata", "cnmf_program_report",
         "--", "single_cell_all"],
        cwd=ROOT, capture_output=True, text=True, timeout=900)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output[-2500:]
    # The formatted command, not just the rule name in the job table.
    assert "fetch_pinned_files.py" in output, output[-2000:]
    assert "cnmf_program_report" in output, output[-2000:]


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_no_guard_pipes_into_grep_q(script):
    """Under pipefail, a match in a piped grep -q returns 141, not 0.

    grep -q exits at the first match and the writer is then killed by SIGPIPE,
    so the guards of 08 rejected exactly the plans they were meant to accept.
    Job 13370671 died that way. A herestring has no pipeline to fail.
    """
    piped = [line.strip() for line in script.read_text().splitlines()
             if re.search(r"\|\s*grep\s+-[a-zA-Z]*q", line)]
    assert not piped, (
        f"{script.name} pipes into grep -q: " + "; ".join(piped))


@pytest.mark.parametrize("script", SCRIPTS, ids=lambda p: p.name)
def test_conda_is_not_activated_through_bin_activate(script):
    """A sourced bin/activate reads the script's arguments as an environment.

    `sbatch 08_reports_incremental.sh TARGETS=...` passed its first argument
    to conda as an environment name. Job 15542975 died that way.
    profile.d/conda.sh takes no arguments.
    """
    sourced = [line.strip() for line in script.read_text().splitlines()
               if re.match(r"\s*(source|\.)\s+\S*bin/activate", line)]
    assert not sourced, (
        f"{script.name} sources bin/activate: " + "; ".join(sourced))
