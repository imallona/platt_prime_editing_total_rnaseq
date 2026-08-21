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
