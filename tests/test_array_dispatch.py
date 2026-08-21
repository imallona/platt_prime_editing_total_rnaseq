"""The guard that keeps array submission off a plugin that misdispatches.

The failure it prevents is silent: every task of a chunk builds its own output
and then waits for another task's, so a run fails on timing rather than on a
message. https://github.com/imallona/platt_arrayjobs has the reproducer.
"""

import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow" / "scripts" / "check_array_dispatch.py"
PROFILE = ROOT / "profiles" / "euler" / "config.yaml"

sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

import check_array_dispatch as cad  # noqa: E402

UNPATCHED = '''
            for start_index in range(1, len(jobs) + 1, array_limit):
                end_index = min(start_index + array_limit - 1, len(jobs))
                exec_job = self.format_job_exec(jobs[start_index - 1])
'''

PATCHED = '''
            for start_index in range(1, len(jobs) + 1, array_limit):
                subprocess_stdin = _array_dispatch_script(
                    self.get_python_executable(), array_execs_payload)
'''

REWRITTEN = '''
            for chunk in chunks:
                self.submit(chunk)
'''


def test_the_defect_is_recognised():
    assert cad.verdict(UNPATCHED) == "unpatched"


def test_the_fix_is_recognised():
    assert cad.verdict(PATCHED) == "patched"


def test_a_rewritten_plugin_is_not_waved_through():
    """Neither marker present means the plugin changed, not that it is safe."""
    assert cad.verdict(REWRITTEN) == "unknown"


def test_the_script_exits_non_zero_on_an_unpatched_plugin():
    """The environment running the tests has the released plugin."""
    result = subprocess.run([sys.executable, str(SCRIPT)],
                            capture_output=True, text=True, cwd=ROOT)
    if "not importable" in result.stderr:
        return
    assert result.returncode != 0
    assert "first job's command" in result.stderr


def test_every_arrayed_rule_exists():
    """A renamed rule would drop out of array submission without a word."""
    profile = yaml.safe_load(PROFILE.read_text())
    named = profile.get("slurm-array-jobs", "")
    if not named or named == "all":
        return

    rules = set()
    for path in (ROOT / "workflow" / "rules").glob("*.smk"):
        for line in path.read_text().splitlines():
            if line.startswith("rule "):
                rules.add(line[len("rule "):].rstrip(":").strip())

    asked = {name.strip() for name in named.split(",") if name.strip()}
    assert asked <= rules, sorted(asked - rules)


def test_the_array_limit_is_inside_the_euler_maximum():
    """MaxArraySize is 15000 on Euler, measured 2026-08-21."""
    profile = yaml.safe_load(PROFILE.read_text())
    limit = profile.get("slurm-array-limit")
    if limit is None:
        return
    assert 1 <= limit <= 15000
