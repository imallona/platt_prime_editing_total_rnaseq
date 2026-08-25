"""The guard that keeps array submission off a plugin with either array defect.

Both failures are silent. Misdispatch has every task of a chunk run the first
job's command, so a run fails on timing rather than on a message. Deferred
collection holds jobs back for a full chunk that never arrives, and the run
stalls with nothing in the log. ADR 0012.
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

# snakemake-executor-plugin-slurm 2.7.1, the released form. The payload starts
# at the second task because the wrapper carries the first.
UNPATCHED = '''
            for start_index in range(1, len(jobs) + 1, array_limit):
                end_index = min(start_index + array_limit - 1, len(jobs))
                exec_job = self.format_job_exec(jobs[start_index - 1])
                sub_array_execs = {
                    str(i): array_execs[i]
                    for i in range(start_index + 1, end_index + 1)
                }
                call_with_array += f' --wrap="{exec_job}"'
'''

# The in-place patch from platt_arrayjobs, applied to 2.7.1. It leaves the
# wrapper assignment in the file as dead code and says so, so a check keyed on
# that line calls a correctly patched plugin broken. Copied from the file
# installed on Euler on 2026-08-21.
PATCHED_IN_PLACE = '''
            for start_index in range(1, len(jobs) + 1, array_limit):
                end_index = min(start_index + array_limit - 1, len(jobs))
                # The first task of each chunk runs via the plain base command.
                exec_job = self.format_job_exec(jobs[start_index - 1])
                sub_array_execs = {
                    str(i): array_execs[i]
                    for i in range(start_index, end_index + 1)
                }
                    # platt_arrayjobs: per task array dispatch
                    # use_script_submission and exec_job are left in
                    # place but no longer decide anything here.
                    subprocess_stdin = _array_dispatch_script(
                        self.get_python_executable(), array_execs_payload
                    )
'''

# The fork, which deletes the assignment as well.
PATCHED_FORK = '''
            for start_index in range(1, len(jobs) + 1, array_limit):
                sub_array_execs = {
                    str(i): array_execs[i] for i in range(start_index, end_index + 1)
                }
                subprocess_stdin = _array_dispatch_script(
                    self.get_python_executable(), array_execs_payload
                )
'''

REWRITTEN = '''
            for chunk in chunks:
                self.submit(chunk)
'''


def test_the_defect_is_recognised():
    assert cad.verdict(UNPATCHED) == "unpatched"


def test_the_fork_is_recognised():
    assert cad.verdict(PATCHED_FORK) == "patched"


def test_the_in_place_patch_is_recognised():
    """It keeps the wrapper assignment as dead code; the dispatch is what counts.

    Getting this wrong failed job 11410916 on 2026-08-21 against a plugin that
    was correctly patched.
    """
    assert "format_job_exec(jobs[start_index - 1])" in PATCHED_IN_PLACE
    assert cad.verdict(PATCHED_IN_PLACE) == "patched"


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


# run_jobs in the released plugin, which reads eligibility off the DAG and
# holds a batch back until a full chunk is ready.
DEFERRING_RUN_JOBS = """
                dag = getattr(self.workflow, "dag", None)
                if dag is not None:
                    eligible_jobs = pending_jobs_for_rule(dag, rule_name)
                if len(same_rule_jobs) < eligible_jobs:
                    continue
"""

# run_jobs from pull 2, which groups by rule and sbatch options and submits
# whatever arrived.
SIGNATURE_RUN_JOBS = """
                key = (job.rule.name, self._submission_signature(job))
                ready_jobs_by_rule.setdefault(key, []).append(job)
                self._submit_array_jobs(same_rule_jobs)
"""

REWRITTEN_RUN_JOBS = """
            for job in jobs:
                self.dispatch(job)
"""


def test_deferred_collection_is_recognised():
    assert cad.collection_verdict(DEFERRING_RUN_JOBS) == cad.UNPATCHED


def test_signature_grouping_is_recognised():
    assert cad.collection_verdict(SIGNATURE_RUN_JOBS) == cad.PATCHED


def test_an_unfamiliar_run_jobs_is_not_waved_through():
    assert cad.collection_verdict(REWRITTEN_RUN_JOBS) == cad.UNKNOWN


def test_the_two_checks_are_independent():
    """A plugin can carry the dispatch fix and still defer collection.

    That is the state of the fork before pull 2 is merged, and it is the case
    the old single check waved through.
    """
    assert cad.verdict(PATCHED_FORK) == cad.PATCHED
    assert cad.collection_verdict(DEFERRING_RUN_JOBS) == cad.UNPATCHED
