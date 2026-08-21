"""Refuse array submission on a Slurm plugin that dispatches the wrong command.

In snakemake-executor-plugin-slurm 2.7.1 and 2.8.0 every task of an array chunk
runs the wrapper of the chunk's first job, so each task builds its own output
and then waits for another task's. The run does not fail loudly: it fails when a
task checks for a file that another task has not written yet, which depends on
timing. The reproducer, the measurements and the fix are in
https://github.com/imallona/platt_arrayjobs.

Called by `make euler` before submission, because the failure is silent and
whichever environment snakemake starts from decides it.
"""

import argparse
import inspect
import sys

# The line the defect lives on. The chunk's first job supplies the wrapper for
# every task of the chunk.
FIRST_JOB_DISPATCH = "format_job_exec(jobs[start_index - 1])"

# What the fix leaves behind: the batch script reads its own task id.
PER_TASK_DISPATCH = ("_array_dispatch_script", "SLURM_ARRAY_TASK_ID")


def verdict(source):
    """One of patched, unpatched, unknown, from the run_array_jobs source."""
    if FIRST_JOB_DISPATCH in source:
        return "unpatched"
    if any(marker in source for marker in PER_TASK_DISPATCH):
        return "patched"
    return "unknown"


def plugin_source():
    import snakemake_executor_plugin_slurm as plugin

    module = inspect.getsource(plugin)
    array_jobs = inspect.getsource(plugin.Executor.run_array_jobs)
    return plugin, array_jobs + module


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    try:
        plugin, source = plugin_source()
    except ImportError as error:
        raise SystemExit(
            f"the Slurm executor plugin is not importable: {error}") from error
    except AttributeError as error:
        raise SystemExit(
            "the Slurm executor plugin has no Executor.run_array_jobs. The "
            "plugin has been rewritten; recheck the array dispatch before "
            "turning array submission on."
        ) from error

    state = verdict(source)
    where = plugin.__file__
    if state == "patched":
        if not args.quiet:
            print(f"array dispatch is per task in {where}")
        return

    if state == "unknown":
        raise SystemExit(
            f"cannot tell how {where} dispatches array tasks. Neither the known "
            "defect nor the known fix is in run_array_jobs, so the plugin has "
            "changed. Recheck it against https://github.com/imallona/platt_arrayjobs "
            "before turning array submission on."
        )

    raise SystemExit(
        f"{where} runs every array task with the first job's command.\n"
        "Install the fixed plugin into the snakemake environment:\n"
        '  pip install "snakemake-executor-plugin-slurm @ '
        'git+https://github.com/imallona/snakemake-executor-plugin-slurm'
        '@fix-array-task-dispatch"\n'
        "or drop slurm-array-jobs from profiles/euler/config.yaml."
    )


if __name__ == "__main__":
    sys.exit(main())
