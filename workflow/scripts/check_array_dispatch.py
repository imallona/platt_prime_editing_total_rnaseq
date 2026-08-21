"""Refuse array submission on a Slurm plugin that dispatches the wrong command.

In snakemake-executor-plugin-slurm 2.7.1 and 2.8.0 every task of a chunk runs
the wrapper of the chunk's first job, so a task waits on output another task
owns and the run fails on timing rather than with a message.
https://github.com/imallona/platt_arrayjobs has the reproducer and the fixes.

`make euler` depends on this.
"""

import argparse
import inspect
import sys

# The fix: the batch script decodes the command for its own task.
PER_TASK_DISPATCH = "_array_dispatch_script"

# The defect: the payload starts at the second task, the first being carried by
# the wrapper. Not the wrapper assignment, which the in-place patch leaves in
# the file as dead code.
FIRST_TASK_EXCLUDED = "range(start_index + 1, end_index + 1)"


def verdict(source):
    """One of patched, unpatched, unknown, from the run_array_jobs source."""
    if PER_TASK_DISPATCH in source:
        return "patched"
    if FIRST_TASK_EXCLUDED in source:
        return "unpatched"
    return "unknown"


def plugin_source():
    """The plugin and run_array_jobs alone, so nothing elsewhere decides it."""
    import snakemake_executor_plugin_slurm as plugin

    return plugin, inspect.getsource(plugin.Executor.run_array_jobs)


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
            f"cannot tell how {where} dispatches array tasks; run_array_jobs "
            "carries neither the defect nor a known fix. Recheck it against "
            "https://github.com/imallona/platt_arrayjobs."
        )

    raise SystemExit(
        f"{where} builds its array payload from the second task on, so every "
        "task runs the chunk's first job's command.\n"
        "Install the fixed plugin into the snakemake environment:\n"
        '  pip install "snakemake-executor-plugin-slurm @ '
        'git+https://github.com/imallona/snakemake-executor-plugin-slurm'
        '@fix-array-task-dispatch"\n'
        "or drop slurm-array-jobs from profiles/euler/config.yaml."
    )


if __name__ == "__main__":
    sys.exit(main())
