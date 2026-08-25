"""Refuse array submission on a Slurm plugin with either known array defect.

Two independent faults, both silent. In snakemake-executor-plugin-slurm 2.7.1
and 2.8.0 every task of a chunk runs the wrapper of the chunk's first job, so a
task waits on output another task owns and the run fails on timing rather than
with a message. Separately, `run_jobs` holds a batch back when fewer jobs arrive
than the DAG reports eligible; the scheduler has already counted those jobs as
handed over and never offers them again, so the run stalls with nothing in the
log. https://github.com/imallona/platt_arrayjobs has the reproducer for the
first and ADR 0012 records the second.

`make euler` depends on this.
"""

import argparse
import inspect

# Dispatch: the batch script decodes the command for its own task.
PER_TASK_DISPATCH = "_array_dispatch_script"

# Dispatch defect: the payload starts at the second task, the first being
# carried by the wrapper. Not the wrapper assignment, which the in-place patch
# leaves in the file as dead code.
FIRST_TASK_EXCLUDED = "range(start_index + 1, end_index + 1)"

# Collection defect: eligibility is read off the DAG and jobs are held back
# until a full chunk arrives.
DEFERRED_COLLECTION = "pending_jobs_for_rule"

# Collection fix: jobs are grouped by rule and by the sbatch options they need,
# and whatever arrived is submitted.
SIGNATURE_GROUPING = "_submission_signature"

PATCHED = "patched"
UNPATCHED = "unpatched"
UNKNOWN = "unknown"


def verdict(source):
    """One of patched, unpatched, unknown, from the run_array_jobs source."""
    if PER_TASK_DISPATCH in source:
        return PATCHED
    if FIRST_TASK_EXCLUDED in source:
        return UNPATCHED
    return UNKNOWN


def collection_verdict(source):
    """The same three, from the run_jobs source."""
    if DEFERRED_COLLECTION in source:
        return UNPATCHED
    if SIGNATURE_GROUPING in source:
        return PATCHED
    return UNKNOWN


def plugin_source():
    """The plugin and the two methods, so nothing elsewhere decides it."""
    import snakemake_executor_plugin_slurm as plugin

    return (plugin,
            inspect.getsource(plugin.Executor.run_array_jobs),
            inspect.getsource(plugin.Executor.run_jobs))


DISPATCH_REMEDY = (
    "Install the fixed plugin into the snakemake environment:\n"
    '  pip install "snakemake-executor-plugin-slurm @ '
    "git+https://github.com/imallona/snakemake-executor-plugin-slurm"
    '@fix-array-task-dispatch"\n'
    "or comment slurm-array-jobs out of profiles/euler/config.yaml."
)

COLLECTION_REMEDY = (
    "Install a plugin carrying the collection fix, which is "
    "https://github.com/imallona/snakemake-executor-plugin-slurm pull 2, and "
    "move the pin in workflow/envs/snakemake-euler.yaml to the merge commit,\n"
    "or comment slurm-array-jobs out of profiles/euler/config.yaml."
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    try:
        plugin, array_source, run_source = plugin_source()
    except ImportError as error:
        raise SystemExit(
            f"the Slurm executor plugin is not importable: {error}") from error
    except AttributeError as error:
        raise SystemExit(
            "the Slurm executor plugin is missing Executor.run_array_jobs or "
            "Executor.run_jobs. The plugin has been rewritten; recheck both "
            "array defects before turning array submission on."
        ) from error

    where = plugin.__file__
    dispatch = verdict(array_source)
    collection = collection_verdict(run_source)

    if dispatch == UNPATCHED:
        raise SystemExit(
            f"{where} builds its array payload from the second task on, so "
            f"every task runs the chunk's first job's command.\n{DISPATCH_REMEDY}")
    if dispatch == UNKNOWN:
        raise SystemExit(
            f"cannot tell how {where} dispatches array tasks; run_array_jobs "
            "carries neither the defect nor a known fix. Recheck it against "
            "https://github.com/imallona/platt_arrayjobs.")

    if collection == UNPATCHED:
        raise SystemExit(
            f"{where} defers array submission until a full chunk is ready. The "
            "scheduler has already handed those jobs over and will not offer "
            f"them again, so the run stalls with nothing in the log.\n"
            f"{COLLECTION_REMEDY}")
    if collection == UNKNOWN:
        raise SystemExit(
            f"cannot tell how {where} collects jobs into arrays; run_jobs "
            "carries neither the defect nor the known fix. Recheck it before "
            "turning array submission on.")

    if not args.quiet:
        print(f"array dispatch is per task and collection is not deferred in "
              f"{where}")


if __name__ == "__main__":
    main()
