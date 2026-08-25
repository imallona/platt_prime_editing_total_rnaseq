# ADR 0012: array submission back on, gated on two plugin fixes

Status: accepted
Date: 2026-08-25

## Context

A full run plans about 450 downloads, 61 rMATS prep jobs and 85 sashimi jobs, each otherwise its own sbatch call. Array submission turns them into one call per chunk.

Two independent defects in `snakemake-executor-plugin-slurm` stood in the way, both silent.

The dispatch defect, in the released 2.7.1 and 2.8.0: every task of a chunk runs the wrapper of the chunk's first job, so a task waits on output another task owns and the run fails on timing rather than with a message. ADR 0001 records it and `https://github.com/imallona/platt_arrayjobs` has the reproducer. The fork already pinned in `workflow/envs/snakemake-euler.yaml` fixes it.

The collection defect, found on 2026-08-22: `run_jobs` held a batch back whenever fewer jobs arrived than the DAG reported eligible and fewer than one full chunk. The scheduler counts a job as handed over once it offers it and never offers it again, so nothing resubmitted the held-back jobs and the driver waited with nothing in the log. `cores_used` throttles every rule below its eligible count, so any arrayed rule could reach it: `rmats_run` hung there twice at 16 ready against 34 eligible, jobs 11418297 and 11488730. Array submission was turned off that day.

Pull 2 on the fork removes the deferral and submits whatever arrived. It also groups jobs by rule and by the sbatch options they need rather than by rule alone, because one array submission carries the options of its first task.

## Decision

Turn both profile keys back on, and extend `make array-check` to refuse on either defect rather than only on the first.

`check_array_dispatch.py` now reads `Executor.run_array_jobs` and `Executor.run_jobs` and reports patched, unpatched or unknown for each, refusing unless both are patched. The collection check keys on `pending_jobs_for_rule` for the defect and `_submission_signature` for the fix. An unrecognised implementation is refused rather than assumed good.

The check reads the installed source rather than a version string, so an environment rebuilt from a moved pin is verified rather than trusted.

## Consequences

The pin in `workflow/envs/snakemake-euler.yaml` still names the commit before pull 2, so `make array-check` refuses until the pull is merged, the pin moved to the merge commit, and the driver environment recreated by hand on a login node. That environment is not managed by the workflow. Refusing at the gate is the intended state: a run that has not been prepared fails before submitting rather than after.

Grouping by sbatch options means a rule whose jobs ask for different resources now splits into several arrays. With `retries: 2` in the profile, a job retried with more memory goes into its own array instead of silently taking the first task's request, which is a correctness fix and reduces the tasks per submission.

The collection defect only appeared under real load, so the prototype runs before the full set rather than after.

`slurm-array-jobs` names rules rather than `all`, because a rule whose jobs never become ready together pays the synchronisation for nothing. `slurm-array-limit` stays at 200 tasks per call against Euler's `MaxArraySize` of 15000, measured 2026-08-21.
