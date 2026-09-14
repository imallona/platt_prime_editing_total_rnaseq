# ADR 0012: Array submission and plugin fixes

Status: accepted
Date: 2026-08-25

## Context

A full run plans about 450 downloads, 61 rMATS prep jobs and 85 sashimi jobs, each otherwise its own sbatch call; array submission makes one call per chunk. `snakemake-executor-plugin-slurm` has two independent silent defects.

Dispatch, in the released 2.7.1 and 2.8.0: every task of a chunk runs the wrapper of the chunk's first job, so a task waits on output another task owns and the run fails on timing, with no message. ADR 0001 records it, `https://github.com/imallona/platt_arrayjobs` has the reproducer, and the fork pinned in `workflow/envs/snakemake-euler.yaml` fixes it.

Collection, found on 2026-08-22: `run_jobs` held a batch back when fewer jobs arrived than the DAG reported eligible and fewer than one full chunk. The scheduler never offers a job twice, so held-back jobs were never submitted and the driver waited with an empty log. `cores_used` throttles every rule below its eligible count, so any arrayed rule can hit it; `rmats_run` hung twice at 16 ready against 34 eligible. Array submission was turned off that day. Pull 2 on the fork removes the deferral and submits what arrived. It also groups jobs by rule and by sbatch options, since one array submission carries the options of its first task.

## Decision

Both profile keys are back on, and `make array-check` fails on either defect. `check_array_dispatch.py` reads `Executor.run_array_jobs` and `Executor.run_jobs` and reports patched, unpatched or unknown for each, and fails unless both are patched; the collection check keys on `pending_jobs_for_rule` for the defect and `_submission_signature` for the fix. An unrecognised implementation also fails. The check reads the installed source, so an environment rebuilt from a moved pin is verified.

## Consequences

The pin in `workflow/envs/snakemake-euler.yaml` is c3f5e584, the merge of pull 2. Moving it needs the driver environment recreated by hand; the workflow does not manage that environment, and an unprepared run fails before submitting.

A rule whose jobs ask for different resources splits into several arrays. With `retries: 2` in the profile, a job retried with more memory goes into its own array instead of taking the first task's request.

The collection defect appeared only under real load, so the prototype runs before the full set.

`slurm-array-jobs` names rules rather than `all`, since an array helps only where a rule's jobs become ready together. `slurm-array-limit` stays at 200 tasks per call.
