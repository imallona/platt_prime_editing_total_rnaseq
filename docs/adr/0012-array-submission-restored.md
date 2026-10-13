# ADR 0012: Array submission and plugin fixes

Status: accepted
Date: 2026-08-25

## Context

A full run plans about 450 downloads, 61 rMATS prep jobs and 85 sashimi jobs. Arrays make one sbatch call per chunk. `snakemake-executor-plugin-slurm` has two silent defects:

- Dispatch (2.7.1 and 2.8.0, ADR 0001): every task runs the wrapper of the chunk's first job. Fixed by the fork in `workflow/envs/snakemake-euler.yaml`; reproducer at `https://github.com/imallona/platt_arrayjobs`.
- Collection (found 2026-08-22, arrays turned off that day): `run_jobs` deferred a batch smaller than the DAG's eligible count and than one chunk, and the scheduler never offers a job twice. `cores_used` throttles every rule below its eligible count: `rmats_run` hung twice at 16 ready against 34 eligible. Pull 2 on the fork submits what arrived and groups jobs by rule and sbatch options.

## Decision

- Both profile keys are on again.
- `make array-check` fails on either defect and on an unrecognised implementation. `check_array_dispatch.py` reads `Executor.run_array_jobs` and `Executor.run_jobs` from the installed source. The collection check looks for `pending_jobs_for_rule` (defect) and `_submission_signature` (fix).

## Consequences

- The fork commit is c3f5e584, the merge of pull 2. Changing it needs the driver environment recreated by hand.
- Jobs of one rule with different resources go to separate arrays, including a `retries: 2` retry with more memory.
- The collection defect appeared only under real load, so the prototype runs before the full set.
- `slurm-array-jobs` names rules instead of `all`. `slurm-array-limit` stays at 200 tasks per call.
