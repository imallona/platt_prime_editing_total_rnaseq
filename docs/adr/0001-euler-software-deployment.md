# ADR 0001: Slurm cluster software deployment

Status: accepted
Date: 2026-08-06, verified on the cluster 2026-08-13

## Context

A conda environment is tens of thousands of small files; the scratch filesystem handles them badly and purges them. Compute nodes reach the internet only through a shared, rate limited proxy. The Snakemake Slurm executor plugin has two packaging problems. The bioconda recipe pins a jobstep range disjoint from the one the plugin code requires. In the released 2.7.1 and 2.8.0, every task of an array chunk runs the wrapper of the chunk's first job, so a task waits on output another task owns and fails on timing, with no message.

## Decision

Environments live under a shared conda prefix on project storage, set by `conda-prefix` in `profiles/euler/config.yaml`. Snakemake creates them in the driver, so no compute job fetches packages. `make euler-envs` builds them ahead of a run.

Snakemake and the plugin come from conda, jobstep from pip, since conda cannot satisfy both pins.

Array submission uses the fork pinned by commit in `workflow/envs/snakemake-euler.yaml`, which fixes the dispatch defect. https://github.com/imallona/platt_arrayjobs has the reproducer and both fixes. `make euler` depends on `make array-check`, which reads the installed plugin source and fails on the defect or on unrecognised code.

Memory is requested with `mem_mb_per_cpu` only; Slurm treats it and `--mem` as mutually exclusive. Node local scratch is requested with `--tmp` through `slurm_extra`, since the plugin has no resource for it. `default-storage-provider: fs` is omitted: every path is visible from every node, and it would stage every BAM.

Apptainer is not used: building images needs root and runtime access needs approval. Environment modules are not used: the module stack is behind the tool versions.

## Consequences

- `profiles/euler/config.yaml` expands `$USER` in the conda prefix, so no username is written into a shared file.
- Environments are re-created after any change under `workflow/envs/`.
- The driver environment is a prefix, so a make target run by hand needs `conda activate <prefix>` or `SNAKEMAKE_ENV=<prefix>`.
- `.snakemake/` and the Slurm logs stay off the scratch filesystem.
