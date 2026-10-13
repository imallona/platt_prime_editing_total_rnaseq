# ADR 0001: Slurm cluster software deployment

Status: accepted
Date: 2026-08-06, verified on the cluster 2026-08-13

## Context

- A conda environment is tens of thousands of small files. Scratch is slow with them and purges them.
- Compute nodes reach the internet only through a shared, rate limited proxy.
- The bioconda recipe of the Snakemake Slurm executor plugin and the plugin code require disjoint jobstep ranges.
- Released 2.7.1 and 2.8.0: every task of an array chunk runs the wrapper of the chunk's first job and fails on timing, with no message.

## Decision

- Environments under a shared conda prefix on project storage (`conda-prefix` in `profiles/euler/config.yaml`), created by the driver. `make euler-envs` builds them ahead of a run.
- Snakemake and the plugin from conda, jobstep from pip.
- Array submission from the fork fixed by commit in `workflow/envs/snakemake-euler.yaml` (https://github.com/imallona/platt_arrayjobs has the reproducer and both fixes). `make euler` depends on `make array-check`, which fails on the defect or on unrecognised plugin code.
- Memory: `mem_mb_per_cpu` only. Slurm excludes it with `--mem`.
- Node local scratch: `--tmp` through `slurm_extra`.
- No `default-storage-provider: fs`: it would stage every BAM.
- No Apptainer (images need root, runtime access needs approval) and no environment modules (behind the tool versions).

## Consequences

- `$USER` is expanded in the conda prefix.
- Environments are re-created after any change under `workflow/envs/`.
- A make target run by hand needs `conda activate <prefix>` or `SNAKEMAKE_ENV=<prefix>`.
- `.snakemake/` and the Slurm logs stay off scratch.
