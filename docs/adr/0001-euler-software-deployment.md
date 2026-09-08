# ADR 0001: Software deployment on the Slurm cluster

Status: accepted
Date: 2026-08-06, verified on the cluster 2026-08-13

## Context

A conda environment is tens of thousands of small files, which the scratch filesystem handles badly and which is purged, and compute nodes reach the internet only through a shared, rate limited proxy. The Snakemake Slurm executor plugin adds two packaging problems no metadata expresses: the bioconda recipe pins a jobstep range disjoint from the one the plugin's own code requires, and in the released 2.7.1 and 2.8.0 every task of an array chunk runs the wrapper of the chunk's first job, so a task waits on output another task owns and fails on timing rather than with a message.

## Decision

Keep conda, and place the environments under a shared conda prefix on project storage, set by `conda-prefix` in `profiles/euler/config.yaml`. Snakemake creates the environments in the driver, so no compute job fetches packages; `make euler-envs` builds them ahead of a run so a broken environment file surfaces before the queue fills.

Snakemake and the plugin come from conda, jobstep from pip, because conda cannot satisfy both pins at once.

Array submission goes through the fork pinned by commit in `workflow/envs/snakemake-euler.yaml`, which fixes the dispatch defect. https://github.com/imallona/platt_arrayjobs has the reproducer and both fixes. `make euler` depends on `make array-check`, which reads the installed plugin source and refuses on the defect and on anything it does not recognise.

Memory is requested with `mem_mb_per_cpu` only, since Slurm treats it and `--mem` as mutually exclusive. Node local scratch is requested with `--tmp` through `slurm_extra` in the profile, because the plugin has no resource for it. The plugin's `default-storage-provider: fs` example is omitted: every path is visible from every node, so enabling it would stage every BAM for nothing.

Apptainer was not used because building images needs root and access to the runtime is gated on approval. Environment modules were not used because the module stack trails the tool versions.

## Consequences

- `profiles/euler/config.yaml` expands `$USER` in the conda prefix, so no username is written into a shared file.
- Environments are re-created after any change to a file under `workflow/envs/`.
- The driver environment is a prefix rather than a name, so a make target run by hand needs `conda activate <prefix>` or `SNAKEMAKE_ENV=<prefix>`.
- `.snakemake/` and the Slurm logs are many small files and stay off the scratch filesystem.
