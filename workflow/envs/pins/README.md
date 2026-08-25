# Pins

Exports of the `snakemake-euler` driver environment as it was solved on 2026-08-06, so it can be rebuilt exactly rather than re-solved.

- `snakemake-euler.linux-64.conda.txt` explicit URL list, `conda create --file`
- `snakemake-euler.conda-export.txt` `conda list --export`, readable but platform bound
- `snakemake-euler.pip.txt` the pip half, which carries jobstep 0.6.0 and throttler

Since 2026-08-25 every per rule environment also has a `<name>.linux-64.conda.txt`, an explicit build list solved on that date. The rules still solve their yaml, so these are for reproducing a run rather than for driving one:

```
conda create --name <env> --file workflow/envs/pins/<name>.linux-64.conda.txt
```

They are solved for linux-64, which is what Euler runs. Regenerate them when a yaml changes, on any linux-64 machine, since the solve does not need the cluster.

`ci.yaml` has no pin, deliberately, for the reason at the bottom of this file.

The three driver files are stale as of 2026-08-25 and contradict `snakemake-euler.yaml`. They record `snakemake-executor-plugin-slurm=2.7.1` and `jobstep 0.4.0`, which are the two builds the yaml's own comments call broken: 2.7.1 misdispatches array tasks, and 0.4.0 lacks `--slurm-jobstep-array-execs`. The yaml now names the fork at c3f5e584 and jobstep 0.6.0. Rebuilding the driver from these pins gives the broken pair, which `make array-check` then refuses.

A pin takes precedence over the yaml it came from. Adding or moving a dependency in `snakemake-euler.yaml` therefore does nothing until these are regenerated, which has to happen on the cluster in that environment:

```
conda activate /cluster/project/platt/$USER/envs/snakemake
conda list --explicit > workflow/envs/pins/snakemake-euler.linux-64.conda.txt
conda list --export   > workflow/envs/pins/snakemake-euler.conda-export.txt
pip freeze            > workflow/envs/pins/snakemake-euler.pip.txt
```

`workflow/envs/ci.yaml` is deliberately unpinned. GitHub Actions solves it fresh on every run, which is what makes a broken upstream dependency show up as a red build rather than at the start of a cluster run.
