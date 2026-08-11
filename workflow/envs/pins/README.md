# Pins

Exports of the `snakemake-euler` driver environment as it was solved on 2026-08-06, so it can be rebuilt exactly rather than re-solved.

- `snakemake-euler.linux-64.conda.txt` explicit URL list, `conda create --file`
- `snakemake-euler.conda-export.txt` `conda list --export`, readable but platform bound
- `snakemake-euler.pip.txt` the pip half, which carries jobstep 0.6.0 and throttler

They cover the driver environment only. The per rule environments have no pin files, so `workflow/envs/*.yaml` is what gets solved for them.

A pin takes precedence over the yaml it came from. Adding or moving a dependency in `snakemake-euler.yaml` therefore does nothing until these are regenerated:

```
conda activate /cluster/project/platt/$USER/envs/snakemake
conda list --explicit > workflow/envs/pins/snakemake-euler.linux-64.conda.txt
conda list --export   > workflow/envs/pins/snakemake-euler.conda-export.txt
pip freeze            > workflow/envs/pins/snakemake-euler.pip.txt
```

`workflow/envs/ci.yaml` is deliberately unpinned. GitHub Actions solves it fresh on every run, which is what makes a broken upstream dependency show up as a red build rather than at the start of a cluster run.
