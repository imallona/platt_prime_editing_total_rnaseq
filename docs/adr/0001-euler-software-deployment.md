# ADR 0001: Software deployment on Euler

Status: accepted
Date: 2026-08-06, verified on the cluster 2026-08-13

## Context

The workflow runs on the ETH Euler cluster and deploys its tools with Snakemake's conda integration. That combination needs checking, because ETH's own documentation is lukewarm about conda on Euler and the reason is a real constraint rather than a preference.

Euler's Best Practices page states, about quotas: "Quotas are based on the total size of the files AND on the number of files, so please try to keep the number of files low (e.g. avoid conda)." Storage is split across filesystems with different characteristics. `/cluster/home` and `/cluster/project` are NetApp and handle many small files; `/cluster/scratch` and `/cluster/work` are Lustre, tuned for large files and explicitly bad at many small ones.

Euler's Conda page is more specific and gives a direct ranking. Conda "uses many small files, which doesn't work well with Euler's Lustre file systems", and recommends the home directory (with an inode caveat), the scratch directory (with a purge caveat), or the project directory, while listing `/cluster/work` under "Don't use".

The quotas that make this bite: `$HOME` is 50 GB and 500,000 inodes. `$SCRATCH` is 2.7 TB but everything older than 15 days is deleted. Project storage is purchased, backed up weekly, and has a four year lifespan. A single conda environment is commonly 20,000 to 50,000 files, and this workflow has six.

A second constraint is the network. Euler nodes have no direct outbound internet; external access goes through `http://proxy.service.consul:3128`, enabled with `module load eth_proxy`. The documentation warns that the proxy "can only handle a small number of requests at the same time and its bandwidth is limited", and that abusing it can get the target server blocked for every user of the cluster, not just the offender.

Third, the Snakemake SLURM executor plugin has a version boundary that no packaging metadata expresses. Releases up to 1.1.0 were CI tested against Snakemake 8; 1.2.0 onward has only been tested against Snakemake 9. Both combinations install without complaint under either Snakemake version, because the declared ranges are wide enough to allow it. Separately, the bioconda recipe for plugin 2.7.1 pins `snakemake-executor-plugin-slurm-jobstep >=0.4.0,<0.5.0` while the plugin's own `pyproject.toml` requires `>=0.6.0,<1`. Those ranges are disjoint, so a plain conda install resolves a jobstep the plugin cannot use, and the solver reports no conflict.

## Decision

Keep conda, and place the environments on project storage.

`conda-prefix` is set to `/cluster/project/<group>/conda-envs` in `profiles/euler/config.yaml`. This is the only location Euler's Conda page recommends without a caveat: it is NetApp rather than Lustre, it is not purged, and its inode allowance is purchased rather than fixed at 500,000. Putting the environments on `$SCRATCH` would work for two weeks and then delete itself mid-project, which is a worse failure than a slow one because it looks like a workflow bug.

Environments are built once, up front, on a login node:

```
module load eth_proxy
snakemake --profile profiles/euler --conda-create-envs-only
```

This is a convenience rather than a requirement. Snakemake creates the environments while postprocessing the DAG, which happens in the driver on the login node, so a plain run builds them there too and no compute job ever fetches packages. Running it first only means a broken environment file surfaces before the queue fills.

Snakemake 9.25.1 and plugin 2.7.1 come from conda; jobstep 0.6.0 comes from pip. That split is forced. The bioconda recipe for the plugin declares `jobstep >=0.4.0,<0.5.0` while the plugin's own metadata requires `>=0.6.0,<1`, so asking conda for both is unsatisfiable and letting conda choose installs 0.4.0. Installing jobstep with pip after conda satisfies the plugin.

Array job submission is on since 2026-08-21, against a fork of the plugin. In 2.7.1 and 2.8.0 every array task is launched with the chunk's first job's command; the jobstep executor swaps in the command for that task's own index, but the outer wrapper still checks the first job's output files, so a task fails with a MissingOutputException naming another sample whenever the task owning that output has not finished within `latency-wait`. Seen in `star_pass1` and `fastqc` on 2026-08-06, which is why it was off for two weeks.

The fork carries `run_array_jobs` rewritten so the batch script decodes the command for its own `SLURM_ARRAY_TASK_ID`. `workflow/envs/snakemake-euler.yaml` installs it by commit rather than by branch, so rebuilding the environment gives the same plugin. The reproducer, the measurements on 60 tasks and the upstream report are in https://github.com/imallona/platt_arrayjobs and are not repeated here.

The failure mode is silent, so `make euler` depends on `make array-check`, which reads `Executor.run_array_jobs` out of the installed plugin and refuses to submit if the defect is back. A plugin update that rewrites the function makes the check report `unknown` and refuse as well, rather than assume.

Snakemake 9 rather than 8 because the 8 to 9 migration has a single breaking change, in how custom loggers are supplied, which this workflow does not use, and because the plugin's tested line is the 9.x one.

Two Euler settings that differ from the plugin's generic example profile:

Memory is requested with `mem_mb_per_cpu`, not `mem_mb`. Euler documents only `--mem-per-cpu`, and the two are mutually exclusive in Slurm. The plugin silently prefers `mem_mb_per_cpu` when both are set, so setting both would hide which one is in force.

Node-local scratch is requested with `--tmp`, in MB per node, and the plugin has no resource that maps to it. It is passed through `slurm_extra` per rule in the profile rather than declared in the rule files, because it is a Euler concern and the rules stay portable. The rules already write their temporary data to `$TMPDIR`, which is the part that belongs in the workflow.

The plugin's example profile also sets `default-storage-provider: fs` with a `shared-fs-usage` list. That is deliberately omitted. It exists for clusters where compute nodes cannot see the submission filesystem; on Euler every `/cluster` path is visible everywhere, so enabling it would stage terabytes of BAM back and forth for nothing.

## Alternatives

**Apptainer.** Euler's own Conda page suggests a container as the way around the inode limit, since the whole environment becomes one file. It is installed at 1.3.4 and both `apptainer` and `singularity` work. Two reasons not to use it here. Access is gated: it needs `get-access` and membership of `ID-HPC-SINGULARITY`, which is a dependency on an approval this project does not have yet. And images cannot be built on Euler, since building needs root, so every image would have to be built elsewhere and copied in, which moves the reproducibility problem off the cluster rather than solving it. Worth revisiting if the inode count on project storage becomes a problem; the workflow would not have to change, only the deployment method.

**Environment modules.** Euler's module stack carries STAR, but only 2.7.10b, two point releases behind. The tools are also absent from the newest stack (`stack/2025-06` has neither STAR nor samtools, while `stack/2024-06` has both), so building on modules would pin the analysis to a stack that is already being superseded. Modules are used only for `eth_proxy`.

**Everything in `$HOME`.** Six environments at 20,000 to 50,000 files each plausibly reaches the 500,000 inode limit on its own, before the workflow writes a single result. The failure mode is a write error partway through a run.

## Consequences

- `profiles/euler/config.yaml` names the shareholder account `es_platt` and expands `$USER` in the conda prefix, so no username is written into a shared file.
- Environments must be created before the first submission, and re-created after any change to a file under `workflow/envs/`.
- The snakemake environment is a prefix on Euler, not a name, so a make target run by hand needs `conda activate <prefix>` or `SNAKEMAKE_ENV=<prefix>`. Sourcing miniforge's base alone leaves `CONDA_PREFIX` at the base and the Makefile falls back to the name `snakemake`, which does not exist there.
- The `.snakemake` directory and the SLURM logs are themselves many small files. They stay on project or home storage, never `/cluster/work`.

## Checked on the cluster

- `my_share_info` reports membership of `es_platt`, holding 208 CPU cores, 1584 GiB of RAM and 2 GPUs. That is the value in `slurm_account`, and it bounds how much of this workflow can run at once whatever `--jobs` says.
- `sinfo -o %P` does report a starred partition, `ultramem.bulk`. It has not caused trouble: submitted jobs land in `normal.12`, so Slurm routes by requested time and resources rather than falling back to the star. `slurm_partition` stays unset, which is what Euler's documentation asks for, but the star is there and is the first thing to look at if a job appears in a partition nobody asked for.
- `module show eth_proxy` sets `http_proxy`, `https_proxy` and `ftp_proxy`, their uppercase forms, and `no_proxy`, all pointing at `http://proxy.service.consul:3128`. The batch script loads the module rather than setting these by hand.
