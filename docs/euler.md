# Euler runbook

Account `es_platt` (208 cores, 1584 GiB RAM, 2 GPUs). Login `ssh euler`.

## Storage, as measured on 2026-08-12

| Path | Quota | Used | Backed up | Purged |
|---|---|---|---|---|
| `$HOME` = `/cluster/home/imallona` | 45 GB soft, 50 GB hard, 500k files | 19.55 MB, 430 files | nightly, 90 d | no |
| `/cluster/project/platt` | 50 TB soft, 55 TB hard, 50M files | **42.7 TB (`df`), 43.7 TB (`lquota`), 6.4M files** | weekly, 90 d | no |
| `$SCRATCH` = `/cluster/scratch/imallona` | 2.50 TB soft, 2.70 TB hard, 1M soft and 1.5M hard files | **1.28 TB, 5918 files** | no | **older than 15 days** |
| `$TMPDIR` | 822 GB on most nodes | n/a | no | at job end |

The two tools disagree slightly: `df -Th` reports 11.0 TB free, `lquota` reports 43.72 TB against the 50 TB soft quota and so 6.3 TB free. They count differently, so take the headroom as somewhere between 6 and 11 TB. The share sits at about 80 percent either way, so this analysis should not be careless with it.

Node local scratch is 842000 MB on the bulk of `normal.4h` and `normal.24h`, 874000 on 66 nodes, 1.75 TB on a handful, and up to 6.9 TB on the fat memory machines. Nothing routine is below 822 GB. It is the node's whole disk, shared with every other job on that node, so `df` there reports other people's usage.

Check before starting a run, since the share is shared:

```
lquota /cluster/project/platt
df -Th | grep platt
sinfo -p normal.4h -o "%12P %6D %10m %10d %T"
```

There is no `/cluster/work/platt`. The group share is `/cluster/project/platt`.

### Naming

| Path | Euler calls it | Technology | Notes |
|---|---|---|---|
| `/cluster/scratch/$USER` | personal scratch, `$SCRATCH` | Lustre | fast for large sequential files, poor at many small ones |
| `/cluster/project/platt` | project storage | NetApp over NFS | group share, backed up, copes with small files |
| `$TMPDIR` | local scratch | node NVMe, xfs | inside one job only |

Scratch is the Lustre filesystem, project storage is not. Lustre suits this workflow: the reads and writes are large and sequential, which is what it is built for.

`df -TP` on 2026-08-12 confirms all three: `/cluster/scratch` mounts `10.205.64.111@o2ib:10.205.64.112@o2ib:/euscrat` as `lustre`, `/cluster/project/platt` mounts `10.205.1.241:/platt` as `nfs`, `$HOME` is a second `nfs` server, and node local `/scratch` is `/dev/nvme0n1p2`, type `xfs`, mounted from nowhere because it is physically in the node.

### What goes where

Everything the pipeline touches lives on scratch. Only `make publish` writes to project storage, and only the small outputs.

```
resources: /cluster/scratch/$USER/sf3b1/resources    fastq and reference
results:   /cluster/scratch/$USER/sf3b1/results      BAMs, bigwigs, reports
logs:      /cluster/scratch/$USER/sf3b1/logs
scratch:   /cluster/scratch/$USER/sf3b1/tmp          deleted within the run
publish:   /cluster/project/platt/$USER/sf3b1/published
```

The fastq are not archived here. openBIS holds them permanently, so the copy on scratch is a cache and the 15 day purge means downloading again rather than losing anything. That also keeps 604 GB off the group share, which sits around 80 percent full.

They are not kept for the whole run either. `download_dataset` declares its payload directory `temp()`, so Snakemake deletes each dataset once both STAR passes have read it, and re-downloads it if a later run asks for those reads again. The manifest lives outside that directory, under `resources/manifests/`, and survives as the record of what was fetched.

The cost is that an interrupted transfer is no longer resumed. Snakemake removes a directory output before re-running the job, so `already_complete()` sees an empty directory rather than the partial files it would otherwise skip. A dataset is 1.6 to 5.5 GB, which bounds what a restart repeats.

### Space needed

Measured on disk on 2026-08-12, after the 24 priority libraries had been aligned and merged. The 54-library column scales those measurements by PF clusters: 219 bytes of fastq and 211 bytes of BAM per cluster, against 2.758e9 clusters for the priority 24 and 6.257e9 for all 54. The non-priority 30 are the larger half by depth, so the split is 44/56 by volume rather than the 24/54 the library counts suggest.

STAR reads the per-run files as a comma separated list, so nothing is concatenated and no read is stored twice. The BAM carries the unmapped reads `--outSAMunmapped Within` keeps, which is why it is nearly the size of its own fastq.

| | 24 libraries, measured | 54 libraries, projected |
|---|---|---|
| fastq, 400 files at 24 libraries | 604 GB | 1370 GB |
| merged BAM and index | 582 GB | 1320 GB |
| reference and both STAR indices | 67 GB | 67 GB |
| coverage, splicing, igv, QC | 26 GB | 60 GB |
| **both resident** | **1280 GB** | **2820 GB** |

There are two peaks, and they are far apart.

In a run that completes without interruption the peak is about 1.5 TB. Snakemake releases a library's fastq once its last consumer finishes, and its consumers are `star_pass1`, `star_pass2` and `fastqc`. Since `star_pass2` cannot start before the pooled index exists, every fastq is still on disk when the last first pass ends, but no BAM is: pass one writes none. From there fastq drain at roughly the rate BAMs accumulate, 219 bytes released per 211 bytes written, so the total stays near flat at `max(fastq, BAM)`.

In practice both are resident, which is the 2820 GB row. A run that is interrupted, re-triggered, or has any consumer still pending holds the fastq indefinitely while the BAMs are already there. That is the state scratch was in on 2026-08-12: 1.28 TB for 24 libraries, with `star_pass2` and `fastqc` still queued.

Deleting the fastq by hand does not help: they are `temp()`, so removing them behind Snakemake's back makes the next invocation download them again.

### All 54 within 2.7 TB

The quota is fixed. Cluster support confirmed on 2026-08-12 that personal scratch cannot be extended for one user, and cleared the full run to go ahead as it is.

That leaves 1370 GB of fastq and 1320 GB of BAM to fit in 2700 GB, plus 67 GB of reference. They fit only because they do not coexist: the fastq drain as the second pass consumes them. Two conditions have to hold.

Scratch has to be near empty when the run starts. Publish the 24-library outputs to project storage, then delete the merged BAMs from scratch. The second pass index for 54 libraries is built from junctions pooled across all 54, so those BAMs are regenerated by the full run whatever you do; keeping them costs 582 GB of headroom for nothing. From a clean start the peak is about 1.5 TB, at the moment the last first pass ends and every fastq is still on disk.

The run has to finish. An interruption after most second passes have completed leaves fastq that Snakemake has not released alongside BAMs it has already written, and that sum is 2760 GB, over the quota. Watch `lquota` through the second pass. If it passes 2.2 TB, publish and delete the merged BAMs of the libraries already done; Snakemake will not rebuild them, since their inputs are gone and their outputs are current.

`config/datasets.tsv` covers only the 24 priority libraries, so it has to be regenerated first. That needs an openBIS session and the proxy, on a login node:

```
module load eth_proxy
source /cluster/project/platt/$USER/miniforge3/bin/activate
make openbis-login
make datasets FULL=1
```

Sourcing the base is needed because `conda` is not on `PATH` in a login shell, and the Makefile then falls back to `$HOME/miniconda3`, which does not exist on Euler. No environment is activated by hand: the targets switch to `openbis` themselves. `CONDA_BASE=/cluster/project/platt/$USER/miniforge3` on the make line does the same without touching the shell. The batch scripts set it explicitly, so they never hit this.

`FULL=1` passes `--all` to the resolver. Commit the result: the 30 extra libraries add about 767 GB to download, and the manifest is the record of what was fetched.

### Temporary files, and why they are not in $TMPDIR

`$TMPDIR` is deleted when the job that owns it exits, so it can only hold files produced and consumed inside one job. Two things here cross a job boundary: the downloaded fastq, written by `download_dataset` and read by both STAR passes, and the per pool BAM, written by `star_pass2` and read by `merge_bam`. Those need a shared filesystem. Snakemake marks both `temp()` and deletes them as soon as their last reader finishes.

What does use `$TMPDIR` is each tool's own scratch: STAR's `--outTmpDir`, FastQC's `--dir`, Picard's `--TMP_DIR`, rMATS' `--tmp`, and the sort temporaries in `coverage.smk`. Those never leave the job.

### Publishing

Scratch deletes files older than 15 days, so the outputs worth keeping are copied to project storage when a run finishes:

```
make publish
```

That copies coverage, reports, QC tables, the track hub, the pooled junction summary, the logs and the merged BAMs into `/cluster/project/platt/imallona/sf3b1/published`.

The BAMs are kept, decided on 2026-08-11. They carry their unmapped reads through `--outSAMunmapped Within`, so a BAM holds every read its fastq held and the fastq stay in openBIS. They are also not reproducible from their own fastq alone: the second pass index is built from junctions pooled across the exact library set, so re-deriving one BAM means rerunning all 54 first passes. Measured, that is 582 GB for the priority 24 and about 1.32 TB for all 54, against 6 to 11 TB of headroom.

Plain BAM, not CRAM. Reference based compression saves 20 to 40 percent on aligned RNA-seq rather than the half it saves on genomic data, the unmapped reads it now carries do not compress at all, and a CRAM is unreadable without the exact reference fasta. If the share gets tight, dropping the 30 non-priority libraries saves more than reformatting all 54.

## Modules

No stack is needed, and loading one is more likely to break conda than help it.

Euler's module system is a hierarchy: `module load stack/2024-06` sets a compiler, and only then do scientific packages appear. That gives centrally built software on a consistent toolchain. A miniforge installation brings its own python and libraries and wants none of it. A `python` or `gcc` from a module sits ahead of conda's in `PATH` and `LD_LIBRARY_PATH`, which produces import errors that look like conda bugs.

The rule: activate conda, load nothing else, with one exception.

`module load eth_proxy` is needed wherever something reaches the internet, which is the openBIS download, the GENCODE fetch, and creating conda environments. It is standalone and needs no stack. Nothing else in the workflow touches the network.

The lab cluster-tips page suggests `source /cluster/apps/local/env2lmod.sh`. That switched between the old and new software stacks and predates the move to Ubuntu and the `stack/*` hierarchy. It is not needed.

## The SLURM executor plugin

The workflow submits through `snakemake-executor-plugin-slurm`, selected by `executor: slurm` in `profiles/euler/config.yaml`. `workflow/envs/snakemake-euler.yaml` records what the driver environment holds:

```
snakemake=9.25.1
snakemake-executor-plugin-slurm @ git+https://github.com/imallona/snakemake-executor-plugin-slurm@c53f07bf86075ba172027175752600d81d9db394
snakemake-executor-plugin-slurm-jobstep==0.6.0
throttler>=1.2.3
```

That environment is created and updated by hand on a login node, unlike the per rule ones, so editing the yaml changes nothing until someone acts on it. `make euler-envs` builds the per rule environments and does not touch this one.

The plugin turns each rule's `threads`, `mem_mb_per_cpu` and `runtime` into `--cpus-per-task`, `--mem-per-cpu` and `--time`. Three Euler specifics:

Euler documents `--mem-per-cpu` and not `--mem`, and Slurm treats them as mutually exclusive. The rules set `mem_mb_per_cpu` only. It is per core, so 4000 with `threads: 12` asks for 48 GB.

`--tmp` requests node local scratch in MB per node, and the plugin has no resource that maps to it, so it goes through `slurm_extra` per rule in the profile: 80 GB for the second STAR pass, 60 GB for the first, 50 GB for the index builds, 20 GB for bigwigs and for rMATS, 10 GB for FastQC and Picard, 1 GB for the probe. Slurm reserves none by default, so a job writing large temporaries without asking shares whatever the node has left and dies partway when a co-tenant fills the disk.

The jobstep pin is load bearing. The bioconda recipe for the plugin requests jobstep `>=0.4.0,<0.5.0` while the plugin's own code requires `>=0.6.0`. The ranges do not overlap, and conda resolves the broken pair without complaint.

### Array submission

A full run plans about 450 downloads, 61 rMATS prep jobs and 85 sashimi jobs. As array tasks they are one submission per chunk instead of one per job. Euler reports `MaxArraySize` 15000 and `MaxJobCount` 200000, measured 2026-08-21, with no per user submit limit on `es_platt`.

Array submission is on again as of 2026-08-25. It was off from 2026-08-22 because the plugin's `run_jobs` dropped a batch when fewer jobs arrived than the DAG reported eligible and fewer than one full chunk; the scheduler had already counted them as running, so nothing resubmitted them and the driver waited forever with no error in the log. Any arrayed rule could reach it, because `cores_used` throttles a rule below its eligible count: `rmats_run` hung there twice at 16 ready against 34 eligible, jobs 11418297 and 11488730.

Pull 2 on the fork removes the deferral and submits whatever arrived. It also groups jobs by rule and by the sbatch options they need rather than by rule alone, since one array submission carries the options of its first task; a job retried with more memory now goes in its own array instead of silently taking the original request. Both keys are uncommented again and the pin in `workflow/envs/snakemake-euler.yaml` names the merge commit, c3f5e584. The environment on the cluster has to be updated to it before a run uses array submission. ADR 0012.

When on, `slurm-array-jobs` names the rules; `all` would also array rules whose jobs never become ready together, which pays the synchronisation for nothing. `slurm-array-limit` is 200 tasks per sbatch call.

The released plugin cannot be used for this. In 2.7.1 and 2.8.0 every task of a chunk runs the wrapper of the chunk's first job, so a task waits on output another task owns and the run fails on timing rather than with a message. https://github.com/imallona/platt_arrayjobs has the reproducer, the measurements and both fixes: an in-place patch, and the fork pinned above.

```
make array-check
```

Reads `Executor.run_array_jobs` and `Executor.run_jobs` and reports patched, unpatched or unknown for each, refusing on either. `make euler` depends on it. It tests the dispatch rather than the presence of the old wrapper assignment, which the in-place patch leaves behind as dead code, and it tests the collection rather than the plugin version.

To go back to one sbatch call per job, comment both keys out again. `make array-check` refuses to submit while the installed plugin carries either defect, so an environment that has not been rebuilt fails at the gate rather than in the run.

### Default partition

`sinfo -o %P` reports `ultramem.bulk*` as the starred default, which looked like a problem: the plugin falls back to the starred partition when no `slurm_partition` is set, and `.bulk` is the lowest priority queue on nodes bought by specific shareholders.

Measured on 2026-08-06, it is not one. Every job of that day, downloads and alignment alike, ran on `normal.4h`, and `ReqMem` matched the profile exactly (4000M default, 2000M for `download_dataset`). Slurm routes by requirements as Euler's documentation says, so `slurm_partition` is deliberately left unset.

Confirmed again on 2026-08-11 by `sbatch slurm/00_probe.sh`, job 10414772. The driver ran in a batch job, submitted a child through the plugin, and the child reported `Partition=normal.4h`, `Account=normal/es_platt`, `QOS=es_platt/normal/4`, with the requested two cores and 1000 MB per core. Driver and child each had their own node local `$TMPDIR` on xfs, so the `unset TMPDIR` in `slurm/01_prototype.sh` is a guard rather than a requirement. Submitting from inside a batch job works; Snakemake warns against it and runs anyway.

Worth re-checking after a Slurm upgrade, since it rests on the scheduler's routing rather than on anything the profile states:

```
sacct -X --starttime=today --format=JobID,Partition,ReqMem,ReqCPUS,State
```

## Node local scratch

`$TMPDIR` is a directory on the compute node's own NVMe disk, `/scratch/tmp.<jobid>.<user>`, created by Slurm and removed by the epilogue when the job ends, including when it fails or times out. Nothing needs cleaning up by hand.

That holds only because no rule writes outside `$TMPDIR`. Files written straight to `/scratch` would outlive the job and accumulate on the node for everyone. The rules that need scratch route into it: STAR through `--outTmpDir` in both passes and both index builds, FastQC through `--dir`, Picard through `--TMP_DIR`, rMATS through `--tmp`, and `sort -T` with the `mktemp` calls in `coverage.smk`. Each of those rules requests the space through `--tmp` in the Euler profile.

Two rules that look like they should and do not. `download_dataset` writes straight into its destination on Lustre, since `openbis_download.py` hands pybis the final path and stages nothing locally. `merge_bam` streams `samtools merge` into its output with no temporary. Neither asks for `--tmp`, because requesting scratch a job never uses only narrows the set of nodes it can be scheduled on.

The disk is shared with every other job on the node. `df` there reports the whole device, so a high figure usually belongs to other people; the probe on 2026-08-11 landed on a node at 93 percent. Slurm reserves against what jobs request rather than what they write, so a co-tenant that under-requests can still fill it.

Copying inputs to `$TMPDIR`, working locally and copying results back is worth doing when a job does small or random I/O. This pipeline reads and writes large files sequentially, so the copy would cost a full extra read and write of every BAM for no gain. Every `/cluster` path is visible from every compute node, so nothing needs staging to be reachable.

Outside a batch job the rules fall back to `$HOME/tmp`, which nothing purges. A login node run that dies partway leaves temporaries there, against a 50 GB and 500k inode budget.

## Setup, once

Install conda on project storage rather than in `$HOME`, whose 500k inode budget would go mostly to conda environments:

```
ssh euler
mkdir -p /cluster/project/platt/$USER && cd /cluster/project/platt/$USER
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p /cluster/project/platt/$USER/miniforge3
```

Clone the repository into the group share, under your own subdirectory:

```
mkdir -p /cluster/project/platt/$USER/src
cd /cluster/project/platt/$USER/src
git clone <this repo> platt_prime_editing_total_rnaseq
cd platt_prime_editing_total_rnaseq
source /cluster/project/platt/$USER/miniforge3/bin/activate
mamba env create -p /cluster/project/platt/$USER/envs/snakemake \
  -f workflow/envs/snakemake-euler.yaml
```

That environment is not managed by the workflow. When `workflow/envs/snakemake-euler.yaml` changes, apply it by hand on a login node: recreate the environment, or install the changed lines into it. `make array-check` says whether the Slurm plugin in it is the one the profile needs.

### Moving the Slurm plugin pin

After a change on the fork, put the merge commit in `workflow/envs/snakemake-euler.yaml` and install it into the existing environment on a login node:

```
ssh euler
source /cluster/project/platt/$USER/miniforge3/bin/activate
conda activate /cluster/project/platt/$USER/envs/snakemake
pip install --force-reinstall --no-deps \
  "snakemake-executor-plugin-slurm @ git+https://github.com/imallona/snakemake-executor-plugin-slurm@c3f5e5849cc5c72edfb9e279ac6551f427b81569"
```

`--no-deps` is the part that matters. The plugin's metadata requires jobstep `>=0.6.0` and this environment pins 0.6.0 exactly, because 0.6.1 deletes `SLURM_MEM_PER_CPU` from the step environment and the job then asks for memory it does not hold. Without `--no-deps`, pip resolves that requirement and upgrades.

`--force-reinstall` is needed because pip sees the same version string for two different commits of the same git URL and would otherwise skip the install.

Then confirm, from the repository clone:

```
make array-check
```

It reads the installed source rather than a version string, so it verifies the environment rather than the pin. Recreating the environment from the yaml works too and is slower.


The clone goes on the group share rather than in `$HOME` for a practical reason more than a philosophical one. Snakemake writes `.snakemake/` inside the working directory, holding one metadata file per output plus a Slurm log per job, which is thousands of small files and grows with every rerun. `$HOME` allows 500,000 files in total and it is the tightest quota on the cluster, whereas the group share has used 6.1M of 50M. Conda environments are already kept out of `.snakemake/` by `conda-prefix`, so they are not the issue; the metadata is.

The other two reasons: it sits next to the data it produced, so `/cluster/project/platt/$USER/` holds the code, the fastq and the published results as one tree, and colleagues can read and rerun it, which a home directory does not allow.

`$HOME` is backed up nightly against the share's weekly, but that argues for nothing here: the code's real backup is the GitHub remote, and the commit is what makes a run reproducible.

Build the per rule environments once on the login node, because compute nodes reach the internet only through a shared, rate limited proxy:

```
module load eth_proxy
conda activate /cluster/project/platt/$USER/envs/snakemake
make euler-envs
```

## Shell setup

Personal shell configuration is not kept in this repository. Three things are worth knowing when writing your own `~/.bashrc` on Euler, because each one is a real failure rather than a preference.

Guard everything behind an interactive check, before anything can print:

```
case $- in
    *i*) ;;
      *) return ;;
esac
```

`.bashrc` is sourced by the non-interactive shell that scp, rsync and sftp open, and those protocols need a silent channel. Anything printed above that guard breaks file transfer with an error that never mentions `.bashrc`.

Exclude ETH hosts from the proxy:

```
export no_proxy="localhost,127.0.0.1,.ethz.ch"
export NO_PROXY="$no_proxy"
```

`eth_proxy` routes outbound traffic through a shared, rate limited proxy, and openBIS is an ETH host reachable directly. Without this the whole download would go through the proxy the documentation asks people not to hammer.

Do not export `TMPDIR` from the login shell. The SLURM executor plugin submits with `--export=ALL`, so whatever the login shell holds is pushed to every compute node, and an exported `$HOME/tmp` could override the node local directory Slurm creates. STAR temporaries would then be written over NFS into a 50 GB home quota. The plugin also refuses `--export` inside `slurm_extra`, so it cannot be undone per rule.

Euler reserves `/tmp` for the operating system, so the rules fall back to `$HOME/tmp` when `TMPDIR` is unset and create it if missing. That covers the login node rules without exporting anything. Inside a job Slurm sets `TMPDIR` to node local scratch and the fallback never applies.

`make euler-probe` reports which of the two a job actually got, by printing the filesystem type: a local type such as ext4 or xfs means Slurm set it, while nfs or lustre means the login value came through.

Do not run `conda init` and do not load modules. `conda init` activates the base environment in every shell including the ones batch jobs run in, putting conda's python ahead of everything on `PATH`. Modules loaded in `.bashrc` are inherited by jobs in ways that are hard to reconstruct afterwards. Activate on demand instead.

One Euler quirk if you set `LS_COLORS`: `dircolors -b` can return nothing, in which case assigning the variable leaves `ls` colouring only the extensions you listed and not directories. Fall back to an explicit `di=01;34:ln=01;36:ex=01;32` when `dircolors` comes back empty.

## Downloads, and where they run

### What went wrong

`localrules` run on the login node rather than being submitted to Slurm. The first version marked eleven rules local, including some that do real work: `download_genome` pipes a 900 MB download through `gzip --decompress` and writes 3.1 GB, and `download_dataset` opens an openBIS session per dataset.

A run then started dozens of openBIS downloads at once on a login node with 31 GB of RAM shared between ten users, and the shell became unusable.

`--local-cores 4` did not prevent it, neither in the profile nor passed explicitly on the command line. Snakemake accepted the flag and ignored it for these rules. The evidence is in the output directory: 52 dataset directories were created but only 19 had a `manifest.tsv`, which is written last, so dozens had started and few had finished.

One diagnostic detour is worth recording because it wasted time. The Snakemake log line `Execute 37 jobs...` was read as "37 running concurrently". It means "37 selected for this scheduling round". Sampling the process table during a later run showed only 2 downloads at that moment, which was taken as evidence that `--local-cores` worked. It did not; the sample caught a lull. Counting processes repeatedly, or counting finished manifests, is what settles this. A log line is not a measurement.

### The fix, in two parts

**Downloads are submitted to Slurm.** openBIS is inside the ETH network and Euler does not block outgoing connections to ETH hosts, the session token under `~/.pybis` is on shared home, and the destination is on shared scratch, so a compute node has everything a download needs. The login node is left alone and the transfers get real parallelism.

Only `resolve_datasets` stays local: one short query, writing one small table.

**Concurrency is capped with a resource rather than with cores.** `download_dataset` declares:

```
resources:
    openbis_slots=1,
```

and the run is given a budget:

```
--resources openbis_slots=6
```

Snakemake's scheduler adds up the resource across running jobs and will not start a job that would exceed the budget, so at most six downloads run at any time. This is the same mechanism as `--cores`, applied to a thing that is not cores. It works for submitted and local jobs alike, which is what makes it trustworthy after `--local-cores` proved not to be.

The Makefile passes it as `DL_RES`, from `LOCAL_DL`:

```
make euler-prototype LOCAL_DL=6
```

Raise it once the downloads are on compute nodes; the limits then are openBIS and bandwidth rather than one shared machine.

### The openBIS token in a batch job

Jobs never log in. `make openbis-login` is a one-off on the login node that writes `~/.pybis/openbis-gfb.ethz.ch.token`; `/cluster/home` is NFS and visible from every compute node, so a job reads the same file. `connect()` cannot prompt in a batch context and exits with a clear message instead.

Tokens expire, and a long run can outlive one. The failure is loud rather than silent: "the saved openBIS token for openbis-gfb.ethz.ch is no longer valid". Snakemake retries twice, then stops, and the run resumes after a fresh `make openbis-login` because completed datasets are skipped.

### Resuming

Downloads are idempotent. `manifest.tsv` is the rule's only output and is written after the transfer and after checking every expected file is present, so an interrupted dataset simply has no manifest and is redone. On a rerun, `already_complete()` compares each file against the byte size openBIS reports; intact files are skipped, truncated ones are fetched again.

Interrupting costs nothing but the partial dataset.

Once the manifests exist Snakemake stops there, so rerunning a download target checks nothing. `make euler-download-verify` forces every dataset job to run, which re-reads openBIS and refetches only files that are missing or the wrong size. `DRY=1` turns any download target into a dry run.

### Runtime

`download_dataset` asks for `45 * attempt` minutes rather than a flat limit. Most datasets are about 1.6 GB and transfer in under ten minutes, but the POOL-1532 top ups reach 5.5 GB. A short first attempt backfills into gaps on a full partition, and a timeout is retried with more room instead of failing the run.

## Running

```
sbatch slurm/01_prototype.sh                   # the 24 library priority subset
sbatch slurm/01_prototype.sh EULER_CORES=12    # one alignment at a time
sbatch slurm/02_full_run.sh                    # all 54
sbatch slurm/03_splicing_rerun.sh              # the splicing stage over existing BAMs
```

One job for the whole run. It unsets `TMPDIR`, loads `eth_proxy`, activates the snakemake environment and calls `make euler` at `EULER_CORES=128`, passing any argument through. It asks for 96 hours against a run that is 12 to 20 hours of work when the queue is empty; the margin is queueing, and the run resumes from where it stopped if the wall clock is reached anyway.

Before submitting anything it prints the plan and the number of `download_dataset` jobs in it, so a missing openBIS token shows up in the first minute rather than after the first alignment.

`02_full_run.sh` adds `FULL=1` and asks for 120 hours. It refuses to start on either of the two conditions that make a full run fail late: a `config/datasets.tsv` covering fewer than 54 libraries, and scratch holding more than `SCRATCH_CEILING_GB`, 1300 by default. Both print what to do. See "All 54 within 2.7 TB" above for why.

The downloads need no separate step. `download_dataset` is a rule like any other, so `align_all` alone plans 338 jobs for the priority subset, 200 of them downloads, and the scheduler interleaves them with the alignments: one library maps while the next is still transferring. `make euler-download` exists only to run the download subtree on its own, which is useful when you want the transfers finished before doing anything else.

Progress goes to `slurm/logs/sf3b1-<jobid>.out`. `squeue -u $USER` shows the driver and every job it has submitted.

Run `sbatch slurm/00_probe.sh` once before trusting any of this. It plans the DAG from inside a batch job, submits one child through the profile, and prints both the driver's `TMPDIR` and the one the child received. Three things are unverified until it has run: that conda comes up in a batch context, that Euler lets a batch job submit at all, and whether `--export=ALL` carries the driver's `TMPDIR` to the children. `01_prototype.sh` unsets `TMPDIR` either way, but the probe says whether that guard is load bearing or a no-op.

### On a login node instead

Snakemake can also run in the foreground on a login node, where it has to stay alive for the whole run. That means tmux. Note the login node, because reattaching needs that exact host and not the round robin alias.

```
ssh euler
hostname                 # for example eu-login-39, write it down
tmux new -s sf3b1
module load eth_proxy
source /cluster/project/platt/$USER/miniforge3/bin/activate
conda activate /cluster/project/platt/$USER/envs/snakemake
cd /cluster/project/platt/$USER/src/platt_prime_editing_total_rnaseq
make euler-dry           # check the plan
make euler               # submit
```

Detach with `ctrl-b d`. Reattach with:

```
ssh imallona@eu-login-39.euler.ethz.ch
tmux a -t sf3b1
```

`make euler` runs the 24 priority libraries. `make euler FULL=1` runs all 54.

## Copying results to the laptop

The ssh config multiplexes connections, so this reuses the open one and asks for nothing:

```
rsync -a --info=progress2 \
  euler:/cluster/project/platt/imallona/sf3b1/results/ ./results-euler/
```

## SSH

`~/.ssh/config` carries:

```
Host euler euler.ethz.ch
  HostName euler.ethz.ch
  User imallona
  IdentityFile ~/.ssh/id_rsa
  AddKeysToAgent yes
  ControlMaster auto
  ControlPath ~/.ssh/sockets/%C
  ControlPersist 12h
  ServerAliveInterval 60
  ServerAliveCountMax 30
  TCPKeepAlive yes
```

The three `Control*` lines are what stop repeated authentication: the first connection authenticates and every later `ssh`, `scp` or `rsync` rides the same socket for 12 hours. `ssh -O check euler` reports whether a master is alive, `ssh -O exit euler` drops it.

Euler is reachable only from inside the ETH network, so off site needs VPN first.
