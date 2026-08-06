# Euler runbook

Account `es_platt` (208 cores, 1584 GiB RAM, 2 GPUs). Login `ssh euler`.

## Storage, as measured on 2026-08-06

| Path | Quota | Used | Backed up | Purged |
|---|---|---|---|---|
| `$HOME` = `/cluster/home/imallona` | 50 GB, 500k files | 14 MB, 19 files | nightly, 90 d | no |
| `/cluster/project/platt` | 50 TB soft, 55 TB hard, 50M files | **40 TB (`df`), 43.7 TB (`lquota`), 6.1M files** | weekly, 90 d | no |
| `$SCRATCH` = `/cluster/scratch/imallona` | 2.7 TB, 1.5M files | empty | no | **older than 15 days** |
| `$TMPDIR` | 800 GB per node | n/a | no | at job end |

The two tools disagree slightly: `df -Th` reports 40 TB used and 11 TB free, `lquota` reports 43.69 TB against the 50 TB soft quota. They count differently, so take the headroom as somewhere between 6 and 11 TB. The share sits at about 80 percent either way, so this analysis should not be careless with it.

Check before starting a run, since the share is shared:

```
lquota /cluster/project/platt
df -Th | grep platt
```

There is no `/cluster/work/platt`. The group share is `/cluster/project/platt`.

### Naming

| Path | Euler calls it | Technology | Notes |
|---|---|---|---|
| `/cluster/scratch/$USER` | personal scratch, `$SCRATCH` | Lustre | fast for large sequential files, poor at many small ones |
| `/cluster/project/platt` | project storage | NetApp | group share, backed up, copes with small files |
| `$TMPDIR` | local scratch | node disk | inside one job only |

Scratch is the Lustre filesystem, project storage is not. Lustre suits this workflow: the reads and writes are large and sequential, which is what it is built for.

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

### Space needed

Measured from openBIS, not estimated. The peak column assumes the concatenated fastq exist at the same time as the originals, which they do while the alignments run.

| | fastq | +concat | BAM | reference | bigwig | peak |
|---|---|---|---|---|---|---|
| prototype, K700E and chr10, 6 libraries | 162 | 162 | 67 | 70 | 19 | **481 GB** |
| priority subset, 24 libraries | 604 | 604 | 248 | 70 | 72 | **1598 GB** |
| all 54 | 1370 | 1370 | 562 | 70 | 164 | **3537 GB** |

Personal scratch is 2.7 TB, so the prototype and the priority subset fit and **all 54 does not**. Running the full set needs either the fastq on project storage instead, or the libraries processed in two batches with `make publish` and a clean up between them.

### Temporary files, and why they are not in $TMPDIR

`$TMPDIR` is deleted when the job that owns it exits, so it can only hold files produced and consumed inside one job. Two things here cross a job boundary: the concatenated per pool fastq, written by `pool_fastq` and read by both STAR passes, and the per pool BAM, written by `star_pass2` and read by `merge_bam`. Those need a shared filesystem, which is what `paths.scratch` is for. Snakemake marks them `temp()` and deletes them as soon as their last reader finishes.

What does use `$TMPDIR` is each tool's own scratch: STAR's `--outTmpDir` and FastQC's `--dir`. Those never leave the job.

### Publishing

Scratch deletes files older than 15 days, so the outputs worth keeping are copied to project storage when a run finishes:

```
make publish
```

That copies coverage, reports, QC tables, the track hub, the pooled junction summary and the logs into `/cluster/project/platt/imallona/sf3b1/published`. The BAMs are deliberately left behind: they are reproducible from the archived fastq and would add 248 GB or 562 GB to a share that is already 80 percent full.

## Modules

No stack is needed, and loading one is more likely to break conda than help it.

Euler's module system is a hierarchy: `module load stack/2024-06` sets a compiler, and only then do scientific packages appear. That gives centrally built software on a consistent toolchain. A miniforge installation brings its own python and libraries and wants none of it. A `python` or `gcc` from a module sits ahead of conda's in `PATH` and `LD_LIBRARY_PATH`, which produces import errors that look like conda bugs.

The rule: activate conda, load nothing else, with one exception.

`module load eth_proxy` is needed wherever something reaches the internet, which is the openBIS download, the GENCODE fetch, and creating conda environments. It is standalone and needs no stack. Nothing else in the workflow touches the network.

The lab cluster-tips page suggests `source /cluster/apps/local/env2lmod.sh`. That switched between the old and new software stacks and predates the move to Ubuntu and the `stack/*` hierarchy. It is not needed.

## The SLURM executor plugin

The workflow submits through `snakemake-executor-plugin-slurm`, selected by `executor: slurm` in `profiles/euler/config.yaml` and pinned in `workflow/envs/snakemake-euler.yaml`:

```
snakemake=9.25.1
snakemake-executor-plugin-slurm=2.7.1
snakemake-executor-plugin-slurm-jobstep=0.6.1
```

The plugin turns each rule's `threads`, `mem_mb_per_cpu` and `runtime` into `--cpus-per-task`, `--mem-per-cpu` and `--time`. Three Euler specifics:

Euler documents `--mem-per-cpu` and not `--mem`, and Slurm treats them as mutually exclusive. The rules set `mem_mb_per_cpu` only. It is per core, so 4000 with `threads: 12` asks for 48 GB.

`--tmp` requests node local scratch in MB per node, and the plugin has no resource that maps to it, so it goes through `slurm_extra` per rule in the profile: 80 GB for the second STAR pass, 60 GB for the first, 50 GB for the index builds, 20 GB for bigwigs. Slurm reserves none by default, so a job writing large temporaries without asking dies partway.

The jobstep pin is load bearing. The bioconda recipe for the plugin requests jobstep `>=0.4.0,<0.5.0` while the plugin's own code requires `>=0.6.0`. The ranges do not overlap, and conda resolves the broken pair without complaint.

### Default partition, unresolved

`sinfo -o %P` reports **`ultramem.bulk*`**, so that is the cluster default. This matters because the plugin falls back to the starred partition when no `slurm_partition` resource is set, and `ultramem` nodes are scarce and bought by specific shareholders while `.bulk` is the lowest priority queue.

Euler's own documentation says not to choose a partition, because Slurm inspects a job's requirements and routes it. Those two statements conflict, and which wins has not been tested here.

Before submitting a real run, submit one trivial job through the profile and check where it landed:

```
squeue -u $USER -o "%.18i %.30j %.20P %.8T"
```

If it shows `ultramem.bulk`, the profile needs an explicit `slurm_partition` in `default-resources`, or `--slurm-no-account` style handling, rather than being left unset.

## Node local scratch

`$TMPDIR` is a directory on the compute node's own disk, created by Slurm and deleted when the job ends.

The rules use it narrowly: STAR writes its own temporary directory there with `--outTmpDir`, and FastQC uses it with `--dir`. Inputs and outputs are read and written straight to project storage.

Copying inputs to `$TMPDIR`, working locally and copying results back is worth doing when a job does small or random I/O. This pipeline reads and writes large files sequentially, so the copy would cost a full extra read and write of every BAM for no gain. Every `/cluster` path is visible from every compute node, so nothing needs staging to be reachable.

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

`localrules` run on the login node rather than being submitted to Slurm. The first version marked eleven rules local, including some that do real work: `download_genome` pipes a 900 MB download through `gzip --decompress` and writes 3.1 GB, `pool_fastq` concatenates hundreds of gigabytes of fastq, and `download_dataset` opens an openBIS session per dataset.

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

Snakemake runs on the login node and submits jobs, so it has to stay alive for the whole run. That means tmux. Note the login node, because reattaching needs that exact host and not the round robin alias.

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
