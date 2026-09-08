# Running on a Slurm cluster

The workflow submits through the Snakemake Slurm executor plugin, selected by the profile under `profiles/`. Every rule runs in its own conda environment from `workflow/envs/`, which Snakemake creates before the first job. The driver environment `workflow/envs/snakemake-euler.yaml` is created by hand, and `make array-check` refuses to submit while the installed plugin carries either of the array submission defects of ADR 0001 and ADR 0012.

The sbatch entry points under `slurm/` each run one stage in a single batch job: `00_probe.sh` checks that a batch job can submit, `01_prototype.sh` runs the priority subset, `07_full_rerun_durable.sh` runs all 54 libraries, `08_reports_incremental.sh` rebuilds only the missing reports. `make help` lists the targets they call and `make euler-dry` plans without submitting.

Outputs are split between a durable root and a scratch root. `paths.durable_paths` names the subtrees that go to the durable root, `paths.results` holds the rest, and one function in the Snakefile routes every output path against that list. The durable subtrees are enough to rebuild every report; the alignments and the fastq are regenerable. ADR 0027.
