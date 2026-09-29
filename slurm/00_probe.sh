#!/bin/bash
# Step 0 of a run on Euler: check the cluster behaves the way the driver script
# assumes. Costs one short job and settles three unknowns. Run it once per
# cluster, and again after a Slurm or plugin upgrade.
#
#   sbatch slurm/00_probe.sh
#
# Answers three things that only a real batch job can answer.
#
# 1. Does the environment come up inside a batch job: conda activates, the
#    config parses, the DAG builds. `make euler-dry` settles that.
# 2. May a batch job submit to Slurm on Euler. `make euler-probe` submits one
#    real child job; if that is refused, the driver design does not work at all
#    and everything has to go back on a login node.
# 3. Does this job's TMPDIR reach the child through the plugin's --export=ALL.
#    TMPDIR is deliberately NOT unset here, which is the case 01_prototype.sh
#    guards against. The child prints its own TMPDIR and the filesystem: a local
#    type means Slurm set it per job and the guard is a no-op, lustre or nfs
#    means the value below came through and the guard is doing real work.
#
#SBATCH --job-name=sf3b1-probe
#SBATCH --time=00:45:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out

set -euo pipefail

module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

echo "=================== the driver's own environment ==================="
echo "host       $(hostname)"
echo "job id     ${SLURM_JOB_ID:-none}"
echo "TMPDIR     ${TMPDIR:-unset}"
echo "filesystem $(df -TP "${TMPDIR:-$HOME/tmp}" 2>/dev/null | tail -1 | awk '{print $2}')"
echo "snakemake  $(snakemake --version)"
echo

echo "=================== 1. can it plan from here ==================="
make euler-dry | tail -25
echo

echo "=================== 2. and 3. can it submit, and what does the child get ==================="
# TMPDIR is left as Slurm set it for this job. Compare the value the child
# reports against the one printed above.
make euler-probe

echo
echo "If the child reports the same TMPDIR as the driver, the unset in"
echo "slurm/01_prototype.sh is required. If it reports its own node local path,"
echo "the unset is harmless and stays as a guard."
