#!/bin/bash
# Step 1 of a run on Euler, and the only one needed for a rerun. One batch job
# holds snakemake, which submits every rule as its own Slurm job and waits.
# Nothing runs on a login node.
#
#   sbatch slurm/01_run.sh              # all 54 libraries
#   sbatch slurm/01_run.sh FULL=          # the 24 library first pass subset
#
# All 54 is the default here. The priority subset is the first pass the lab
# asked for and is now the narrower case, so it has to be asked for.
#
# Anything given on the command line is passed to make, so RMATS=0,
# EULER_CORES=N and FORCE="rule ..." all work.
#
# The downloads are part of the DAG, so this fetches whatever fastq are missing
# and then aligns. The fastq are temp(): Snakemake deletes each dataset once the
# alignments have read it, and re-downloads it if a later run needs it again.
#
#SBATCH --job-name=sf3b1
#SBATCH --time=120:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
# SIGTERM to this shell 5 minutes before the wall clock, so snakemake can finish
# writing its metadata instead of being killed mid-write and leaving a lock.
#SBATCH --signal=B:TERM@300

set -euo pipefail

# Slurm points TMPDIR at this node's local disk. The executor plugin submits
# every child job with --export=ALL, so an inherited value would send them to a
# path belonging to another node. Whether Slurm's prolog overrides it anyway is
# what slurm/00_probe.sh measures; unsetting is correct under either answer.
unset TMPDIR

# openBIS and the GENCODE download go through the ETH proxy.
module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

source "$CONDA_BASE/bin/activate"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

# FULL=1 unless the caller said otherwise, including FULL= for the subset.
args=("$@")
if ! printf '%s\n' "$@" | grep -q '^FULL='; then
    args+=(FULL=1)
fi

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

# --signal reaches this shell, not the child, so the trap forwards it.
terminate() {
    echo "wall clock approaching, stopping snakemake"
    kill -TERM "$child" 2>/dev/null || true
    wait "$child"
}
trap terminate TERM

make euler "${args[@]}" &
child=$!
wait "$child"
status=$?

echo "finished with status $status, $(date -Is)"
exit "$status"
