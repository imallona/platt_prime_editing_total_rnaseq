#!/bin/bash
# The first pass: the 24 priority libraries, aligned, quantified and reported.
# One batch job holds snakemake, which submits every rule as its own Slurm job
# and waits. Nothing runs on a login node.
#
#   sbatch slurm/01_prototype.sh
#   sbatch slurm/01_prototype.sh EULER_CORES=12
#
# Nothing has to be run first. config/datasets.tsv is committed and covers these
# 24 libraries, and the conda environments are built by the driver before it
# submits anything. On a cluster this has never run on, `sbatch slurm/00_probe.sh`
# once and `make euler-envs` on a login node save a queue full of failures.
#
# Anything given on the command line is passed to make, so RMATS=0 and
# FORCE="rule ..." work here too.
#
# This is not `make euler-prototype`, which is the six library K700E and chr10
# subset. All 54 libraries get their own script once this one has run clean.
#
# The downloads are part of the DAG, so this fetches whatever fastq are missing
# and then aligns. The fastq are temp(): Snakemake deletes each dataset once the
# alignments have read it, and re-downloads it if a later run needs it again.
#
# EULER_CORES=128 runs ten 12 thread alignments at a time. Measured to work on
# this share, and it leaves 80 of the 208 cores for the rest of the group.
#
#SBATCH --job-name=sf3b1
#SBATCH --time=96:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
# SIGTERM to this shell 5 minutes before the wall clock, so snakemake can finish
# writing its metadata instead of being killed mid-write and leaving a lock.
#SBATCH --signal=B:TERM@300

set -euo pipefail

# Slurm points TMPDIR at this node's local disk. The executor plugin submits
# every child job with --export=ALL, so an inherited value would send them to a
# path belonging to another node.
unset TMPDIR

# openBIS and the GENCODE download go through the ETH proxy.
module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

args=("$@")
if ! grep -q '^EULER_CORES=' <<< "$(printf '%s\n' "$@")"; then
    args+=(EULER_CORES=128)
fi

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== the plan ==================="
# euler-dry, not EXTRA="-n". EXTRA carries the --config that FULL=1 and RMATS=0
# set, and a command line assignment would replace it.
plan=$(make euler-dry "${args[@]}")
printf '%s\n' "$plan" | tail -40

downloads=$(printf '%s\n' "$plan" | grep -cE '^download_dataset[[:space:]]' || true)
echo
echo "download_dataset jobs planned: $downloads"
if [ "$downloads" != "0" ]; then
    echo "openBIS is needed. The token from 'make openbis-login' is read from"
    echo "~/.pybis on shared home; an expired one fails every download job."
fi

echo
echo "=================== the run ==================="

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
