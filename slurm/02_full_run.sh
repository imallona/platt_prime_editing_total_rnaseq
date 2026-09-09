#!/bin/bash
# All 54 libraries. One batch job holds snakemake, which submits every rule as
# its own Slurm job and waits.
#
# On a login node first, in this order. conda is not on PATH there, and the
# Makefile falls back to $HOME/miniconda3, which does not exist on Euler, so the
# base has to be sourced. The targets activate the openbis environment
# themselves; no environment is activated by hand.
#
#   module load eth_proxy
#   source /cluster/project/platt/$USER/miniforge3/bin/activate
#   make openbis-login                 # interactive, saves a token to ~/.pybis
#   make datasets FULL=1               # resolves the 30 missing libraries
#   git add config/datasets.tsv && git commit
#   rm -rf /cluster/scratch/$USER/sf3b1/results/align/merged/
#
# Then:
#
#   sbatch slurm/02_full_run.sh
#   sbatch slurm/02_full_run.sh EULER_CORES=64
#
# The two steps that are not obvious are checked below and stop the job rather
# than failing fifteen hours in.
#
# config/datasets.tsv has to cover all 54 libraries. The committed table holds
# the priority 24, and the checkpoint that builds it is ancient() so a run never
# refreshes it. It also needs an openBIS session, which is interactive, so a
# batch job cannot do it either way.
#
# Scratch has to be near empty. The fastq total 1370 GB and the BAMs 1320 GB
# against a 2700 GB quota that cluster support confirmed is fixed. They fit
# because they do not coexist: Snakemake releases each library's fastq once its
# second pass and fastqc are done. Starting with the previous run's BAMs still
# on disk spends 582 GB of the headroom that leaves no margin. Those BAMs are
# rebuilt here anyway, against an index pooled over all 54 libraries.
#
# Keep resources/openbis and results/align/pass1. The fastq are 604 GB this run
# needs, and the pass1 junction tables are per library, so the 24 already there
# are reused and only 30 first passes remain.
#
#SBATCH --job-name=sf3b1-full
#SBATCH --time=120:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail

# The executor plugin submits child jobs with --export=ALL, so an inherited
# value would point them at a path belonging to another node.
unset TMPDIR

module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

# profile.d/conda.sh, not bin/activate: sourcing a script with no arguments
# passes it the caller's positional parameters, so `sbatch 02_full_run.sh
# FORCE=rmats_run` reached conda as the name of an environment to activate and
# the job died in 12 seconds.
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

args=(FULL=1 "$@")
if ! grep -q '^EULER_CORES=' <<< "$(printf '%s\n' "$@")"; then
    args+=(EULER_CORES=128)
fi

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

libraries=$(tail -n +2 config/datasets.tsv | cut -f1 | sort -u | wc -l)
echo "config/datasets.tsv covers $libraries libraries"
if [ "$libraries" -lt 54 ]; then
    echo "resolve the rest first: make openbis-login && make datasets FULL=1"
    exit 1
fi

# lquota prints decimal GB or TB. SCRATCH_CEILING_GB is the used figure above
# which the run has no margin left; raise it only with a reason.
SCRATCH_CEILING_GB="${SCRATCH_CEILING_GB:-1300}"
read -r used unit < <(lquota "/cluster/scratch/$USER" \
    | awk -F'|' '$3 ~ /space/ {print $4}' | awk '{print $1, $2}')
case "$unit" in
    TB) used_gb=$(echo "$used * 1000" | bc) ;;
    GB) used_gb=$used ;;
    *)  used_gb=0 ;;
esac
echo "scratch holds $used $unit"
if [ "$(echo "$used_gb > $SCRATCH_CEILING_GB" | bc)" = "1" ]; then
    echo "over the $SCRATCH_CEILING_GB GB ceiling. Delete the previous run's"
    echo "merged BAMs, which this run rebuilds against the 54 library index:"
    echo "  rm -rf /cluster/scratch/$USER/sf3b1/results/align/merged/"
    exit 1
fi

echo
echo "=================== the plan ==================="
# euler-dry, not EXTRA="-n". EXTRA carries the --config that FULL=1 sets, and a
# command line assignment would replace it, planning the wrong library set.
plan=$(make euler-dry "${args[@]}")
printf '%s\n' "$plan" | tail -40

downloads=$(printf '%s\n' "$plan" | grep -cE '^download_dataset[[:space:]]' || true)
echo
echo "download_dataset jobs planned: $downloads"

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
