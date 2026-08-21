#!/bin/bash
# The splicing stage rebuilt on the shared event set, over the alignments the
# last full run left behind. Also the first run with array submission.
#
#   sbatch slurm/03_splicing_rerun.sh
#
# Nothing is passed on the command line. FULL=1 and the target list are fixed
# here, because both have to match the last run: a subset would change the
# inputs of filter_pass1_junctions, invalidate the pass two index and realign
# all 54 libraries to produce the same BAMs.
#
# What it rebuilds and why, ADR 0007 and ADR 0008:
#
#   rmats_prep        one splicing graph per library, read once instead of once
#                     per contrast
#   rmats_event_set   one discovery pass over all libraries, so every contrast
#                     is quantified against the same events
#   rmats_run         every contrast again, with --fixed-event-set and
#                     --allow-clipping
#   the reports       the FDR is recomputed after the coverage filter, so every
#                     count changes
#   sashimi           new, rmats2sashimiplot over the literature genes and the
#                     strongest events
#   questions.html    the answers of 2026-08-19 and the summary figure
#   hub_check         hubCheck over the track hub, whose bigDataUrl were wrong
#
# It refuses if the plan contains alignment jobs. That means the merged BAMs are
# gone from scratch and this is a full run rather than a rerun; use
# slurm/02_full_run.sh instead, which is sized for it.
#
# Four cores and 24 hours: this submits and waits, and the work is a few hundred
# short jobs rather than 54 alignments.
#
#SBATCH --job-name=sf3b1-splicing
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail

# Slurm points TMPDIR at this node's local disk. The executor plugin submits
# every child job with --export=ALL, so an inherited value would send them to a
# path belonging to another node.
unset TMPDIR

# The sashimi environment installs rmats2sashimiplot from bioconda on first use.
module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

source "$CONDA_BASE/bin/activate"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

targets="splicing_all sashimi_all results/reports/questions.html"
targets="$targets results/reports/integration.html results/hub/hubCheck.txt"
args=(FULL=1 EULER_CORES=128 "TARGETS=$targets")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== array dispatch ==================="
# The released Slurm plugin runs every task of an array chunk with the chunk's
# first job's command, and fails on timing rather than with a message. `make
# euler` checks this too; here it is first, so a wrong environment costs seconds.
make array-check

echo
echo "=================== the plan ==================="
plan=$(make euler-dry "${args[@]}")
printf '%s\n' "$plan" | tail -40

for rule in star_pass1 star_pass2 merge_bam download_dataset; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" != "0" ]; then
        echo
        echo "$rule is in the plan, so the alignments are not on scratch."
        echo "This script reruns the splicing stage over existing BAMs. Use"
        echo "  sbatch slurm/02_full_run.sh"
        exit 1
    fi
done
echo
echo "no alignment jobs planned, the BAMs are in place"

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
