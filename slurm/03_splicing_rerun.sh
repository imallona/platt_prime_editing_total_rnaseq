#!/bin/bash
# The splicing stage rebuilt on the shared event set, over the alignments the
# last full run left behind. Also the first run with array submission.
#
#   sbatch slurm/03_splicing_rerun.sh
#
# No arguments. FULL=1 and the target list are fixed here because both have to
# match the last run: a subset would change the inputs of
# filter_pass1_junctions, invalidate the pass two index and realign all 54.
#
# It rebuilds rMATS from the prep step up, the splicing and expression reports,
# the sashimi figures, questions.html and the track hub. ADR 0007 and ADR 0008.
# It leaves the alignments, the coverage tracks, the IGV slices and the QC
# reports alone, and refuses if the plan contains alignment jobs.
#
# Four cores and 24 hours: it submits and waits over a few hundred short jobs.
#
#SBATCH --job-name=sf3b1-splicing
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail

# Child jobs are submitted with --export=ALL, so an inherited TMPDIR would point
# them at another node's local disk.
unset TMPDIR

# The sashimi environment is built from bioconda on first use.
module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"

source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

# Rule names, not paths. config.euler.yaml moves results/ to scratch, so a
# literal results/... target matches no rule. tests/test_slurm_scripts.py plans
# this list.
TARGETS="splicing_all sashimi_all expression_all coverage_all"

# The profile reruns on mtime and a script is not a declared input, so an edited
# script requeues nothing. Every rule here reruns because its inputs are rebuilt,
# except the hub, whose inputs are the unchanged bigwigs.
args=(FULL=1 EULER_CORES=128 FORCE=ucsc_track_hub "TARGETS=$TARGETS")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== array dispatch ==================="
# `make euler` checks this too. First here, so a wrong environment costs seconds.
make array-check

echo
echo "=================== the plan ==================="
if ! plan=$(make euler-dry "${args[@]}" 2>&1); then
    printf '%s\n' "$plan" | tail -30
    echo "the plan could not be built"
    exit 1
fi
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
