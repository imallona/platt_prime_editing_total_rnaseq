#!/bin/bash
# Render the assembled and agreed figures and the report index again, after the gene
# concordance tables they read, and nothing else.
#
#   sbatch slurm/10_render_figures.sh
#   ALSO="edit_features gene_concordance_report" sbatch slurm/10_render_figures.sh
#
# ALSO names rules downstream of the concordance that its new output puts out
# of date; they are allowed in the plan and nothing else is. RULES names rules
# with wildcards, which cannot be targets but may run:
#
#   ALSO="edit_features" RULES="mofa mofa_report" sbatch slurm/10_render_figures.sh
#
# Both rules are forced. ALLOWED keeps other rules out. --allowed-rules does
# not prune a plan with checkpoints, so the job stops if the plan names any
# other rule.
#SBATCH --job-name=sf3b1-render-figures
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail
# Child jobs are submitted with --export=ALL, so an inherited TMPDIR would point
# them at another node's local disk.
unset TMPDIR
module load eth_proxy
CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"
export CONDA_BASE SNAKEMAKE_ENV
cd "${SLURM_SUBMIT_DIR:-$PWD}"

TARGETS="gene_concordance assembled_figures agreed_figures reports_index ${ALSO:-}"
FORCED="assembled_figures agreed_figures reports_index"

RUNNABLE="$TARGETS ${RULES:-}"

args=(FULL=1 EULER_CORES=8 "TARGETS=$TARGETS" "ALLOWED=$RUNNABLE" "FORCE=$FORCED" "$@")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== the plan ==================="
if ! plan=$(make euler-dry "${args[@]}" 2>&1); then
    printf '%s\n' "$plan" | tail -30
    echo "the plan could not be built"
    exit 1
fi
printf '%s\n' "$plan" | tail -30

# The rule names of the first job stats table, which ends at a blank line.
allowed=$(tr ' ' '\n' <<< "$RUNNABLE total" | grep -v '^$' | paste -sd'|')
others=$(awk '/^Job stats:/{f=1; next} f && NF == 0 {exit} f && $2 ~ /^[0-9]+$/ {print $1}' <<< "$plan" |
    grep -vxE "$allowed" || true)
if [ -n "$others" ]; then
    echo
    echo "the plan runs more than the concordance, the figures and the index:"
    printf '  %s\n' $others
    exit 1
fi
echo
echo "only the concordance, the figures and the index are planned"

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
