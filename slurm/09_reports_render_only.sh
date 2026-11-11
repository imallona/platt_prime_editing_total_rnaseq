#!/bin/bash
# Render the reports again over the tables already in project storage.
#
#   sbatch slurm/09_reports_render_only.sh
#
# For a change in report text or figures when scratch has been purged. 08 asks
# for the whole arms, and with the BAMs gone its plan reaches back to the
# alignments. Here each report rule is planned alone with ALLOWED set to that
# rule, so snakemake may run nothing else. A report with an input that is
# missing is skipped and named; the others and the index are rendered. With
# --rerun-triggers mtime a report runs when its Rmd or a table is newer than
# its html.
#
# mofa_report has a wildcard and cannot be named as a target. It is built by
# 08 with TARGETS=expression_all.
#
# Two cores and four hours: it submits and waits over at most 17 short jobs.
#SBATCH --job-name=sf3b1-reports-render
#SBATCH --time=04:00:00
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
cd "${SLURM_SUBMIT_DIR:-$PWD}"

REPORT_RULES="${REPORT_RULES:-qc_report sashimi_report rmats_report rmats_sharing_report \
splicing_calibration_report cryptic_acceptor_report edger_dge integration_report \
questions_report expression_splicing_report cohort_report gene_concordance_report \
cnmf_program_report sf3b1_structure_report sf3b1_mutant_structures_report assembled_figures agreed_figures}"

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"

echo
echo "=================== one plan per report ==================="
runnable=""
for rule in $REPORT_RULES; do
    if plan=$(make euler-dry FULL=1 "TARGETS=$rule" "ALLOWED=$rule" 2>&1); then
        if grep -q "Nothing to be done" <<< "$plan"; then
            echo "  current $rule"
        else
            echo "  render  $rule"
            runnable="$runnable $rule"
        fi
    else
        echo "  SKIPPED $rule"
        grep -E -A8 "MissingInput|Error|Exception" <<< "$plan" | head -12 | sed 's/^/          /'
    fi
done

if [ -z "$runnable" ]; then
    echo
    echo "no report to render, $(date -Is)"
    exit 0
fi

echo
echo "=================== the run ==================="
targets="$runnable reports_index"

# --signal reaches this shell, not the child, so the trap forwards it.
terminate() {
    echo "wall clock approaching, stopping snakemake"
    kill -TERM "$child" 2>/dev/null || true
    wait "$child"
}
trap terminate TERM

make euler FULL=1 EULER_CORES=32 "TARGETS=$targets" "ALLOWED=$targets" &
child=$!
wait "$child"
status=$?

echo "finished with status $status, $(date -Is)"
exit "$status"
