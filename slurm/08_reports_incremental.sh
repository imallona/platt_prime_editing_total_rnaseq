#!/bin/bash
# Every report over the alignments already on scratch, building only what is
# missing or older than its inputs. 04 with no forced rules.
#
#   sbatch slurm/08_reports_incremental.sh
#   export GH_TOKEN=... && sbatch --export=ALL slurm/08_reports_incremental.sh
#
# The targets are those of 04: the splicing, expression, coverage, single cell,
# literature and structure arms and the index over them. FULL=1 passes
# priority_only=false, so the literature rules read every edit; without it the
# sharing and embedding tables cover the four priority edits and the controls.
# Nothing is forced, so a tree that is up to date plans no job and the run
# ends at once. A rule that has to rerun after a script edit is forced from
# the command line instead:
#
#   sbatch slurm/08_reports_incremental.sh FORCE=sample_embedding
#
# The token is only needed when the umbrella tables are absent and are fetched
# over the https API, as in 04.
#
# Four cores and 12 hours: it submits and waits over the jobs that are missing.
#SBATCH --job-name=sf3b1-reports-incremental
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=4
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

# Rule names, not paths. config.euler.yaml moves results/ to scratch, so a
# literal results/... target matches no rule. tests/test_slurm_scripts.py plans
# this list.
TARGETS="splicing_all sashimi_all expression_all coverage_all single_cell_all literature_all structure_all reports_index"

args=(FULL=1 EULER_CORES=128 "TARGETS=$TARGETS" "$@")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== single cell inputs ==================="
read -r how present < <(python3 workflow/scripts/umbrella_state.py)
if [ "$present" = "yes" ]; then
    echo "  ok      umbrella metadata already on scratch, no fetch"
elif [ "$how" = "api" ] && [ -z "${GH_TOKEN:-}${GITHUB_TOKEN:-}" ]; then
    echo "  MISSING the umbrella tables, and no GH_TOKEN to fetch them with"
    echo
    echo "Either export a token and submit with --export=ALL, or put the two"
    echo "files where fetch_umbrella_metadata would write them. Their path and"
    echo "sha256 are in config/config.yaml under umbrella_metadata."
    exit 1
else
    echo "  ok      umbrella metadata will be fetched over $how"
fi
missing=0
for path in \
    /cluster/project/platt/rick_melanie/output_notebooks/cnmf_module_analysis_d4d6d9/cnmf/usage.k_15.dt_0_35.tsv \
    /cluster/project/platt/rick_melanie/output_notebooks/cnmf_module_analysis_d4d6d9/cnmf/top_genes.k_15.dt_0_35.tsv \
    /cluster/project/platt/rick_melanie/output/crispr_d6/assignments/output.assignments.tsv \
    /cluster/project/platt/rick_melanie/metadata/pegRNA_names.csv \
    /cluster/project/platt/rick_melanie/output_notebooks/3_perturbation_effect_analysis/combined_moi1_with_mixscape_annotations.h5ad
do
    if [ -r "$path" ]; then
        echo "  ok      $path"
    else
        echo "  MISSING $path"
        missing=$((missing + 1))
    fi
done
if [ "$missing" != "0" ]; then
    echo
    echo "$missing single cell inputs are unreadable. Check the paths in"
    echo "config/config.euler.yaml, or drop single_cell_all from TARGETS."
    exit 1
fi

echo
echo "=================== array dispatch ==================="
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
        echo "This script builds the reports over existing BAMs. Use"
        echo "  sbatch slurm/02_full_run.sh"
        exit 1
    fi
done
echo
echo "no alignment jobs planned, the BAMs are in place"

# The literature rules have to see every edit. The plan prints the config it
# runs under, and a plan without priority_only=false is the four edit run.
# Herestring, not a pipe: under pipefail, grep -q exits at the first match and
# the writer is killed by SIGPIPE, so a matching plan returns 141.
if ! grep -q "priority_only=false" <<< "$plan"; then
    echo
    echo "priority_only=false is not in the plan; FULL=1 was not passed through"
    exit 1
fi
echo "priority_only=false is set, the literature rules read every edit"

if grep -q "Nothing to be done" <<< "$plan"; then
    echo
    echo "every target is up to date, nothing to run, $(date -Is)"
    exit 0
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
