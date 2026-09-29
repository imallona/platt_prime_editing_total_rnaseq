#!/bin/bash
# Everything the reports rest on, over the alignments already on scratch, plus
# the three arms added on 2026-08-25: the cryptic 3 prime acceptor report, the
# single cell one, and the reanalysis of the uveal melanoma and CLL data.
#
#   sbatch slurm/04_reports_single_cell_and_literature.sh
#
# 03 covers the splicing stage alone and predates all three arms. This is 03
# plus single_cell_all and literature_all. Use 02 when the alignments are not on
# scratch.
#
# The two tables Ab reported live in the umbrella repository, which is private.
# fetch_umbrella_metadata takes them at the commit pinned in config/config.yaml
# and checks their sha256. It reads them over https, because a compute node
# reaches the internet through eth_proxy and ssh to github.com is refused there.
# That needs a token until the repository is public:
#
#   export GH_TOKEN=...
#   sbatch --export=ALL slurm/04_reports_single_cell_and_literature.sh
#
# The conda environments are built by snakemake before it executes anything, so
# anndata.yaml, liftover.yaml and the ggseqlogo addition need no separate step.
#
# literature_all downloads about 1.5 GB from EBI and Springer on first use, so
# the compute nodes need eth_proxy, which is loaded below.
#
# Four cores and 24 hours: it submits and waits over a few hundred short jobs.
#SBATCH --job-name=sf3b1-reports
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail
# Child jobs are submitted with --export=ALL, so an inherited TMPDIR would point
# them at another node's local disk.
unset TMPDIR
# The sashimi and anndata environments are built from conda on first use.
module load eth_proxy
CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"
cd "${SLURM_SUBMIT_DIR:-$PWD}"

# Rule names, not paths. config.euler.yaml moves results/ to scratch, so a
# literal results/... target matches no rule. tests/test_slurm_scripts.py plans
# this list. splicing_all carries the cryptic acceptor report, single_cell_all
# the cNMF one, literature_all the cohort report with the sample embedding, and
# structure_all the two structure reports, so the index links every arm.
TARGETS="splicing_all sashimi_all expression_all coverage_all single_cell_all literature_all structure_all reports_index"

# The profile reruns on mtime and a script is not a declared input, so an edited
# script requeues nothing. Every rule here reruns because its inputs are rebuilt,
# except the hub, whose inputs are the unchanged bigwigs.
# cnmf_usage is forced because its column names changed on 2026-08-26 and a
# script edit is not a rerun trigger under --rerun-triggers mtime. It is a join
# over two small tables, so forcing it costs seconds.
args=(FULL=1 EULER_CORES=128 "FORCE=ucsc_track_hub cnmf_usage" "TARGETS=$TARGETS")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

echo
echo "=================== single cell inputs ==================="
# Named one by one rather than counted, so a missing file says which. The
# workflow drops single_cell_all when a path is unset, which would leave the
# cNMF report silently unbuilt after a run that looked clean.
# The umbrella tables are the fetch rule's outputs, so a copy already on
# scratch means the rule never runs and no token is wanted. Only ask for one
# when they are absent and the route is the https API.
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
        echo "This script reruns the reports over existing BAMs. Use"
        echo "  sbatch slurm/02_full_run.sh"
        exit 1
    fi
done
echo
echo "no alignment jobs planned, the BAMs are in place"

# The two new reports are the reason this script exists, so a plan without them
# is a configuration fault rather than an up to date tree.
for rule in cryptic_acceptor_report cnmf_program_report cohort_report sample_embedding \
            sf3b1_structure_report sf3b1_mutant_structures_report; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" = "0" ]; then
        echo
        echo "$rule is not in the plan. Either it has already been built, or"
        echo "its enabled flag or its paths are unset in config/config.yaml"
        echo "or config/config.euler.yaml."
    fi
done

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
