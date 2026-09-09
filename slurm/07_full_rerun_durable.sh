#!/bin/bash
# The whole workflow from the fastq download, with outputs split across scratch
# and project storage. One batch job holds snakemake, which submits every rule
# as its own Slurm job, arrays where the plugin groups them, and waits.
#
# What lands where is paths.durable_paths in config/config.euler.yaml: the
# tables, reports, hub and rMATS output go to project storage and survive the
# 15 day purge; BAMs, coverage and rMATS prep go to scratch. ADR 0027. Nothing
# is copied afterwards and `make publish` no longer exists.
#
# On a login node first:
#
#   module load eth_proxy
#   source /cluster/project/platt/$USER/miniforge3/bin/activate
#   make openbis-login                 # interactive, saves a token to ~/.pybis
#   make datasets FULL=1               # only if config/datasets.tsv is short
#
# Then:
#
#   sbatch slurm/07_full_rerun_durable.sh
#   sbatch slurm/07_full_rerun_durable.sh EULER_CORES=64
#
# A previous run's tree on scratch is not reused. Its durable subtrees sit where
# the config no longer looks and are rebuilt; the script lists them so they can
# be deleted. Its BAMs are rebuilt too, against the 54 library index, and the
# ceiling check below refuses to start on top of them.
#
#SBATCH --job-name=sf3b1-durable
#SBATCH --time=120:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail

# Slurm points TMPDIR at this node's local disk; child jobs inherit the
# environment and would write to a path belonging to another node.
unset TMPDIR

module load eth_proxy

CONDA_BASE="${CONDA_BASE:-/cluster/project/platt/$USER/miniforge3}"
SNAKEMAKE_ENV="${SNAKEMAKE_ENV:-/cluster/project/platt/$USER/envs/snakemake}"
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate "$SNAKEMAKE_ENV"

cd "${SLURM_SUBMIT_DIR:-$PWD}"

args=(FULL=1 TARGETS="all single_cell_all literature_all structure_all" "$@")
if ! grep -q '^EULER_CORES=' <<< "$(printf '%s\n' "$@")"; then
    args+=(EULER_CORES=128)
fi

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
echo "make euler ${args[*]}"

paths() {
    python -c "import os, yaml; p = yaml.safe_load(open('config/config.euler.yaml'))['paths']; print(os.path.expandvars(p['$1']))"
}
RESULTS=$(paths results)
DURABLE=$(paths durable)
LOGS=$(paths logs)
echo "scratch results: $RESULTS"
echo "durable results: $DURABLE"
echo "logs:            $LOGS"

if [ "$RESULTS" = "$DURABLE" ]; then
    echo "paths.durable is paths.results; nothing would survive the purge"
    exit 1
fi
mkdir -p "$DURABLE" "$LOGS"
if [ ! -w "$DURABLE" ]; then
    echo "$DURABLE is not writable"
    exit 1
fi

libraries=$(tail -n +2 config/datasets.tsv | cut -f1 | sort -u | wc -l)
echo "config/datasets.tsv covers $libraries libraries"
if [ "$libraries" -lt 54 ]; then
    echo "resolve the rest first: make openbis-login && make datasets FULL=1"
    exit 1
fi

# A directory output the purge emptied still counts as done to Snakemake and
# fails the first rule that reads it. Refuse here, with the deletion to run.
python workflow/scripts/check_hollow_directories.py --config config/config.euler.yaml \
    || exit 1

# The durable subtrees of an earlier run are ignored, not moved. Named so they
# can go.
stale=$(python -c "import os, yaml; p = yaml.safe_load(open('config/config.euler.yaml'))['paths']; r = os.path.expandvars(p['results']); print(' '.join(os.path.join(r, d) for d in p['durable_paths'] if os.path.exists(os.path.join(r, d))))")
if [ -n "$stale" ]; then
    echo "on scratch from an earlier run and no longer read, delete when convenient:"
    du -sh $stale 2>/dev/null | sed 's/^/  /'
fi

# The fastq and the BAMs fit the 2.7 TB quota only because they do not
# coexist, and not on top of an earlier run's BAMs.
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
    echo "over the $SCRATCH_CEILING_GB GB ceiling. Delete the earlier run first:"
    echo "  rm -rf $RESULTS/align/merged/"
    exit 1
fi

echo
echo "=================== the plan ==================="
plan=$(make euler-dry "${args[@]}")
printf '%s\n' "$plan" | tail -60
# From the job stats table, which snakemake prints as "rule  count" rows.
for rule in download_dataset star_pass2 rmats_run; do
    n=$(printf '%s\n' "$plan" | awk -v r="$rule" '$1 == r && $2 ~ /^[0-9]+$/ {n = $2} END {print n + 0}')
    echo "$rule jobs planned: $n"
done

echo
echo "=================== the run ==================="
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
echo "durable outputs under $DURABLE"
exit "$status"
