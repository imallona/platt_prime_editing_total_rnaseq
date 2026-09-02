#!/bin/bash
# The uveal melanoma and CLL reanalysis on its own, after ADR 0023.
#
#   sbatch --export=ALL slurm/05_literature_rerun.sh
#
# Unlike 02 to 04 this script sets up no environment. Activate the snakemake env
# and load a proxy in the submitting shell, then submit with --export=ALL, which
# carries both here and on to the child jobs.
#
# 04 builds this arm too, along with the single cell one and every other report,
# and stops when the screen outputs are unreadable. Use this when the literature
# arm is the only thing that changed, and 04 when the reports are rebuilt
# together.
#
# The BAMs are not needed. The only input from this project is the cryptic
# acceptor table, and a deleted intermediate does not requeue anything while the
# table it produced is still on scratch and up to date.
#
# The first run downloads two further Springer files, 108 MB and 50 kB, on top
# of what is already on scratch, so the compute nodes need a route out.
#
# cll_events is forced. Its script gained the upstream and downstream acceptor
# columns while its input and output paths stayed the same, and the profile
# reruns on mtime, so an untouched acceptor_events.hg38.tsv on scratch would
# still carry the old column names and acceptor_overlap would fail on them.
#
# Two cores and four hours: about ten short jobs, one of them a 108 MB fetch.
#SBATCH --job-name=sf3b1-literature
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2000
#SBATCH --output=slurm/logs/%x-%j.out
#SBATCH --signal=B:TERM@300

set -euo pipefail
# Child jobs are submitted with --export=ALL, so an inherited TMPDIR would point
# them at another node's local disk.
unset TMPDIR
cd "${SLURM_SUBMIT_DIR:-$PWD}"

# Rule names, not paths. config.euler.yaml moves results/ to scratch, so a
# literal results/... target matches no rule. tests/test_slurm_scripts.py plans
# this list.
TARGETS="literature_all"

args=(FULL=1 EULER_CORES=128 "FORCE=cll_events acceptor_overlap" "TARGETS=$TARGETS")

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"
# Logged rather than checked: make euler activates the environment itself, and
# make euler-dry below fails with the reason if it is the wrong one.
echo "snakemake $(snakemake --version 2>/dev/null || echo 'not on PATH here')"
echo "make euler ${args[*]}"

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

# Reaching back to the alignments means the cryptic acceptor table is gone too,
# not merely the BAMs. Two cores and four hours would not realign 54 libraries.
for rule in star_pass1 star_pass2 merge_bam download_dataset rmats_prep; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" != "0" ]; then
        echo
        echo "$rule is in the plan, so acceptor_sites.tsv is not on scratch and"
        echo "the splicing stage has to be rebuilt to get it back. Use"
        echo "  sbatch slurm/03_splicing_rerun.sh"
        echo "if the BAMs are still there, or 02 if they are not."
        exit 1
    fi
done

# The parsers added on 2026-09-02 are absent from a plan once they have run, so
# this reports rather than stops. An empty plan means literature.enabled is off
# or the cll urls are unset in config/config.yaml.
for rule in cll_isoform_acceptors cll_splice_events acceptor_overlap uv_cll_report; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" = "0" ]; then
        echo "  built already  $rule"
    else
        echo "  planned        $rule"
    fi
done

# These two are in FORCE, so a plan without them is a fault rather than an up to
# date tree.
for rule in cll_events acceptor_overlap; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" = "0" ]; then
        echo
        echo "$rule is forced and still not planned. Check literature.enabled"
        echo "and the cll urls in config/config.yaml."
        exit 1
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
