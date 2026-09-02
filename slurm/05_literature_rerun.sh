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
echo "=================== inputs from outside this arm ==================="
# Everything else the arm reads is under resources/literature, which it fetches
# itself. These two come from the rest of the workflow, and scratch is purged
# after 15 days. Named before the plan is built, because the plan's way of
# saying they are gone is a few hundred alignment jobs.
readarray -t roots < <(python3 - <<'PYTHON'
import os.path as op
import yaml
config = yaml.safe_load(open("config/config.euler.yaml"))["paths"]
print(op.expandvars(config["results"]))
print(op.expandvars(config["resources"]))
PYTHON
)
sites="${roots[0]}/splicing/rmats/cryptic/configured/acceptor_sites.tsv"
genes="${roots[1]}/reference/human_GRCh38_gencode/literature_genes.tsv"
absent=0
for path in "$sites" "$genes"; do
    if [ -r "$path" ]; then
        echo "  ok      $path"
    else
        echo "  MISSING $path"
        absent=$((absent + 1))
    fi
done
if [ "$absent" != "0" ]; then
    echo
    echo "Rebuilding acceptor_sites.tsv means the splicing stage and the"
    echo "alignments under it; literature_genes.tsv means the 1.6 GB"
    echo "annotation. Neither is what this script is for. Copy them back from"
    echo "a machine that has them:"
    echo
    echo "  rsync -av results/splicing/rmats/cryptic/configured/acceptor_sites.tsv \\"
    echo "      euler:$sites"
    echo
    echo "or rebuild with 03_splicing_rerun.sh, or 02_full_run.sh if the BAMs"
    echo "are gone too."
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

# Two cores and four hours cover this arm and nothing heavier. Alignment work
# stops the job; splicing work is reported with its job count, because a
# rebuilt index or event table re-plans the stage under mtime without any
# alignment being involved and the two read the same from a distance.
heavy=0
for rule in star_pass1 star_pass2 star_index_pass1 star_index_pass2 \
            merge_bam download_dataset; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" != "0" ]; then
        echo "  $planned x $rule"
        heavy=$((heavy + planned))
    fi
done
if [ "$heavy" != "0" ]; then
    echo
    echo "$heavy alignment jobs are planned, which this script is not sized"
    echo "for. Use 03_splicing_rerun.sh if the BAMs are there, 02_full_run.sh"
    echo "if they are not."
    exit 1
fi
echo "no alignment jobs planned"

for rule in index_bam rmats_prep rmats_run cryptic_acceptor_sites; do
    planned=$(printf '%s\n' "$plan" | grep -cE "^${rule}[[:space:]]" || true)
    if [ "$planned" != "0" ]; then
        echo "  note: $planned x $rule, so the acceptor table is rebuilt here"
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
