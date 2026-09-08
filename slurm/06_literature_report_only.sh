#!/bin/bash
# The uveal melanoma and CLL report, built without snakemake.
#
#   sbatch --export=ALL slurm/06_literature_report_only.sh
#
# 05 asks snakemake for literature_all, which is the right way round when the
# tree is whole. On 2026-09-02 it was not: the openBIS fastq cache and part of
# the pass1 outputs had been purged from scratch, so the plan reached back
# through 440 downloads and 61 alignments to rebuild an acceptor_sites.tsv that
# was sitting there intact. This runs the six steps of the arm directly and
# reads that file as it stands.
#
# The render now also reads the SpliceSeq, SplAdder and sample embedding tables
# under resources/literature, which this script does not build: run
# literature_all through 05 once for those, then this for a render alone.
#
# It is therefore outside snakemake's bookkeeping. Nothing it writes is recorded
# in .snakemake, so a later run may consider these outputs stale and redo them.
# That is the trade for not realigning 54 libraries.
#
# Like 05 it sets up no environment: activate a proxy in the submitting shell
# for the two Springer downloads and submit with --export=ALL. The conda
# environments are the ones snakemake already built, found by path below, so no
# conda activate is needed and the snakemake environment is not wanted.
#
# One core and one hour: a 108 MB fetch, three short parses and one render.
#SBATCH --job-name=sf3b1-literature-report
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8000
#SBATCH --output=slurm/logs/%x-%j.out

set -euo pipefail
unset TMPDIR
cd "${SLURM_SUBMIT_DIR:-$PWD}"

echo "host $(hostname), job ${SLURM_JOB_ID:-none}, $(date -Is)"

readarray -t roots < <(python3 - <<'PYTHON'
import os.path as op
import yaml
paths = yaml.safe_load(open("config/config.euler.yaml"))["paths"]
print(op.expandvars(paths["results"]))
print(op.expandvars(paths["resources"]))
PYTHON
)
RESULTS="${roots[0]}"
RESOURCES="${roots[1]}"

# The window and the wild type label live in config/config.yaml, so they are
# read rather than repeated here.
readarray -t settings < <(python3 - <<'PYTHON'
import yaml
literature = yaml.safe_load(open("config/config.yaml"))["literature"]
print(literature["min_shift_nt"])
print(literature["max_shift_nt"])
print(literature["uveal"]["wild_type"])
print(literature["cll"]["events_url"])
print(literature["cll"]["isoforms_url"])
PYTHON
)
MIN_SHIFT="${settings[0]}"
MAX_SHIFT="${settings[1]}"
WILD_TYPE="${settings[2]}"
EVENTS_URL="${settings[3]}"
ISOFORMS_URL="${settings[4]}"
CLL="$RESOURCES/literature/cll"
UVEAL="$RESOURCES/literature/uveal"
CRYPTIC="$RESULTS/splicing/rmats/cryptic"
SITES="$CRYPTIC/configured/acceptor_sites.tsv"
CONDA_ENVS="${CONDA_ENVS:-/cluster/project/platt/$USER/conda-envs}"

echo "results   $RESULTS"
echo "resources $RESOURCES"

echo
echo "=================== environments ==================="
# The environments snakemake built, named by content hash. Found by what they
# carry rather than by hash, which changes whenever an env file is edited.
# Rscript takes -e, python takes -c, so the flag comes with the interpreter.
find_env() {
    local probe="$1" interpreter="$2" flag="$3" path
    for path in "$CONDA_ENVS"/*/; do
        if [ -x "$path/bin/$interpreter" ] \
           && "$path/bin/$interpreter" "$flag" "$probe" > /dev/null 2>&1; then
            echo "${path%/}"
            return 0
        fi
    done
    return 1
}

if ! REPORT_ENV=$(find_env 'stopifnot(requireNamespace("rmarkdown"), requireNamespace("ggrepel"), requireNamespace("dplyr"))' Rscript -e); then
    echo "no environment under $CONDA_ENVS carries rmarkdown, ggrepel and dplyr."
    echo "Set CONDA_ENVS to where --conda-prefix put them."
    exit 1
fi
UTILS_ENV=$(find_env 'import pandas, numpy' python -c) || UTILS_ENV=""
if [ -z "$UTILS_ENV" ]; then
    echo "no environment under $CONDA_ENVS carries pandas and numpy."
    exit 1
fi
if [ ! -x "$REPORT_ENV/bin/pandoc" ]; then
    echo "$REPORT_ENV has no bin/pandoc, which rmarkdown needs to write html."
    exit 1
fi
echo "report $REPORT_ENV"
echo "utils  $UTILS_ENV"

echo
echo "=================== inputs already on scratch ==================="
missing=0
for path in "$SITES" \
    "$RESOURCES/reference/human_GRCh38_gencode/literature_genes.tsv" \
    "$UVEAL/acceptor_pairs.hg38.tsv" "$UVEAL/acceptor_usage.tsv" \
    "$UVEAL/liftover_report.tsv" "$UVEAL/sdrf.txt" \
    "$CLL/supplementary_data_10.xlsx"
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
    echo "$missing inputs this script cannot produce are absent. The uveal"
    echo "tables and the Source Data workbook come from literature.smk; the"
    echo "acceptor table comes from the splicing stage."
    exit 1
fi

echo
echo "=================== the two further supplements ==================="
fetch() {
    local url="$1" out="$2"
    if [ -s "$out" ]; then
        echo "  have  $out"
        return
    fi
    echo "  fetch $out"
    curl --fail --location --retry 3 --max-time 1800 --output "$out" "$url"
}
mkdir -p "$CLL"
fetch "$EVENTS_URL" "$CLL/supplementary_data_3.xlsx"
fetch "$ISOFORMS_URL" "$CLL/supplementary_data_2.psl"

echo
echo "=================== parse ==================="
# acceptor_events is rebuilt rather than reused: the copy on scratch predates
# the upstream and downstream acceptor columns, and every step below reads them.
"$UTILS_ENV/bin/python" workflow/scripts/tang_supplement.py \
    --xlsx "$CLL/supplementary_data_10.xlsx" \
    --acceptor-sheet Fig3a --distal-sheet Fig3b \
    --acceptors "$CLL/acceptor_events.hg38.tsv" \
    --distal "$CLL/distal_acceptors.hg38.tsv" \
    --min-shift "$MIN_SHIFT" --max-shift "$MAX_SHIFT"

"$UTILS_ENV/bin/python" workflow/scripts/tang_splice_events.py \
    --xlsx "$CLL/supplementary_data_3.xlsx" \
    --sheet Sheet1 \
    --output "$CLL/splice_events.hg38.tsv"

"$UTILS_ENV/bin/python" workflow/scripts/tang_isoform_acceptors.py \
    --psl "$CLL/supplementary_data_2.psl" \
    --output "$CLL/isoform_acceptors.hg38.tsv"

"$UTILS_ENV/bin/python" workflow/scripts/acceptor_overlap.py \
    --sites "$SITES" \
    --uveal-pairs "$UVEAL/acceptor_pairs.hg38.tsv" \
    --cll-events "$CLL/acceptor_events.hg38.tsv" \
    --cll-isoform-acceptors "$CLL/isoform_acceptors.hg38.tsv" \
    --draws 2000 --seed 20260826 --min-shift 200 --max-shift 20000 \
    --output "$CRYPTIC/acceptor_overlap.tsv"

echo
echo "=================== render ==================="
mkdir -p "$RESULTS/reports"
commit=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
if ! git diff --quiet HEAD -- workflow/report/cohort_comparison.Rmd 2>/dev/null; then
    commit="$commit-dirty"
fi

# Running the interpreter by path leaves the environment off PATH, and
# rmarkdown looks up pandoc there rather than beside Rscript. A login node with
# a system pandoc hides this; a compute node without one fails at the last step.
export PATH="$REPORT_ENV/bin:$PATH"
export RSTUDIO_PANDOC="$REPORT_ENV/bin"

"$REPORT_ENV/bin/Rscript" -e "rmarkdown::render(
    input = normalizePath('workflow/report/cohort_comparison.Rmd'),
    output_file = 'cohort_comparison.html',
    output_dir = normalizePath('$RESULTS/reports'),
    knit_root_dir = getwd(),
    params = list(
        uveal_pairs = '$UVEAL/acceptor_pairs.hg38.tsv',
        uveal_usage = '$UVEAL/acceptor_usage.tsv',
        liftover_report = '$UVEAL/liftover_report.tsv',
        sdrf = '$UVEAL/sdrf.txt',
        cll_acceptors = '$CLL/acceptor_events.hg38.tsv',
        cll_distal = '$CLL/distal_acceptors.hg38.tsv',
        cll_events = '$CLL/splice_events.hg38.tsv',
        cll_isoform_acceptors = '$CLL/isoform_acceptors.hg38.tsv',
        sites = '$SITES',
        overlap = '$CRYPTIC/acceptor_overlap.tsv',
        literature = '$RESOURCES/reference/human_GRCh38_gencode/literature_genes.tsv',
        pancan_mutations = '$RESOURCES/literature/pancan/sf3b1_mutations.tsv',
    pancan_pairs = '$RESOURCES/literature/pancan/acceptor_pairs.hg19.tsv',
    direction_profile = '$RESOURCES/literature/acceptor_direction_profile.tsv',
    direction_tests = '$RESOURCES/literature/acceptor_direction_tests.tsv',
        composition = '$RESOURCES/literature/class_composition.tsv',
        specificity = '$RESOURCES/literature/acceptor_specificity.tsv',
        sharing_pairs = '$RESOURCES/literature/cohort_sharing_pairs.tsv',
        sharing_sets = '$RESOURCES/literature/cohort_sharing_sets.tsv',
        sharing_members = '$RESOURCES/literature/cohort_sharing_members.tsv',
        profile = '$RESOURCES/literature/class_profile.tsv',
        labels = '$RESOURCES/literature/class_labels.tsv',
        embedding = '$RESOURCES/literature/class_embedding.tsv',
        embedding_dir = '$RESOURCES/literature/embedding',
        profile_groups = 4,
        lead_margin = 0.1,
        conditions = 'config/conditions.tsv',
        palette = 'config/palette.tsv',
        wild_type = '$WILD_TYPE',
        min_shift_nt = $MIN_SHIFT,
        max_shift_nt = $MAX_SHIFT,
        commit = '$commit'))"

echo
echo "$RESULTS/reports/cohort_comparison.html"
ls -la "$RESULTS/reports/cohort_comparison.html"
echo "finished, $(date -Is)"
