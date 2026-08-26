"""Reanalysing the published SF3B1 datasets from their processed files.

Two studies, neither reanalysed from raw reads. E-MTAB-4097 ships one TopHat
junctions.bed per uveal melanoma, which carries junction read counts and so
supports the same competing acceptor measurement this workflow makes on its own
data. Tang 2020 is CLL patient RNA, so the reads are not openly deposited and
its Source Data supplement is the ceiling.

Downloads land in resources/ rather than results/, since they are inputs.
ADR 0013.
"""

LITERATURE = config.get("literature", {})
UVEAL = LITERATURE.get("uveal", {})
CLL = LITERATURE.get("cll", {})
LIT_DIR = op.join(RESOURCES, "literature")
UVEAL_DIR = op.join(LIT_DIR, "uveal")
CLL_DIR = op.join(LIT_DIR, "cll")
SDRF = op.join(UVEAL_DIR, "sdrf.txt")


def literature_enabled():
    return as_bool(LITERATURE.get("enabled", False), "literature.enabled")


def uveal_samples():
    """File prefixes from the SDRF, which names one counts file per tumour.

    Read at DAG build when the SDRF is already downloaded. Before that the
    junction rule has nothing to expand over, so `uveal_junctions` is a
    checkpoint rather than a rule.
    """
    with open(SDRF) as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return sorted({row["Derived Array Data File"].split(".")[0] for row in rows})


rule uveal_sdrf:
    """Sample to genotype and to file prefix, for E-MTAB-4097."""
    output:
        sdrf=SDRF,
    params:
        url=lambda w: f"{UVEAL['base_url']}/{UVEAL['sdrf']}",
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_sdrf.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.sdrf} "{params.url}"
        """


checkpoint uveal_junctions:
    """One junctions.bed per tumour, about 20 MB each over 74 tumours.

    A checkpoint because the sample list comes out of the SDRF, which is
    downloaded by the rule above rather than known when the DAG is first built.
    """
    input:
        sdrf=SDRF,
    output:
        directory(op.join(UVEAL_DIR, "junctions")),
    params:
        base=lambda w: UVEAL["base_url"],
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_junctions.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {output}
        cut -f1 -d. <(tail -n +2 {input.sdrf} | cut -f30) | sort -u \
            | while read -r sample; do
            [ -n "$sample" ] || continue
            curl --fail --location --retry 3 --max-time 900 \
                --output "{output}/$sample.junctions.bed" \
                "{params.base}/$sample.junctions.bed"
        done
        ls {output} | wc -l
        """


rule liftover_chain:
    output:
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    params:
        url=lambda w: UVEAL["chain_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "liftover_chain.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.chain} "{params.url}"
        """


def uveal_junction_files(wildcards):
    directory_out = checkpoints.uveal_junctions.get(**wildcards).output[0]
    return sorted(glob.glob(op.join(directory_out, "*.junctions.bed")))


rule uveal_acceptor_pairs:
    """Competing acceptor pairs in hg19, with per tumour read counts."""
    input:
        junctions=uveal_junction_files,
    output:
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg19.tsv"),
        usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        bed=op.join(UVEAL_DIR, "acceptor_sites.hg19.bed"),
    params:
        min_shift=lambda w: LITERATURE["min_shift_nt"],
        max_shift=lambda w: LITERATURE["max_shift_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=32000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "uveal_acceptor_pairs.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tophat_junctions.py \
            --junctions {input.junctions} \
            --pairs {output.pairs} \
            --usage {output.usage} \
            --bed {output.bed} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift}
        """


rule uveal_liftover:
    """Lift each splice site on its own, then rebuild and check the pairs.

    An interval lift can succeed while the interior changes, which would move an
    acceptor with no sign. liftover_pairs.py requires all three sites of a pair
    to land on one contig and one strand with the distances unchanged.
    """
    input:
        bed=op.join(UVEAL_DIR, "acceptor_sites.hg19.bed"),
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg19.tsv"),
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    output:
        lifted=temp(op.join(UVEAL_DIR, "acceptor_sites.hg38.bed")),
        unmapped=op.join(UVEAL_DIR, "acceptor_sites.unmapped.bed"),
        pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        report=op.join(UVEAL_DIR, "liftover_report.tsv"),
    params:
        min_kept=lambda w: UVEAL["min_kept_fraction"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/liftover.yaml"
    log:
        op.join(LOGS, "literature", "uveal_liftover.log"),
    shell:
        """
        exec > {log} 2>&1
        liftOver {input.bed} {input.chain} {output.lifted} {output.unmapped}
        python workflow/scripts/liftover_pairs.py \
            --pairs {input.pairs} \
            --lifted {output.lifted} \
            --output {output.pairs} \
            --report {output.report} \
            --min-kept-fraction {params.min_kept}
        """


rule cll_supplement:
    output:
        xlsx=op.join(CLL_DIR, "supplementary_data_10.xlsx"),
    params:
        url=lambda w: CLL["supplement_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.xlsx} "{params.url}"
        """


rule cll_events:
    """The two sheets of the CLL supplement that carry acceptor coordinates."""
    input:
        xlsx=op.join(CLL_DIR, "supplementary_data_10.xlsx"),
    output:
        acceptors=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
        distal=op.join(CLL_DIR, "distal_acceptors.hg38.tsv"),
    params:
        acceptor_sheet=lambda w: CLL["acceptor_sheet"],
        distal_sheet=lambda w: CLL["distal_sheet"],
        min_shift=lambda w: LITERATURE["min_shift_nt"],
        max_shift=lambda w: LITERATURE["max_shift_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_events.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tang_supplement.py \
            --xlsx {input.xlsx} \
            --acceptor-sheet {params.acceptor_sheet} \
            --distal-sheet {params.distal_sheet} \
            --acceptors {output.acceptors} \
            --distal {output.distal} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift}
        """


rule acceptor_overlap:
    """Acceptors shared with each cohort, against a position-shifted null.

    Cryptic acceptors are not spread evenly over the genome, so a raw count of
    shared sites is not readable on its own. ADR 0017.
    """
    input:
        sites=op.join(RESULTS, "splicing", "rmats", "cryptic",
                      "acceptor_sites.tsv"),
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        cll_events=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
    output:
        overlap=op.join(RESULTS, "splicing", "rmats", "cryptic",
                        "acceptor_overlap.tsv"),
    params:
        draws=lambda w: LITERATURE.get("overlap_draws", 2000),
        seed=lambda w: LITERATURE.get("overlap_seed", 20260826),
        min_shift=lambda w: LITERATURE.get("overlap_min_shift", 200),
        max_shift=lambda w: LITERATURE.get("overlap_max_shift", 20000),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "acceptor_overlap.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_overlap.py \
            --sites {input.sites} \
            --uveal-pairs {input.uveal_pairs} \
            --cll-events {input.cll_events} \
            --draws {params.draws} \
            --seed {params.seed} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift} \
            --output {output.overlap}
        """


rule uv_cll_report:
    """Our cryptic acceptors against the uveal melanoma and CLL ones."""
    input:
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        uveal_report=op.join(UVEAL_DIR, "liftover_report.tsv"),
        sdrf=SDRF,
        cll_acceptors=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
        cll_distal=op.join(CLL_DIR, "distal_acceptors.hg38.tsv"),
        sites=op.join(CRYPTIC_DIR, "acceptor_sites.tsv"),
        overlap=op.join(CRYPTIC_DIR, "acceptor_overlap.tsv"),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        rmd="workflow/report/uv_cll_comparison.Rmd",
    output:
        html=op.join(RESULTS, "reports", "uv_cll_comparison.html"),
    params:
        wild_type=lambda w: UVEAL["wild_type"],
        min_shift=lambda w: LITERATURE["min_shift_nt"],
        max_shift=lambda w: LITERATURE["max_shift_nt"],
        commit=report_version("workflow/report/uv_cll_comparison.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "literature", "uv_cll_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                uveal_pairs = '{input.uveal_pairs}',
                uveal_usage = '{input.uveal_usage}',
                liftover_report = '{input.uveal_report}',
                sdrf = '{input.sdrf}',
                cll_acceptors = '{input.cll_acceptors}',
                cll_distal = '{input.cll_distal}',
                sites = '{input.sites}',
                overlap = '{input.overlap}',
                literature = '{input.literature}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                wild_type = '{params.wild_type}',
                min_shift_nt = {params.min_shift},
                max_shift_nt = {params.max_shift},
                commit = '{params.commit}'))"
        """


def literature_targets():
    if not literature_enabled():
        return []
    return [op.join(RESULTS, "reports", "uv_cll_comparison.html")]


rule literature_all:
    input:
        literature_targets(),
