"""Reanalysing the published SF3B1 datasets from their processed files.

Two studies, neither reanalysed from raw reads. E-MTAB-4097 ships one TopHat
junctions.bed per uveal melanoma, which carries junction read counts and so
supports the same competing acceptor measurement this workflow makes on its own
data. Tang 2020 is CLL patient RNA, so the reads are not openly deposited and
its supplementary files are the ceiling. Three of them are used: the Source Data
workbook, the published call set, and the isoform models whose exon blocks give
the acceptors the CLL long reads detected. ADR 0023. Seiler 2018 is a TCGA
analysis whose supplement carries SF3B1 mutations across 33 cancer types and one
junction call set, E902K in bladder. ADR 0032.

Downloads land in resources/ rather than results/, since they are inputs.
ADR 0013.
"""

LITERATURE = config.get("literature", {})
UVEAL = LITERATURE.get("uveal", {})
CLL = LITERATURE.get("cll", {})
PANCAN = LITERATURE.get("pancan", {})
LIT_DIR = op.join(RESOURCES, "literature")
UVEAL_DIR = op.join(LIT_DIR, "uveal")
CLL_DIR = op.join(LIT_DIR, "cll")
PANCAN_DIR = op.join(LIT_DIR, "pancan")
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


rule cll_calls_supplement:
    """Supplementary Data 3, the published CLL call set."""
    output:
        xlsx=op.join(CLL_DIR, "supplementary_data_3.xlsx"),
    params:
        url=lambda w: CLL["events_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_calls_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.xlsx} "{params.url}"
        """


rule cll_splice_events:
    """The 337 CLL events, typed, with the six per-sample PSI values."""
    input:
        xlsx=op.join(CLL_DIR, "supplementary_data_3.xlsx"),
    output:
        events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
    params:
        sheet=lambda w: CLL.get("events_sheet", "Sheet1"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_splice_events.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tang_splice_events.py \
            --xlsx {input.xlsx} \
            --sheet '{params.sheet}' \
            --output {output.events}
        """


rule cll_isoform_supplement:
    """Supplementary Data 2, 108 MB of FLAIR isoform models in extended PSL."""
    output:
        psl=op.join(CLL_DIR, "supplementary_data_2.psl"),
    params:
        url=lambda w: CLL["isoforms_url"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_isoform_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 1800 \
            --output {output.psl} "{params.url}"
        """


rule cll_isoform_acceptors:
    """The 3 prime splice sites the CLL long reads detected, and their usage.

    This is the denominator the shared acceptor counts lack: a site the CLL
    data never detected cannot be shared, whatever the biology. ADR 0023.
    """
    input:
        psl=op.join(CLL_DIR, "supplementary_data_2.psl"),
    output:
        acceptors=op.join(CLL_DIR, "isoform_acceptors.hg38.tsv"),
    threads: 1
    resources:
        # Peak RSS is 117 MB on the 108 MB file, held as one dict per acceptor.
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cll_isoform_acceptors.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/tang_isoform_acceptors.py \
            --psl {input.psl} \
            --output {output.acceptors}
        """


rule acceptor_overlap:
    """Acceptors shared with each cohort, against a position-shifted null.

    Cryptic acceptors are not spread evenly over the genome, so a raw count of
    shared sites is not readable on its own. ADR 0017.
    """
    input:
        sites=CRYPTIC_SITES,
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        cll_events=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
        cll_isoform_acceptors=op.join(CLL_DIR, "isoform_acceptors.hg38.tsv"),
    output:
        overlap=results("splicing", "rmats", "cryptic",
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
            --cll-isoform-acceptors {input.cll_isoform_acceptors} \
            --draws {params.draws} \
            --seed {params.seed} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift} \
            --output {output.overlap}
        """


rule cohort_report:
    """Our cryptic acceptors against the uveal melanoma, CLL and pan-cancer ones."""
    input:
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        uveal_report=op.join(UVEAL_DIR, "liftover_report.tsv"),
        sdrf=SDRF,
        cll_acceptors=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
        cll_distal=op.join(CLL_DIR, "distal_acceptors.hg38.tsv"),
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        cll_isoform_acceptors=op.join(CLL_DIR, "isoform_acceptors.hg38.tsv"),
        sites=CRYPTIC_SITES,
        overlap=op.join(CRYPTIC_DIR, "acceptor_overlap.tsv"),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        pancan_mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        pancan_pairs=op.join(PANCAN_DIR, "acceptor_pairs.hg19.tsv"),
        direction_profile=op.join(LIT_DIR, "acceptor_direction_profile.tsv"),
        direction_tests=op.join(LIT_DIR, "acceptor_direction_tests.tsv"),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        rmd="workflow/report/cohort_comparison.Rmd",
    output:
        html=results("reports", "cohort_comparison.html"),
    params:
        wild_type=lambda w: UVEAL["wild_type"],
        min_shift=lambda w: LITERATURE["min_shift_nt"],
        max_shift=lambda w: LITERATURE["max_shift_nt"],
        commit=report_version("workflow/report/cohort_comparison.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "literature", "cohort_report.log"),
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
                cll_events = '{input.cll_events}',
                cll_isoform_acceptors = '{input.cll_isoform_acceptors}',
                sites = '{input.sites}',
                overlap = '{input.overlap}',
                literature = '{input.literature}',
                pancan_mutations = '{input.pancan_mutations}',
                pancan_pairs = '{input.pancan_pairs}',
                direction_profile = '{input.direction_profile}',
                direction_tests = '{input.direction_tests}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                wild_type = '{params.wild_type}',
                min_shift_nt = {params.min_shift},
                max_shift_nt = {params.max_shift},
                commit = '{params.commit}'))"
        """


rule pancan_supplement:
    """Tables S2 and S3 of Seiler et al. 2018, Cell Rep 23:282-296."""
    output:
        mutations=op.join(PANCAN_DIR, "table_s2_mutations.xlsx"),
        junctions=op.join(PANCAN_DIR, "table_s3_junctions.xlsx"),
    params:
        mutations_url=lambda w: PANCAN["mutations_url"],
        junctions_url=lambda w: PANCAN["junctions_url"],
        mutations_sha256=lambda w: PANCAN["mutations_sha256"],
        junctions_sha256=lambda w: PANCAN["junctions_sha256"],
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "pancan_supplement.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.mutations} "{params.mutations_url}"
        curl --fail --location --retry 3 --max-time 600 \
            --output {output.junctions} "{params.junctions_url}"
        echo "{params.mutations_sha256}  {output.mutations}" | sha256sum --check
        echo "{params.junctions_sha256}  {output.junctions}" | sha256sum --check
        """


rule pancan_tables:
    """SF3B1 calls per patient, and competing acceptor pairs per comparison."""
    input:
        mutations=op.join(PANCAN_DIR, "table_s2_mutations.xlsx"),
        junctions=op.join(PANCAN_DIR, "table_s3_junctions.xlsx"),
        script="workflow/scripts/seiler_supplement.py",
    output:
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        pairs=op.join(PANCAN_DIR, "acceptor_pairs.hg19.tsv"),
    params:
        mutations_sheet=lambda w: PANCAN["mutations_sheet"],
        junctions_sheet=lambda w: PANCAN["junctions_sheet"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "pancan_tables.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/seiler_supplement.py \
            --mutations-xlsx {input.mutations} \
            --junctions-xlsx {input.junctions} \
            --mutations-sheet {params.mutations_sheet} \
            --junctions-sheet {params.junctions_sheet} \
            --mutations-output {output.mutations} \
            --pairs-output {output.pairs}
        """


rule acceptor_direction_profile:
    """Upstream against downstream acceptor gain, per cohort and mutation."""
    input:
        direction=op.join(CRYPTIC_DIR, CONFIGURED,
                          "acceptor_direction_summary.tsv"),
        conditions=config["conditions"],
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        uveal_sdrf=SDRF,
        cll_events=op.join(CLL_DIR, "acceptor_events.hg38.tsv"),
        pancan_pairs=op.join(PANCAN_DIR, "acceptor_pairs.hg19.tsv"),
        script="workflow/scripts/acceptor_direction_profile.py",
    output:
        profile=op.join(LIT_DIR, "acceptor_direction_profile.tsv"),
        tests=op.join(LIT_DIR, "acceptor_direction_tests.tsv"),
    params:
        heat_4_8=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_8"]),
        min_delta=lambda w: LITERATURE.get("min_delta_psi", 0.1),
        dpsi_column=lambda w: LITERATURE.get("dpsi_column", "short_read_dpsi"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "acceptor_direction_profile.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_direction_profile.py \
            --direction {input.direction} \
            --conditions {input.conditions} \
            --uveal-pairs {input.uveal_pairs} \
            --uveal-usage {input.uveal_usage} \
            --uveal-sdrf {input.uveal_sdrf} \
            --cll-events {input.cll_events} \
            --pancan-pairs {input.pancan_pairs} \
            --min-delta-psi {params.min_delta} \
            --dpsi-column {params.dpsi_column} \
            --heat-4-8 {params.heat_4_8} \
            --profile-output {output.profile} \
            --tests-output {output.tests}
        """


def literature_targets():
    if not literature_enabled():
        return []
    return [results("reports", "cohort_comparison.html")]


rule literature_all:
    input:
        literature_targets(),
