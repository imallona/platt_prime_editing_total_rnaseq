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
SPLICESEQ = LITERATURE.get("spliceseq", {})
SPLADDER = LITERATURE.get("spladder", {})
EMBEDDING = LITERATURE.get("embedding", {})
POWER = EMBEDDING.get("power", {})
LIT_DIR = op.join(RESOURCES, "literature")
UVEAL_DIR = op.join(LIT_DIR, "uveal")
CLL_DIR = op.join(LIT_DIR, "cll")
PANCAN_DIR = op.join(LIT_DIR, "pancan")
SPLICESEQ_DIR = op.join(PANCAN_DIR, "spliceseq")
SPLADDER_DIR = op.join(PANCAN_DIR, "spladder")
EMBEDDING_DIR = op.join(LIT_DIR, "embedding")
EMBEDDING_TABLES = ["samples", "events", "signatures", "embedding", "variance",
                    "loadings", "scores", "tests", "checks"]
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
        composition=op.join(LIT_DIR, "class_composition.tsv"),
        specificity=op.join(LIT_DIR, "acceptor_specificity.tsv"),
        sharing_pairs=op.join(LIT_DIR, "cohort_sharing_pairs.tsv"),
        sharing_sets=op.join(LIT_DIR, "cohort_sharing_sets.tsv"),
        sharing_members=op.join(LIT_DIR, "cohort_sharing_members.tsv"),
        profile=op.join(LIT_DIR, "class_profile.tsv"),
        labels=op.join(LIT_DIR, "class_labels.tsv"),
        embedding=op.join(LIT_DIR, "class_embedding.tsv"),
        sample_tables=expand(op.join(EMBEDDING_DIR, "{table}.tsv"),
                             table=EMBEDDING_TABLES),
        standardized=op.join(EMBEDDING_DIR, "standardized.tsv.gz"),
        power=op.join(EMBEDDING_DIR, "power.tsv"),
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
        profile_groups=lambda w: SPLICESEQ.get("profile_groups", 4),
        lead_margin=lambda w: SPLICESEQ.get("lead_margin", 0.1),
        embedding_dir=EMBEDDING_DIR,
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
                composition = '{input.composition}',
                specificity = '{input.specificity}',
                sharing_pairs = '{input.sharing_pairs}',
                sharing_sets = '{input.sharing_sets}',
                sharing_members = '{input.sharing_members}',
                profile = '{input.profile}',
                labels = '{input.labels}',
                embedding = '{input.embedding}',
                embedding_dir = '{params.embedding_dir}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                wild_type = '{params.wild_type}',
                min_shift_nt = {params.min_shift},
                max_shift_nt = {params.max_shift},
                profile_groups = {params.profile_groups},
                lead_margin = {params.lead_margin},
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
        bed=op.join(PANCAN_DIR, "acceptor_sites.hg19.bed"),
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
            --pairs-output {output.pairs} \
            --bed-output {output.bed}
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
        heat_4_7=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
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
            --heat-4-7 {params.heat_4_7} \
            --profile-output {output.profile} \
            --tests-output {output.tests}
        """


def spliceseq_checksum(tissue, splice_type):
    """The pinned checksum of one PSI matrix, from the committed table."""
    path = SPLICESEQ.get("checksums")
    if not path or not op.exists(path):
        return ""
    with open(path) as handle:
        for line in handle.read().splitlines()[1:]:
            fields = line.split("\t")
            if len(fields) == 3 and fields[0] == tissue and fields[1] == splice_type:
                return fields[2]
    return ""


rule spliceseq_psi:
    """One TCGA SpliceSeq PSI matrix, an event by patient table.

    The endpoint answers a form POST with a zip. Omitting any field of the form
    returns a 500 rather than a smaller file.
    """
    output:
        psi=op.join(SPLICESEQ_DIR, "{tissue}_{splice_type}.txt"),
    params:
        url=lambda w: SPLICESEQ["url"],
        pct=lambda w: SPLICESEQ.get("pct_with_values", 75),
        sha256=lambda w: spliceseq_checksum(w.tissue, w.splice_type),
    wildcard_constraints:
        tissue="|".join(SPLICESEQ.get("tissues", ["none"])),
        splice_type="|".join(SPLICESEQ.get("splice_types", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spliceseq_{tissue}_{splice_type}.log"),
    shell:
        """
        exec > {log} 2>&1
        archive=$(mktemp)
        curl --fail --location --retry 3 --max-time 900 --output "$archive" \
            --data "tissue={wildcards.tissue}&splicetype={wildcards.splice_type}\
&genes=&pctwithval={params.pct}&psirange=0&psistd=0&avgexppct=0&annotation=off" \
            "{params.url}"
        python -c "import sys, zipfile; a = zipfile.ZipFile(sys.argv[1]); \
sys.stdout.buffer.write(a.read(a.namelist()[0]))" "$archive" > {output.psi}
        rm -f "$archive"
        test -n "{params.sha256}" || \
            {{ echo "no checksum for {wildcards.tissue} {wildcards.splice_type}"; exit 1; }}
        echo "{params.sha256}  {output.psi}" | sha256sum --check
        """


rule class_fingerprint:
    """Event class composition and acceptor specificity, per mutation."""
    input:
        psi=expand(op.join(SPLICESEQ_DIR, "{tissue}_{splice_type}.txt"),
                   tissue=SPLICESEQ.get("tissues", []),
                   splice_type=SPLICESEQ.get("splice_types", [])),
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        script="workflow/scripts/class_fingerprint.py",
    output:
        composition=op.join(LIT_DIR, "class_composition.tsv"),
        specificity=op.join(LIT_DIR, "acceptor_specificity.tsv"),
        profile=op.join(LIT_DIR, "class_profile.tsv"),
        labels=op.join(LIT_DIR, "class_labels.tsv"),
        embedding=op.join(LIT_DIR, "class_embedding.tsv"),
    params:
        directory=SPLICESEQ_DIR,
        tissues=",".join(SPLICESEQ.get("tissues", [])),
        residues=",".join(str(r) for r in SPLICESEQ.get("residues", [])),
        delta=lambda w: SPLICESEQ.get("delta_psi", 0.10),
        draws=lambda w: SPLICESEQ.get("permutations", 200),
        bootstrap=lambda w: SPLICESEQ.get("bootstrap", 200),
        seed=lambda w: SPLICESEQ.get("seed", 1),
        read_set=RMATS["sharing_read_set"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "class_fingerprint.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/class_fingerprint.py \
            --spliceseq-dir {params.directory} \
            --tissues {params.tissues} \
            --residues {params.residues} \
            --mutations {input.mutations} \
            --rmats-summary {input.summary} \
            --cll-events {input.cll_events} \
            --read-set {params.read_set} \
            --delta-psi {params.delta} \
            --draws {params.draws} \
            --bootstrap {params.bootstrap} \
            --seed {params.seed} \
            --composition-output {output.composition} \
            --specificity-output {output.specificity} \
            --profile-output {output.profile} \
            --label-output {output.labels} \
            --embedding-output {output.embedding}
        """


rule pancan_liftover:
    """The pan-cancer acceptors on hg38, so they can be matched by position.

    Only the acceptor is lifted. Direction and shift come from the GRCh37
    coordinates and do not depend on the build.
    """
    input:
        bed=op.join(PANCAN_DIR, "acceptor_sites.hg19.bed"),
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    output:
        lifted=op.join(PANCAN_DIR, "acceptor_sites.hg38.bed"),
        unmapped=op.join(PANCAN_DIR, "acceptor_sites.unmapped.bed"),
    params:
        min_kept=lambda w: UVEAL["min_kept_fraction"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/liftover.yaml"
    log:
        op.join(LOGS, "literature", "pancan_liftover.log"),
    shell:
        """
        exec > {log} 2>&1
        liftOver {input.bed} {input.chain} {output.lifted} {output.unmapped}
        before=$(wc -l < {input.bed})
        after=$(wc -l < {output.lifted})
        echo "lifted $after of $before acceptors"
        python -c "import sys; kept = $after / $before; \
sys.exit(0) if kept >= {params.min_kept} else sys.exit(f'only {{kept:.2f}} lifted')"
        """


def spladder_checksum(cohort):
    """The pinned checksum of one PSI matrix, from the committed table."""
    path = SPLADDER.get("checksums")
    if not path or not op.exists(path):
        return ""
    with open(path) as handle:
        for line in handle.read().splitlines()[1:]:
            fields = line.split("\t")
            if len(fields) == 2 and fields[0] == cohort:
                return fields[1]
    return ""


rule spladder_psi:
    """One cohort's SplAdder PSI matrix from OncoSplicing.

    Downstream rules read the matrices as ancient(), so a copy fetched by hand
    on the login node does not trigger a rerun.
    """
    output:
        psi=op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
    params:
        url=lambda w: SPLADDER["url"].format(cohort=w.cohort),
        sha256=lambda w: spladder_checksum(w.cohort),
    wildcard_constraints:
        cohort="|".join(SPLADDER.get("cohorts", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_{cohort}.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 1800 \
            --output {output.psi} "{params.url}"
        test -n "{params.sha256}" || \
            {{ echo "no checksum for {wildcards.cohort}"; exit 1; }}
        echo "{params.sha256}  {output.psi}" | sha256sum --check
        """


rule spladder_events:
    """Events one SF3B1 mutation group moves in one cohort, on GRCh38 class
    keys, and the events the cohort quantifies. ADR 0034."""
    input:
        psi=ancient(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz")),
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        catalogue=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        script="workflow/scripts/spladder_events.py",
        helper="workflow/scripts/sample_embedding.py",
    output:
        events=op.join(SPLADDER_DIR, "{cohort}_moved.hg38.tsv"),
        universe=op.join(SPLADDER_DIR, "{cohort}_universe.hg38.tsv"),
    params:
        residues=",".join(str(r) for r in SPLADDER.get("residues", [])),
        delta=lambda w: SPLADDER.get("delta_psi", 0.10),
        min_present=lambda w: SPLADDER.get("min_present", 10),
        min_carriers=lambda w: SPLADDER.get("min_carriers", 1),
    wildcard_constraints:
        cohort="|".join(SPLADDER.get("cohorts", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_events_{cohort}.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/spladder_events.py \
            --psi {input.psi} \
            --cohort {wildcards.cohort} \
            --mutations {input.mutations} \
            --catalogue {input.catalogue} \
            --lifted {input.lifted} \
            --residues '{params.residues}' \
            --delta-psi {params.delta} \
            --min-present {params.min_present} \
            --min-carriers {params.min_carriers} \
            --output {output.events} \
            --universe-output {output.universe}
        """


rule cohort_sharing:
    """Events each edit and each mutation group share, against a
    hypergeometric null over the events both pipelines quantify. ADR 0034."""
    input:
        mats=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"]),
        ),
        stats=EVENT_STATS,
        spladder=expand(op.join(SPLADDER_DIR, "{cohort}_moved.hg38.tsv"),
                        cohort=SPLADDER.get("cohorts", [])),
        universes=expand(op.join(SPLADDER_DIR, "{cohort}_universe.hg38.tsv"),
                         cohort=SPLADDER.get("cohorts", [])),
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        sdrf=SDRF,
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        script="workflow/scripts/cohort_sharing.py",
        helper="workflow/scripts/sample_embedding.py",
    output:
        pairs=op.join(LIT_DIR, "cohort_sharing_pairs.tsv"),
        sets=op.join(LIT_DIR, "cohort_sharing_sets.tsv"),
        members=op.join(LIT_DIR, "cohort_sharing_members.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        wild_type=lambda w: UVEAL["wild_type"],
        classes=",".join(EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"])),
        min_events=lambda w: LITERATURE.get("sharing_min_events", 5),
        uveal_min_reads=EMBEDDING.get("uveal_min_reads", 10),
        uveal_min_delta=lambda w: LITERATURE.get("min_delta_psi", 0.1),
        uveal_min_wild_type=EMBEDDING.get("min_wild_type", 10),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "cohort_sharing.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/cohort_sharing.py \
            --mats {input.mats} \
            --event-stats {input.stats} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --spladder {input.spladder} \
            --spladder-universes {input.universes} \
            --uveal-pairs {input.uveal_pairs} \
            --uveal-usage {input.uveal_usage} \
            --sdrf {input.sdrf} \
            --wild-type '{params.wild_type}' \
            --uveal-min-reads {params.uveal_min_reads} \
            --uveal-min-delta {params.uveal_min_delta} \
            --uveal-min-wild-type {params.uveal_min_wild_type} \
            --cll-events {input.cll_events} \
            --classes {params.classes} \
            --min-events {params.min_events} \
            --pairs-output {output.pairs} \
            --sets-output {output.sets} \
            --members-output {output.members}
        """


rule spladder_catalogue:
    """Every SplAdder event of the four classes as six boundaries, GRCh37.

    One graph quantifies every cohort, so the union over the matrices is read
    and each event written once. ADR 0035.
    """
    input:
        psi=ancient(expand(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
                           cohort=SPLADDER.get("cohorts", []))),
        script="workflow/scripts/spladder_catalogue.py",
    output:
        table=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        bed=op.join(SPLADDER_DIR, "catalogue.hg19.bed"),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "spladder_catalogue.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/spladder_catalogue.py \
            --psi {input.psi} \
            --table-output {output.table} \
            --bed-output {output.bed}
        """


rule spladder_catalogue_liftover:
    """The catalogue boundaries on GRCh38, one line per boundary."""
    input:
        bed=op.join(SPLADDER_DIR, "catalogue.hg19.bed"),
        chain=op.join(LIT_DIR, "hg19ToHg38.over.chain.gz"),
    output:
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        unmapped=op.join(SPLADDER_DIR, "catalogue.unmapped.bed"),
    params:
        min_kept=lambda w: UVEAL["min_kept_fraction"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/liftover.yaml"
    log:
        op.join(LOGS, "literature", "spladder_catalogue_liftover.log"),
    shell:
        """
        exec > {log} 2>&1
        liftOver {input.bed} {input.chain} {output.lifted} {output.unmapped}
        before=$(wc -l < {input.bed})
        after=$(wc -l < {output.lifted})
        echo "lifted $after of $before boundaries"
        python -c "import sys; kept = $after / $before; \
sys.exit(0) if kept >= {params.min_kept} else sys.exit(f'only {{kept:.2f}} lifted')"
        """


rule sample_embedding:
    """Every tumour and library on the shared splicing events. ADR 0035.

    Reads the MATS tables of the sharing read set for the calls and the per
    library PSI, the nine SplAdder matrices, the uveal usage and the CLL call
    set. The guards inside the script fail the rule.
    """
    input:
        mats=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"]),
        ),
        contrasts=op.join(RMATS_DIR, "contrasts.tsv"),
        stats=EVENT_STATS,
        catalogue=op.join(SPLADDER_DIR, "catalogue.hg19.tsv"),
        lifted=op.join(SPLADDER_DIR, "catalogue.hg38.bed"),
        psi=ancient(expand(op.join(SPLADDER_DIR, "{cohort}_PSI.txt.gz"),
                           cohort=SPLADDER.get("cohorts", []))),
        mutations=op.join(PANCAN_DIR, "sf3b1_mutations.tsv"),
        uveal_pairs=op.join(UVEAL_DIR, "acceptor_pairs.hg38.tsv"),
        uveal_usage=op.join(UVEAL_DIR, "acceptor_usage.tsv"),
        sdrf=SDRF,
        cll_events=op.join(CLL_DIR, "splice_events.hg38.tsv"),
        script="workflow/scripts/sample_embedding.py",
        helper="workflow/scripts/rmats_tables.py",
    output:
        tables=expand(op.join(EMBEDDING_DIR, "{table}.tsv"), table=EMBEDDING_TABLES),
        deviations=op.join(EMBEDDING_DIR, "deviations.tsv.gz"),
        standardized=op.join(EMBEDDING_DIR, "standardized.tsv.gz"),
    params:
        outdir=EMBEDDING_DIR,
        cohorts=" ".join(SPLADDER.get("cohorts", [])),
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        wild_type=lambda w: UVEAL["wild_type"],
        classes=",".join(EMBEDDING.get("classes", ["A3SS", "A5SS", "SE", "RI"])),
        min_events=EMBEDDING.get("min_events", 10),
        min_quantified=EMBEDDING.get("min_quantified_fraction", 0.8),
        max_fill=EMBEDDING.get("max_fill_fraction", 0.5),
        min_wild_type=EMBEDDING.get("min_wild_type", 10),
        min_carriers=EMBEDDING.get("min_carriers", 3),
        min_signature=EMBEDDING.get("min_signature_events", 5),
        sd_floor=EMBEDDING.get("sd_floor", 0.02),
        components=EMBEDDING.get("components", 3),
        draws=EMBEDDING.get("draws", 1000),
        sign_draws=EMBEDDING.get("sign_draws", 200),
        seed=EMBEDDING.get("seed", 1),
        offset_ratio=EMBEDDING.get("offset_ratio", 10),
        rho_floor=EMBEDDING.get("baseline_rho_floor", 0.3),
        uveal_min_reads=EMBEDDING.get("uveal_min_reads", 10),
    threads: 1
    resources:
        mem_mb_per_cpu=32000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "sample_embedding.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/sample_embedding.py \
            --mats {input.mats} \
            --contrasts {input.contrasts} \
            --event-stats {input.stats} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --spladder-catalogue {input.catalogue} \
            --spladder-lifted {input.lifted} \
            --spladder-psi {input.psi} \
            --cohorts {params.cohorts} \
            --mutations {input.mutations} \
            --uveal-pairs {input.uveal_pairs} \
            --uveal-usage {input.uveal_usage} \
            --sdrf {input.sdrf} \
            --wild-type '{params.wild_type}' \
            --uveal-min-reads {params.uveal_min_reads} \
            --cll-events {input.cll_events} \
            --classes {params.classes} \
            --min-events {params.min_events} \
            --min-quantified-fraction {params.min_quantified} \
            --max-fill-fraction {params.max_fill} \
            --min-wild-type {params.min_wild_type} \
            --min-carriers {params.min_carriers} \
            --min-signature-events {params.min_signature} \
            --sd-floor {params.sd_floor} \
            --components {params.components} \
            --draws {params.draws} \
            --sign-draws {params.sign_draws} \
            --seed {params.seed} \
            --offset-ratio {params.offset_ratio} \
            --baseline-rho-floor {params.rho_floor} \
            --samples-output {params.outdir}/samples.tsv \
            --events-output {params.outdir}/events.tsv \
            --signatures-output {params.outdir}/signatures.tsv \
            --deviations-output {output.deviations} \
            --standardized-output {output.standardized} \
            --embedding-output {params.outdir}/embedding.tsv \
            --variance-output {params.outdir}/variance.tsv \
            --loadings-output {params.outdir}/loadings.tsv \
            --scores-output {params.outdir}/scores.tsv \
            --tests-output {params.outdir}/tests.tsv \
            --checks-output {params.outdir}/checks.tsv
        """


rule embedding_power:
    """Recovery of a planted edit pattern in wild type tumours. ADR 0035."""
    input:
        deviations=op.join(EMBEDDING_DIR, "deviations.tsv.gz"),
        samples=op.join(EMBEDDING_DIR, "samples.tsv"),
        signatures=op.join(EMBEDDING_DIR, "signatures.tsv"),
        script="workflow/scripts/embedding_power.py",
        helper="workflow/scripts/sample_embedding.py",
    output:
        power=op.join(EMBEDDING_DIR, "power.tsv"),
    params:
        cohorts=" ".join(POWER.get("cohorts", ["BRCA"])),
        planted=" ".join(POWER.get("planted_edits", ["K700E"])),
        strengths=",".join(str(x) for x in POWER.get("strengths", [0, 0.25])),
        sizes=",".join(str(x) for x in POWER.get("sizes", [5])),
        replicates=POWER.get("replicates", 20),
        min_wild_type=POWER.get("min_wild_type", 50),
        sd_floor=EMBEDDING.get("sd_floor", 0.02),
        min_signature=EMBEDDING.get("min_signature_events", 5),
        seed=EMBEDDING.get("seed", 1),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "literature", "embedding_power.log"),
    shell:
        """
        exec > {log} 2>&1
        PYTHONPATH=workflow/scripts python workflow/scripts/embedding_power.py \
            --deviations {input.deviations} \
            --samples {input.samples} \
            --signatures {input.signatures} \
            --cohorts {params.cohorts} \
            --planted-edits {params.planted} \
            --strengths {params.strengths} \
            --sizes {params.sizes} \
            --replicates {params.replicates} \
            --min-wild-type {params.min_wild_type} \
            --sd-floor {params.sd_floor} \
            --min-signature-events {params.min_signature} \
            --seed {params.seed} \
            --output {output.power}
        """


def literature_targets():
    if not literature_enabled():
        return []
    return [results("reports", "cohort_comparison.html")]


rule literature_all:
    input:
        literature_targets(),
