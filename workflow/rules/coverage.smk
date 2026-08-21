"""Stranded coverage tracks for browser inspection.

One bigwig per strand per library. On a directional library, intronic signal on
the antisense strand is antisense transcription or mispriming, while the same
signal on the sense strand is a retained or cryptic exon; an unstranded track
cannot separate them.

These feed the UCSC hub and the IGV slices. The figures of individual events are
sashimi plots from the BAMs, in sashimi.smk, because a bigwig binned at
coverage.bin_size cannot resolve a 10 to 30 nt acceptor shift and carries no
junction counts.

STAR writes the signal, because bedGraph is per base by construction and needs
no second pass to compute a scale factor. It emits bedGraph or wiggle and never
bigwig, so bedGraphToBigWig converts, and coverage.bin_size averages the per base
values on the way through.

These tracks are for looking at, not for measuring. RPM divides by the uniquely
mapped reads of each library, so a library carrying more residual rRNA has its
mRNA signal scaled down relative to a cleaner one, and track heights are not
comparable between libraries on that basis. Ratios within a library, such as the
intronic coverage ratio, are unaffected.
"""

# Which STAR signal file holds which genomic strand. See config.yaml: the manual
# does not state it, and it follows the library protocol.
STAR_SIGNAL_STRAND = config["coverage"]["star_signal_strand"]


rule star_signal:
    """Per base coverage of the merged BAM, both strands in one pass.

    Only the Unique files are converted. They hold what the old MAPQ 255 filter
    selected, since STAR gives a unique alignment MAPQ 255.
    """
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
    output:
        bedgraphs=temp(expand(
            op.join(SCRATCH, "coverage", "{{sample}}",
                    "Signal.{multi}.{star_strand}.out.bg"),
            multi=["Unique", "UniqueMultiple"], star_strand=["str1", "str2"])),
    params:
        prefix=op.join(SCRATCH, "coverage", "{sample}") + "/",
        normalize=config["coverage"]["normalize_using"],
    # inputAlignmentsFromBAM is single threaded and takes no other options; the
    # manual says it works with --outWigType and --bamRemoveDuplicates only.
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/star.yaml"
    log:
        op.join(LOGS, "coverage", "signal_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.prefix}
        STAR --runMode inputAlignmentsFromBAM \
            --inputBAMfile {input.bam} \
            --outWigType bedGraph \
            --outWigStrand Stranded \
            --outWigNorm {params.normalize} \
            --outFileNamePrefix {params.prefix}
        """


rule bigwig:
    """bedGraph to bigwig.

    STAR emits records in BAM header order, which is chr1, chr2, chr10 and so on,
    while bedGraphToBigWig wants them sorted as text. Hence the sort.
    """
    input:
        bedgraph=lambda w: op.join(
            SCRATCH, "coverage", w.sample,
            f"Signal.Unique.{STAR_SIGNAL_STRAND[w.strand]}.out.bg"),
        sizes=op.join(REFERENCE_DIR, "chrom.sizes"),
    output:
        bigwig=op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
    params:
        bin_size=config["coverage"]["bin_size"],
    threads: 4
    resources:
        mem_mb_per_cpu=4000,
        runtime=60,
    conda:
        "../envs/ucsc.yaml"
    log:
        op.join(LOGS, "coverage", "{sample}.{strand}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p "${{TMPDIR:-$HOME/tmp}}"
        sorted=$(mktemp "${{TMPDIR:-$HOME/tmp}}/bedgraph_XXXXXX")
        trap 'rm -f "$sorted"' EXIT
        LC_ALL=C sort -k1,1 -k2,2n -S 4G --parallel={threads} \
            -T "${{TMPDIR:-$HOME/tmp}}" {input.bedgraph} > "$sorted"
        if [ {params.bin_size} -gt 1 ]; then
            binned=$(mktemp "${{TMPDIR:-$HOME/tmp}}/binned_XXXXXX")
            trap 'rm -f "$sorted" "$binned"' EXIT
            awk -v width={params.bin_size} -f workflow/scripts/bin_bedgraph.awk \
                {input.sizes} "$sorted" > "$binned"
        else
            binned=$sorted
        fi
        bedGraphToBigWig "$binned" {input.sizes} {output.bigwig}
        """


rule literature_gene_signal:
    """Coverage of every literature misspliced gene in every library.

    This is the cheap check that the positive control set behaves. A gene
    reported as misspliced in SF3B1 mutants that has no coverage at all in any
    library cannot be evaluated, and that has to be visible before any splicing
    call is trusted.
    """
    input:
        bigwigs=expand_samples(
            op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
            strand=["forward", "reverse"],
        ),
        bed=op.join(REFERENCE_DIR, "literature_genes.bed"),
    output:
        matrix=op.join(RESULTS, "coverage", "literature_genes.matrix.npz"),
        table=op.join(RESULTS, "coverage", "literature_genes.signal.tsv"),
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=120,
    conda:
        "../envs/deeptools.yaml"
    log:
        op.join(LOGS, "coverage", "literature_gene_signal.log"),
    shell:
        """
        exec > {log} 2>&1
        multiBigwigSummary BED-file \
            --bwfiles {input.bigwigs} \
            --BED {input.bed} \
            --outFileName {output.matrix} \
            --outRawCounts {output.table} \
            --numberOfProcessors {threads}
        """


rule ucsc_track_hub:
    """Assemble a UCSC track hub over the bigwigs.

    bigDataUrl entries are relative to trackDb.txt and are derived from where
    the bigwigs sit, which is a sibling of the hub directory. The web root is
    therefore the directory holding both, not the hub directory alone. The
    script fails if any entry resolves to nothing.
    """
    input:
        bigwigs=expand_samples(
            op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
            strand=["forward", "reverse"],
        ),
        samples=config["samples"],
        palette=config["palette"],
    output:
        hub=op.join(RESULTS, "hub", "hub.txt"),
        genomes=op.join(RESULTS, "hub", "genomes.txt"),
        description=op.join(RESULTS, "hub", "description.html"),
        trackdb=op.join(RESULTS, "hub", REFERENCE["ucsc_db"], "trackDb.txt"),
    params:
        directory=lambda w, output: op.dirname(output.hub),
        ucsc_db=REFERENCE["ucsc_db"],
        bin_size=config["coverage"]["bin_size"],
        bigwig_dir=lambda w, input: op.dirname(input.bigwigs[0]),
        email=config["contact_email"],
        # The browser opens on the edited gene. Same coordinates the reports use.
        default_pos="{}:{}-{}".format(config["sf3b1"]["chrom"],
                                      config["sf3b1"]["start"],
                                      config["sf3b1"]["end"]),
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "coverage", "ucsc_track_hub.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/build_track_hub.py \
            --samples {input.samples} \
            --bigwig-dir {params.bigwig_dir} \
            --hub-dir {params.directory} \
            --ucsc-db {params.ucsc_db} \
            --hub-name sf3b1_prime_editing \
            --bin-size {params.bin_size} \
            --palette {input.palette} \
            --default-pos {params.default_pos} \
            --email {params.email}
        """


rule hub_check:
    """hubCheck over the assembled hub.

    hubCheck reads trackDb.txt and opens every bigwig it names, resolving the
    relative bigDataUrl entries against the local directory. UCSC loads a
    malformed hub as an empty one with no message, so this is where a layout
    error is reported.
    """
    input:
        hub=op.join(RESULTS, "hub", "hub.txt"),
        trackdb=op.join(RESULTS, "hub", REFERENCE["ucsc_db"], "trackDb.txt"),
    output:
        report=op.join(RESULTS, "hub", "hubCheck.txt"),
    threads: 1
    conda:
        "../envs/hubcheck.yaml"
    log:
        op.join(LOGS, "coverage", "hub_check.log"),
    shell:
        """
        exec > {log} 2>&1
        cache=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/udc_XXXXXX")
        trap 'rm -rf "$cache"' EXIT
        hubCheck -udcDir="$cache" {input.hub} > {output.report} 2>&1 || true
        cat {output.report}
        # hubCheck exits non-zero on warnings as well as on errors, so the exit
        # code cannot be used on its own. Anything that is not a warning or the
        # count line that precedes them is a fault.
        if grep -vE '^[[:space:]]*(warning:|Found [0-9]+ problems?:)' \
               {output.report} | grep -q '[^[:space:]]'; then
            exit 1
        fi
        """


rule igv_regions:
    """The literature gene loci, widened, as one BED.

    literature_genes.bed already carries the 2 kb flank the plots use. The extra
    width is added here rather than to the shared intervals, which would move
    every figure with it.
    """
    input:
        bed=op.join(REFERENCE_DIR, "literature_genes.bed"),
    output:
        bed=op.join(RESULTS, "igv", "regions.bed"),
    params:
        flank=config["coverage"]["igv_flank"],
    threads: 1
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "coverage", "igv_regions.log"),
    shell:
        """
        exec > {log} 2>&1
        awk -v flank={params.flank} 'BEGIN {{ OFS = "\\t" }}
             {{ start = $2 - flank
                if (start < 0) start = 0
                print $1, start, $3 + flank, $4, $5, $6 }}' \
            {input.bed} > {output.bed}
        wc -l < {output.bed}
        """


rule igv_bam:
    """One library cut down to the literature loci.

    A merged BAM is tens of GB, so opening one gene in IGV otherwise means
    copying the whole file off the cluster. -M is the multi-region iterator:
    without it a read overlapping two regions is written twice.
    """
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
        bed=op.join(RESULTS, "igv", "regions.bed"),
    output:
        bam=op.join(RESULTS, "igv", "{sample}.bam"),
        bai=op.join(RESULTS, "igv", "{sample}.bam.bai"),
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "coverage", "igv_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools view -@ {threads} -b -M -L {input.bed} \
            -o {output.bam} {input.bam}
        samtools index -@ {threads} {output.bam}
        """


rule coverage_all:
    input:
        expand_samples(op.join(RESULTS, "coverage", "{sample}.{strand}.bw"),
                       strand=["forward", "reverse"]),
        op.join(RESULTS, "coverage", "literature_genes.signal.tsv"),
        op.join(RESULTS, "hub", "hub.txt"),
        op.join(RESULTS, "hub", "hubCheck.txt"),


# Named separately from coverage_all so the slices can be asked for on their
# own, but reached by all.
rule igv_all:
    input:
        expand_samples(op.join(RESULTS, "igv", "{sample}.bam.bai")),
