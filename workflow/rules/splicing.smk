"""rMATS-turbo differential splicing, the five classical event classes.

On unless `splicing.rmats.enabled` is turned off. rMATS tests annotated events, so it answers
the comparability question against the published SF3B1 work, all of which used
it. A cryptic acceptor that no transcript model contains is invisible to it;
junction_stats.py carries that annotation-free readout.

Every contrast runs twice. `all_reads` uses every read a library has. `reads_125nt`
drops the 150 nt reads, which only the eight topped up libraries carry, so read
length is 125 everywhere. rMATS has no covariate slot, so the read length
imbalance is checked by comparing the two runs rather than modelled.
"""

RMATS = config["splicing"]["rmats"]
RMATS_EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]
RMATS_READ_SETS = ["all_reads", "reads_125nt"]

# rMATS names library types the TopHat way.
RMATS_LIBTYPE = {
    "reverse": "fr-firststrand",
    "forward": "fr-secondstrand",
    "unstranded": "fr-unstranded",
}[config["strandedness"]]

RMATS_DIR = op.join(RESULTS, "splicing", "rmats")

# Both appear as path components, so without these the wildcards would also
# match the separator and read_set could swallow the contrast directory.
wildcard_constraints:
    read_set="|".join(RMATS_READ_SETS),
    contrast=r"[^/]+_vs_[^/]+",


# One tiny file written from the sample table; a Slurm job for it would cost
# more than the write.
localrules:
    rmats_manifest,


def pool_125nt():
    """The 125 nt pool, which every library was sequenced in.

    Restricting to it needs no realignment: merge_bam tagged each pool with its
    own read group.
    """
    at_125 = {pool_id(p) for p, v in config["pools"].items()
              if v["read_length"] == 125}
    in_every = set.intersection(
        *({pool_id(p) for p in sample_pools(s)} for s in SAMPLES))
    shared = at_125 & in_every
    if len(shared) != 1:
        raise ValueError(
            "reads_125nt needs exactly one 125 nt pool present in every "
            f"library; 125 nt pools are {sorted(at_125)} and the pools common "
            f"to every library are {sorted(in_every)}"
        )
    return shared.pop()


POOL_125NT = pool_125nt() if SAMPLES else None


RMATS_CONTRASTS = condition_contrasts(RMATS["control_consequences"])


def read_set_bam(sample, read_set):
    """A library with no 150 nt reads is its own 125 nt subset, so it is not cut.

    That is 46 of the 54 libraries, and cutting one copies the whole BAM.
    """
    if read_set == "all_reads" or len(sample_pools(sample)) == 1:
        return op.join(RESULTS, "align", "merged", f"{sample}.bam")
    return op.join(SCRATCH, "splicing", "reads_125nt", f"{sample}.bam")


def condition_samples(conditions):
    return [
        s for s in SAMPLES if SAMPLE_TABLE.loc[s, "condition_id"] in conditions
    ]


def contrast_groups(contrast):
    """The test libraries and the control libraries, in that order."""
    conditions, controls = RMATS_CONTRASTS[contrast]
    return condition_samples(conditions), condition_samples(controls)


def rmats_input_bams(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    bams = [read_set_bam(s, wildcards.read_set) for s in test + control]
    return bams + [b + ".bai" for b in bams]


def rmats_paired_ok(contrast):
    """Whether the two sides of a contrast pair up replicate by replicate.

    --paired-stats matches the nth library of one group with the nth of the
    other, so it needs equal group sizes and the same replicate in each
    position. Pooling two control conditions gives a control group twice the
    size of the test group, which does not pair.
    """
    test, control = contrast_groups(contrast)
    if len(test) != len(control) or not test:
        return False
    replicate = lambda s: SAMPLE_TABLE.loc[s, "replicate"]
    return [replicate(s) for s in test] == [replicate(s) for s in control]


def rmats_group_paths(wildcards, group):
    test, control = contrast_groups(wildcards.contrast)
    samples = test if group == "b1" else control
    return ",".join(read_set_bam(s, wildcards.read_set) for s in samples)


rule rmats_125nt_bam:
    """The 125 nt reads of a topped up library, dropping its 150 nt ones."""
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
    output:
        bam=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam")),
        bai=temp(op.join(SCRATCH, "splicing", "reads_125nt", "{sample}.bam.bai")),
    params:
        read_group=lambda w: f"{w.sample}.{POOL_125NT}",
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "splicing", "reads_125nt_bam_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        samtools view -b -@ {threads} -r {params.read_group} \
            -o {output.bam} {input.bam}
        samtools index -@ {threads} {output.bam}
        """


rule rmats_run:
    """One rMATS comparison. JCEC counts land in the same directory as the JC ones."""
    input:
        bams=rmats_input_bams,
        gtf=ANNOTATION_GTF,
    output:
        events=expand(
            op.join(RMATS_DIR, "{{read_set}}", "{{contrast}}", "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS,
        ),
        summary=op.join(RMATS_DIR, "{read_set}", "{contrast}", "summary.txt"),
    params:
        outdir=op.join(RMATS_DIR, "{read_set}", "{contrast}"),
        b1=lambda w: rmats_group_paths(w, "b1"),
        b2=lambda w: rmats_group_paths(w, "b2"),
        # Nominal length for the effective length normalisation. rMATS takes one
        # value, so it is the length every library has; --variable-read-length
        # admits the 150 bp reads the eight topped up libraries also carry.
        read_length=RMATS["read_length"],
        libtype=RMATS_LIBTYPE,
        novel=lambda w: (
            "--novelSS"
            if as_bool(RMATS["novel_splice_sites"], "splicing.rmats.novel_splice_sites")
            else ""
        ),
        # The b1 and b2 files list libraries in replicate order, which is what
        # --paired-stats pairs on. contrast_groups returns them in SAMPLES
        # order, so the two sides agree only while every condition has the same
        # replicate set; rmats_paired_ok checks that before the flag is used.
        paired=lambda w: (
            "--paired-stats"
            if as_bool(RMATS["paired_stats"], "splicing.rmats.paired_stats")
            and rmats_paired_ok(w.contrast)
            else ""
        ),
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=240,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        tmp=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_XXXXXX")
        trap 'rm -rf "$tmp"' EXIT
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            -t paired \
            --readLength {params.read_length} \
            --variable-read-length \
            --libType {params.libtype} \
            {params.novel} {params.paired} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$tmp"
        """


rule collect_rmats:
    """Event class by contrast, counted at the configured FDR and deltaPSI."""
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
    output:
        table=op.join(RMATS_DIR, "rmats_summary.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
    threads: 1
    resources:
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "collect_rmats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/collect_rmats.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi}
        """


rule rmats_manifest:
    """Which libraries went into which side of each contrast, so the report
    describes what ran rather than re-deriving it from the sample table.

    The content comes from RMATS_CONTRASTS, which config and the two tables
    decide. Both have to reach Snakemake for a changed contrast definition to
    trigger a rerun: the tables as inputs, the contrast list as params. Given
    neither, the table survives the change and the reports filter their event
    files through a manifest naming contrasts that no longer exist, which
    empties them rather than failing.
    """
    input:
        samples=config["samples"],
        conditions=config["conditions"],
    output:
        table=op.join(RMATS_DIR, "contrasts.tsv"),
    params:
        contrasts=sorted(RMATS_CONTRASTS),
    run:
        rows = [
            {"contrast": contrast, "role": role, "sample_id": sample}
            for contrast in sorted(RMATS_CONTRASTS)
            for role, members in zip(
                ("test", "control"), contrast_groups(contrast)
            )
            for sample in members
        ]
        pd.DataFrame(rows).to_csv(output.table, sep="\t", index=False)


rule rmats_report:
    input:
        summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        samples=config["samples"],
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        distances="workflow/report/distances.R",
        rmd="workflow/report/splicing_rmats.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_rmats.html"),
    params:
        rmats_dir=RMATS_DIR,
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        distance_metric=RMATS["distance_metric"],
        protein_length=config["sf3b1"]["protein_length"],
        uniprot=config["sf3b1"]["uniprot"],
        commit=report_version("workflow/report/splicing_rmats.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = normalizePath('{output.html}', mustWork = FALSE),
            knit_root_dir = getwd(),
            params = list(
                summary = '{input.summary}',
                manifest = '{input.manifest}',
                rmats_dir = '{params.rmats_dir}',
                literature = '{input.literature}',
                samples = '{input.samples}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                distance_metric = '{params.distance_metric}',
                protein_length = {params.protein_length},
                uniprot = '{params.uniprot}',
                commit = '{params.commit}'))"
        """


rule rmats_sharing_report:
    """How many rMATS events are shared between edits, one UpSet per class.

    Separate from rmats_report because it answers a different question and is
    cheap to rerun: that one counts events per edit, this one intersects them.
    """
    input:
        manifest=op.join(RMATS_DIR, "contrasts.tsv"),
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmd="workflow/report/splicing_sharing.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_sharing.html"),
    params:
        rmats_dir=RMATS_DIR,
        read_set=RMATS["sharing_read_set"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        commit=report_version("workflow/report/splicing_sharing.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/sharing-report.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_sharing_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = normalizePath('{output.html}', mustWork = FALSE),
            knit_root_dir = getwd(),
            params = list(
                manifest = '{input.manifest}',
                rmats_dir = '{params.rmats_dir}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                commit = '{params.commit}'))"
        """


def splicing_targets():
    if not as_bool(RMATS["enabled"], "splicing.rmats.enabled"):
        return []
    return [
        op.join(RESULTS, "reports", "splicing_rmats.html"),
        op.join(RESULTS, "reports", "splicing_sharing.html"),
    ]


rule splicing_all:
    input:
        splicing_targets(),
