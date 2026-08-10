"""rMATS-turbo differential splicing, the five classical event classes.

On unless `splicing.rmats.enabled` is turned off. rMATS tests annotated events, so it answers
the comparability question against the published SF3B1 work, all of which used
it. A cryptic acceptor that no transcript model contains is invisible to it;
junction_stats.py carries that annotation-free readout.

Every contrast runs twice. The merged set uses every read. The uniform set keeps
only the pool that all libraries share, so read length is constant across it.
rMATS has no covariate slot, so the read length imbalance is checked by
comparing the two runs rather than modelled.
"""

RMATS = config["splicing"]["rmats"]
RMATS_EVENTS = ["SE", "A5SS", "A3SS", "MXE", "RI"]
RMATS_READ_SETS = ["merged", "uniform"]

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


def shared_pool():
    """The one pool every library was sequenced in.

    Restricting to it is what makes read length uniform, and it needs no
    realignment because merge_bam tagged each pool with its own read group.
    """
    per_sample = [{pool_id(p) for p in sample_pools(s)} for s in SAMPLES]
    shared = set.intersection(*per_sample)
    if len(shared) != 1:
        raise ValueError(
            "the uniform read set needs exactly one pool common to every "
            f"library, found {sorted(shared)}"
        )
    return shared.pop()


SHARED_POOL = shared_pool() if SAMPLES else None


def rmats_contrasts():
    """One condition against one condition, never a pool of them.

    Intergenic controls carry an unedited SF3B1, so they control for the editing
    procedure. Synonymous controls additionally control for an edit inside the
    gene that leaves the protein alone.

    The two synonymous conditions are not merged into one control group. A
    synonymous edit changes no amino acid but does change the RNA, and exonic
    splicing enhancers are read off the RNA, so an edit inside SF3B1 can alter
    SF3B1's own splicing and stop being a control. Pooling I641I with P363P
    would average that away. Kept apart, the comparison between them says
    whether either of them does it.
    """
    def of_group(group):
        return [c for c in CONDITIONS
                if CONDITION_TABLE.loc[c, "group"] == group]

    controls = [c for c in of_group("control")
                if CONDITION_TABLE.loc[c, "consequence"]
                in RMATS["control_consequences"]]
    contrasts = {f"{edited}_vs_{control}": (edited, control)
                 for edited in of_group("edited") for control in controls}
    # Controls against each other, so a control with an effect of its own is
    # visible rather than sitting in the baseline of every other comparison.
    contrasts.update({f"{a}_vs_{b}": (a, b)
                      for i, a in enumerate(controls) for b in controls[i + 1:]})
    return contrasts


RMATS_CONTRASTS = rmats_contrasts()


def read_set_bam(sample, read_set):
    if read_set == "merged":
        return op.join(RESULTS, "align", "merged", f"{sample}.bam")
    return op.join(SCRATCH, "splicing", "uniform", f"{sample}.bam")


def condition_samples(conditions):
    return [
        s for s in SAMPLES if SAMPLE_TABLE.loc[s, "condition_id"] in conditions
    ]


def contrast_groups(contrast):
    """The test libraries and the control libraries, in that order."""
    condition, control = RMATS_CONTRASTS[contrast]
    return condition_samples([condition]), condition_samples([control])


def rmats_input_bams(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    bams = [read_set_bam(s, wildcards.read_set) for s in test + control]
    return bams + [b + ".bai" for b in bams]


def rmats_group_paths(wildcards, group):
    test, control = contrast_groups(wildcards.contrast)
    samples = test if group == "b1" else control
    return ",".join(read_set_bam(s, wildcards.read_set) for s in samples)


rule rmats_uniform_bam:
    """Only the reads from the pool every library shares."""
    input:
        bam=op.join(RESULTS, "align", "merged", "{sample}.bam"),
        bai=op.join(RESULTS, "align", "merged", "{sample}.bam.bai"),
    output:
        bam=temp(op.join(SCRATCH, "splicing", "uniform", "{sample}.bam")),
        bai=temp(op.join(SCRATCH, "splicing", "uniform", "{sample}.bam.bai")),
    params:
        read_group=lambda w: f"{w.sample}.{SHARED_POOL}",
    threads: 4
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    conda:
        "../envs/samtools.yaml"
    log:
        op.join(LOGS, "splicing", "uniform_bam_{sample}.log"),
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
            {params.novel} \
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
    describes what ran rather than re-deriving it from the sample table."""
    output:
        table=op.join(RMATS_DIR, "contrasts.tsv"),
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
        rmd="workflow/report/splicing_rmats.Rmd",
    output:
        html=op.join(RESULTS, "reports", "splicing_rmats.html"),
    params:
        rmats_dir=RMATS_DIR,
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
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
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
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
