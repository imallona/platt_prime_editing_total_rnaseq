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

RMATS_DIR = results("splicing", "rmats")

# Splicing graphs, one directory per library and read set. The expensive part of
# rMATS and the part the protocol separates out, so a contrast, a cstat value or
# a new comparison costs a post step rather than a re-read of nine BAMs.
PREP_DIR = op.join(SCRATCH, "splicing", "rmats_prep")

# fromGTF.<event>.txt from one discovery pass over every library. Every contrast
# is quantified against this set, so an event missing from a contrast's table
# means it was tested and not called, not that it was never enumerated.
EVENT_SET_DIR = op.join(RMATS_DIR, "event_set")

# Both appear as path components, so without these the wildcards would also
# match the separator and read_set could swallow the contrast directory.
wildcard_constraints:
    read_set="|".join(RMATS_READ_SETS),
    contrast=r"[^/]+_vs_[^/]+",
    cstat=r"[0-9.]+",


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

EVENT_FILTER = RMATS["event_filter"]
SHARING = RMATS["sharing"]
EVENT_STATS = op.join(RMATS_DIR, "event_stats.tsv")
CALIBRATION = RMATS["calibration"]
CSTAT_SWEEP = RMATS["cstat_sweep"]
CRYPTIC = RMATS["cryptic"]
# The sweep is intermediate: only the calibration table it feeds is kept. It
# lives on scratch and its outputs are temp(), so the extra rMATS runs cost
# nothing lasting on a filesystem with a fixed quota.
CSTAT_DIR = op.join(SCRATCH, "splicing", "rmats_cstat")
# Cryptic acceptor tables are kept, unlike the sweep: they are small and the
# report is read against them.
CRYPTIC_DIR = op.join(RMATS_DIR, "cryptic")
TRACT = RMATS.get("tract", {})
TRACT_DIR = op.join(RMATS_DIR, "tract")
# The threshold set the rest of the workflow reads. The others exist so the same
# logos and the same tree can be seen at a larger N. ADR 0019.
CONFIGURED = "configured"


def cryptic_stringency():
    """Threshold sets the cryptic arm is built at, the configured one first.

    Taken from the run's own thresholds rather than repeated under `cryptic`,
    so the headline numbers and the sweep cannot drift apart.
    """
    sets = {CONFIGURED: {"fdr": RMATS["fdr"],
                         "min_delta_psi": RMATS["min_delta_psi"],
                         "min_reads_per_replicate":
                             RMATS["min_reads_per_replicate"]}}
    sets.update(CRYPTIC.get("extra_stringency") or {})
    return sets


CRYPTIC_STRINGENCY = cryptic_stringency()
CRYPTIC_SET = op.join(CRYPTIC_DIR, "{stringency}")
CRYPTIC_SITES = op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_sites.tsv")


def stringency_value(wildcards, key):
    return CRYPTIC_STRINGENCY[wildcards.stringency][key]
# All reads rather than the 125 nt subset. The acceptor pair is the same
# either way and the deeper set calls more of them.
CRYPTIC_READ_SET = "all_reads"


def cstat_values():
    """The cstat values swept, as the strings that appear in the paths."""
    if not as_bool(CSTAT_SWEEP["enabled"], "splicing.rmats.cstat_sweep.enabled"):
        return []
    return [str(value) for value in CSTAT_SWEEP["values"]]


def cstat_contrasts():
    """The subset of contrasts the sweep runs, intersected with this run's.

    An empty list in the config means every contrast, which is what the
    recalibration in ADR 0007 needs. A priority-only run has 7 of the 17, so a
    name in the config that is not in the run is dropped rather than fatal, and
    said out loud: a sweep that quietly covers less than it was asked to is
    worse than a warning.
    """
    if not cstat_values():
        return []
    named = list(CSTAT_SWEEP["contrasts"]) or sorted(RMATS_CONTRASTS)
    present = [c for c in named if c in RMATS_CONTRASTS]
    dropped = [c for c in named if c not in RMATS_CONTRASTS]
    if dropped:
        print("cstat sweep: this run has no", ", ".join(sorted(dropped)),
              file=sys.stderr)
    if not present:
        raise ValueError(
            "splicing.rmats.cstat_sweep.contrasts names none of this run's "
            f"contrasts. Asked for {sorted(named)}, available "
            f"{sorted(RMATS_CONTRASTS)}"
        )
    return present


def prep_read_set(sample, read_set):
    """Which prep file a library contributes to a contrast on this read set.

    A library with no 150 nt reads is its own 125 nt subset, so both read sets
    point at the same BAM and share one prep. That is 46 of the 54 libraries.
    """
    if read_set == "all_reads" or len(sample_pools(sample)) == 1:
        return "all_reads"
    return "reads_125nt"


def read_set_bam(sample, read_set):
    """The BAM a library contributes on this read set."""
    if prep_read_set(sample, read_set) == "all_reads":
        return results("align", "merged", f"{sample}.bam")
    return op.join(SCRATCH, "splicing", "reads_125nt", f"{sample}.bam")


def prep_dir(sample, read_set):
    return op.join(PREP_DIR, prep_read_set(sample, read_set), sample)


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


def rmats_prep_dirs(wildcards):
    test, control = contrast_groups(wildcards.contrast)
    return [prep_dir(s, wildcards.read_set) for s in test + control]


def every_prep_dir():
    """Every library's prep, for the discovery pass.

    all_reads, so the event set does not depend on which libraries happen to
    carry 150 nt reads, and the two read sets are quantified over the same
    events.
    """
    return [prep_dir(s, "all_reads") for s in SAMPLES]


def rmats_group_paths(wildcards, group):
    test, control = contrast_groups(wildcards.contrast)
    samples = test if group == "b1" else control
    return ",".join(read_set_bam(s, wildcards.read_set) for s in samples)


rule rmats_125nt_bam:
    """The 125 nt reads of a topped up library, dropping its 150 nt ones."""
    input:
        bam=results("align", "merged", "{sample}.bam"),
        bai=results("align", "merged", "{sample}.bam.bai"),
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


# Options every rMATS call shares. The prep and the post steps have to agree on
# them or post cannot use what prep wrote.
RMATS_COMMON = " ".join(filter(None, [
    f"--readLength {RMATS['read_length']}",
    "--variable-read-length",
    f"--libType {RMATS_LIBTYPE}",
    "-t paired",
    # STAR runs with its default --alignEndsType Local, so alignments carry soft
    # clips. Without this rMATS drops every clipped read. ADR 0008.
    "--allow-clipping",
    "--novelSS" if as_bool(RMATS["novel_splice_sites"],
                           "splicing.rmats.novel_splice_sites") else "",
]))


rule rmats_prep:
    """The splicing graph of one library, read once and reused by every contrast.

    The protocol's prep step. It is the only part that reads a BAM, so running
    it per contrast made the six control libraries cost 34 passes instead of 1.
    ADR 0008.

    The prep file carries a timestamp in its name, so the directory is the
    output and the file inside it is whatever rMATS chose to call it.
    read_outcomes_by_bam.txt lands there too, which is the record of how many
    reads rMATS could not use.
    """
    input:
        bam=lambda w: read_set_bam(w.sample, w.prep_set),
        bai=lambda w: read_set_bam(w.sample, w.prep_set) + ".bai",
        gtf=ANNOTATION_GTF,
    output:
        prep=directory(op.join(PREP_DIR, "{prep_set}", "{sample}")),
    params:
        bam=lambda w: read_set_bam(w.sample, w.prep_set),
        common=RMATS_COMMON,
    wildcard_constraints:
        prep_set="|".join(RMATS_READ_SETS),
    threads: 4
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_prep_{prep_set}_{sample}.log"),
    shell:
        """
        exec > {log} 2>&1
        rm -rf {output.prep}
        mkdir -p {output.prep} "${{TMPDIR:-$HOME/tmp}}"
        # --od is required and unused here: the prep step writes its graph under
        # --tmp and nothing else.
        unused=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_od_XXXXXX")
        trap 'rm -rf "$unused"' EXIT
        echo "{params.bam}" > {output.prep}/b1.txt
        rmats.py \
            --b1 {output.prep}/b1.txt \
            --gtf {input.gtf} \
            {params.common} \
            --task prep \
            --nthread {threads} \
            --od "$unused" \
            --tmp {output.prep}
        count=$(ls {output.prep}/*.rmats | wc -l)
        test "$count" -eq 1 || {{ echo "expected 1 .rmats, found $count"; exit 1; }}
        """


rule rmats_event_set:
    """One discovery pass over every library, fixing the events for all contrasts.

    With --novelSS the event set depends on which libraries a run saw, so a per
    contrast run gave each contrast its own universe and a missing event could
    mean either not tested or not called. Every contrast now quantifies this
    set. ADR 0008.

    --statoff because all libraries are one group here; only fromGTF.<event>.txt
    is used downstream.
    """
    input:
        preps=every_prep_dir(),
        gtf=ANNOTATION_GTF,
    output:
        from_gtf=expand(op.join(EVENT_SET_DIR, "fromGTF.{event}.txt"),
                        event=RMATS_EVENTS),
        events=expand(op.join(EVENT_SET_DIR, "{event}.MATS.JC.txt"),
                      event=RMATS_EVENTS),
        bams=op.join(EVENT_SET_DIR, "b1.txt"),
    params:
        outdir=EVENT_SET_DIR,
        common=RMATS_COMMON,
        bams=",".join(read_set_bam(s, "all_reads") for s in SAMPLES),
    threads: 8
    resources:
        mem_mb_per_cpu=8000,
        runtime=360,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_event_set.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        linked=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_tmp_XXXXXX")
        trap 'rm -rf "$linked"' EXIT
        # Named after the prep directory. rMATS names its own file after a
        # timestamp, and two of the 61 prep jobs can finish in the same second.
        # The BAM path is recorded inside the file, so the name is free.
        for prep in {input.preps}; do
            ln -s "$(realpath "$prep")"/*.rmats \
                "$linked/$(basename "$(dirname "$prep")")_$(basename "$prep").rmats"
        done
        echo "{params.bams}" > {output.bams}
        rmats.py \
            --b1 {output.bams} \
            --gtf {input.gtf} \
            {params.common} \
            --task post \
            --statoff \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$linked"
        """


rule rmats_event_stats:
    """Coverage and PSI range per event, over every library at once.

    The discovery run quantifies all libraries as one group, so its tables carry
    a PSI and a read count per library for every event in the shared set. The
    contrast filters read this rather than deciding inside each comparison, so
    every contrast corrects across the same family. ADR 0008.
    """
    input:
        events=expand(op.join(EVENT_SET_DIR, "{event}.MATS.JC.txt"),
                      event=RMATS_EVENTS),
    output:
        table=EVENT_STATS,
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_event_stats.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/rmats_event_stats.py \
            --mats {input.events} \
            --output {output.table}
        """


rule rmats_read_outcomes:
    """What rMATS did with each library's reads, from the prep step.

    Counts the reads it could not use and why. Soft clipping is the one to watch
    here: STAR clips by default and --allow-clipping is what keeps those reads.
    """
    input:
        preps=every_prep_dir(),
    output:
        table=op.join(RMATS_DIR, "read_outcomes.txt"),
    threads: 1
    resources:
        runtime=15,
    log:
        op.join(LOGS, "splicing", "rmats_read_outcomes.log"),
    shell:
        """
        exec > {log} 2>&1
        for prep in {input.preps}; do
            echo "## $(basename $prep)"
            cat "$prep"/*read_outcomes_by_bam.txt
        done > {output.table}
        wc -l < {output.table}
        """


rule rmats_run:
    """One rMATS comparison, over the shared event set. JCEC lands beside JC."""
    input:
        preps=rmats_prep_dirs,
        event_set=expand(op.join(EVENT_SET_DIR, "fromGTF.{event}.txt"),
                         event=RMATS_EVENTS),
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
        common=RMATS_COMMON,
        event_set=EVENT_SET_DIR,
        # The null the likelihood ratio test uses. ADR 0007.
        cstat=RMATS["cstat"],
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        linked=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_tmp_XXXXXX")
        trap 'rm -rf "$linked"' EXIT
        # Named after the prep directory. rMATS names its own file after a
        # timestamp, and two of the 61 prep jobs can finish in the same second.
        # The BAM path is recorded inside the file, so the name is free.
        for prep in {input.preps}; do
            ln -s "$(realpath "$prep")"/*.rmats \
                "$linked/$(basename "$(dirname "$prep")")_$(basename "$prep").rmats"
        done
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            {params.common} \
            --task post \
            --fixed-event-set {params.event_set} \
            --cstat {params.cstat} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$linked"
        """


rule event_sharing:
    """How much of two edits' called event lists is the same event.

    The UpSet panels say most events belong to one edit. This asks whether the
    overlaps that exist group the edits, on the read set the overlap report
    draws. ADR 0025.
    """
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        pairs=op.join(RMATS_DIR, "event_sharing_pairs.tsv"),
        sets=op.join(RMATS_DIR, "event_sharing_sets.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        background=SHARING["control_contrast"],
        min_events=SHARING["min_events"],
        draws=SHARING["draws"],
        seed=SHARING["seed"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=240,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "event_sharing.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/event_sharing.py \
            --mats {input.events} \
            --pairs-output {output.pairs} \
            --sets-output {output.sets} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --background {params.background} \
            --min-events {params.min_events} \
            --draws {params.draws} \
            --seed {params.seed}
        """


rule significant_events:
    """Every event collect_rmats counts, with its gene, and the testable genes.

    Gene level input for comparing splicing with expression. ADR 0039.
    """
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
        script="workflow/scripts/significant_events.py",
    output:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        tested=op.join(RMATS_DIR, "tested_genes.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        runtime=60,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "significant_events.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --mats {input.events} \
            --events-output {output.events} \
            --tested-output {output.tested} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


rule library_psi:
    """Per-library PSI of the events called in several edits. ADR 0041."""
    input:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        contrasts=op.join(RMATS_DIR, "contrasts.tsv"),
        mats=expand(
            op.join(RMATS_DIR, "all_reads", "{contrast}", "{event}.MATS.JC.txt"),
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        script="workflow/scripts/library_psi.py",
    output:
        table=op.join(RMATS_DIR, "library_psi.tsv"),
    params:
        min_edits=config["expression"]["expression_splicing"]["min_edits"],
        background=config["edit_features"]["background_contrast"],
    threads: 1
    resources:
        runtime=30,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "library_psi.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --events {input.events} \
            --contrasts {input.contrasts} \
            --mats {input.mats} \
            --min-edits {params.min_edits} \
            --background {params.background} \
            --output {output.table}
        """


rule event_consequence:
    """Frame and CDS position of each significant event. ADR 0041."""
    input:
        events=op.join(RMATS_DIR, "significant_events.tsv"),
        gtf=ANNOTATION_GTF,
        script="workflow/scripts/event_consequence.py",
    output:
        table=op.join(RMATS_DIR, "event_consequence.tsv"),
    threads: 1
    resources:
        runtime=30,
        mem_mb_per_cpu=8000,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "event_consequence.log"),
    shell:
        """
        exec > {log} 2>&1
        python {input.script} \
            --events {input.events} \
            --gtf {input.gtf} \
            --output {output.table}
        """


rule collect_rmats:
    """Event class by contrast, counted at the configured thresholds.

    The filters run before the test is corrected, not after. ADR 0008.
    """
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        table=op.join(RMATS_DIR, "rmats_summary.tsv"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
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
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


rule rmats_calibration:
    """Counts over a grid of thresholds, for choosing them against the null.

    It re-counts tables rMATS has already written, so the grid needs no rerun.
    ADR 0007. It is not quick any more: the shared event set holds about 2.3
    million events, and the grid is 10 filtered sets per file over 5 classes,
    34 contrasts and both read sets, one Benjamini-Hochberg pass each. The 60
    minutes this asked for when the event sets were per contrast timed out on
    2026-08-22 with no idea how far it had got, so the budget is a day rather
    than a measured multiple. Splitting the rule per read set and contrast
    would make it parallel and cheap to bound; until then it is one long job.
    """
    input:
        events=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "{event}.MATS.JC.txt"),
            read_set=RMATS_READ_SETS,
            contrast=sorted(RMATS_CONTRASTS),
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        table=op.join(RMATS_DIR, "rmats_calibration.tsv"),
    params:
        fdr=" ".join(str(v) for v in CALIBRATION["fdr"]),
        min_delta_psi=" ".join(str(v) for v in CALIBRATION["min_delta_psi"]),
        min_reads=" ".join(str(v) for v in CALIBRATION["min_reads_per_replicate"]),
        psi_floor=" ".join(str(v) for v in CALIBRATION["psi_floor"]),
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=1440,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_calibration.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/rmats_calibration.py \
            --mats {input.events} \
            --output {output.table} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads}
        """


rule rmats_cstat_run:
    """One rMATS comparison at one cstat, for the sweep.

    The same post step as rmats_run with the null moved, over the same prep
    files and the same event set. Separate output tree so the sweep cannot
    overwrite the run the reports read.

    Since the split, a sweep value costs a post step rather than a re-read of
    nine BAMs, which is what makes sweeping every contrast affordable.
    """
    input:
        preps=rmats_prep_dirs,
        event_set=expand(op.join(EVENT_SET_DIR, "fromGTF.{event}.txt"),
                         event=RMATS_EVENTS),
        gtf=ANNOTATION_GTF,
    output:
        events=temp(expand(
            op.join(CSTAT_DIR, "{{cstat}}", "{{read_set}}", "{{contrast}}",
                    "{event}.MATS.JC.txt"),
            event=RMATS_EVENTS,
        )),
    params:
        outdir=op.join(CSTAT_DIR, "{cstat}", "{read_set}", "{contrast}"),
        b1=lambda w: rmats_group_paths(w, "b1"),
        b2=lambda w: rmats_group_paths(w, "b2"),
        common=RMATS_COMMON,
        event_set=EVENT_SET_DIR,
    threads: 8
    resources:
        mem_mb_per_cpu=4000,
        runtime=180,
    conda:
        "../envs/rmats.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_cstat_{cstat}_{read_set}_{contrast}.log"),
    shell:
        """
        exec > {log} 2>&1
        mkdir -p {params.outdir} "${{TMPDIR:-$HOME/tmp}}"
        linked=$(mktemp -d "${{TMPDIR:-$HOME/tmp}}/rmats_tmp_XXXXXX")
        trap 'rm -rf "$linked"' EXIT
        # Named after the prep directory. rMATS names its own file after a
        # timestamp, and two of the 61 prep jobs can finish in the same second.
        # The BAM path is recorded inside the file, so the name is free.
        for prep in {input.preps}; do
            ln -s "$(realpath "$prep")"/*.rmats \
                "$linked/$(basename "$(dirname "$prep")")_$(basename "$prep").rmats"
        done
        echo "{params.b1}" > {params.outdir}/b1.txt
        echo "{params.b2}" > {params.outdir}/b2.txt
        rmats.py \
            --b1 {params.outdir}/b1.txt \
            --b2 {params.outdir}/b2.txt \
            --gtf {input.gtf} \
            {params.common} \
            --task post \
            --fixed-event-set {params.event_set} \
            --cstat {wildcards.cstat} \
            --nthread {threads} \
            --od {params.outdir} \
            --tmp "$linked"
        # Only the JC tables are read. rMATS writes about 400 MB more per
        # contrast in JCEC, raw input and fromGTF files, which on a fixed quota
        # is 3.6 GB across the sweep for nothing.
        find {params.outdir} -type f \
            ! -name '*.MATS.JC.txt' ! -name 'b1.txt' ! -name 'b2.txt' -delete
        """


rule rmats_cstat_calibration:
    """The sweep collapsed into one table, one row per cstat and threshold.

    Same cost as rmats_calibration, over the cstat runs rather than the main
    ones, and it timed out at 60 minutes on the same day. Same budget, for the
    same reason.
    """
    input:
        events=expand(
            op.join(CSTAT_DIR, "{cstat}", "{read_set}", "{contrast}",
                    "{event}.MATS.JC.txt"),
            cstat=cstat_values(),
            read_set=[CSTAT_SWEEP["read_set"]],
            contrast=cstat_contrasts() if cstat_values() else [],
            event=RMATS_EVENTS,
        ),
        stats=EVENT_STATS,
    output:
        table=op.join(RMATS_DIR, "rmats_cstat_calibration.tsv"),
    params:
        fdr=" ".join(str(v) for v in CALIBRATION["fdr"]),
        min_delta_psi=" ".join(str(v) for v in CALIBRATION["min_delta_psi"]),
        min_reads=" ".join(str(v) for v in CALIBRATION["min_reads_per_replicate"]),
        psi_floor=" ".join(str(v) for v in CALIBRATION["psi_floor"]),
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        cstat_dir=CSTAT_DIR,
        # The values this run swept, rather than whatever directories are on
        # disk: a value dropped from the config would otherwise stay in the table.
        values=" ".join(cstat_values()),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=1440,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "rmats_cstat_calibration.log"),
    shell:
        """
        exec > {log} 2>&1
        rm -f {output.table}.part
        for value in {params.values}; do
            python workflow/scripts/rmats_calibration.py \
                --mats {params.cstat_dir}/$value/*/*/*.MATS.JC.txt \
                --output {output.table}.$value \
                --cstat $value \
                --fdr {params.fdr} \
                --min-delta-psi {params.min_delta_psi} \
                --min-reads-per-replicate {params.min_reads} \
                --event-stats {input.stats} \
                --psi-floor {params.psi_floor} \
                --min-mean-reads {params.min_mean_reads}
            if [ -s {output.table}.part ]; then
                tail -n +2 {output.table}.$value >> {output.table}.part
            else
                cat {output.table}.$value > {output.table}.part
            fi
            rm -f {output.table}.$value
        done
        mv {output.table}.part {output.table}
        """


def cryptic_enabled():
    return as_bool(CRYPTIC["enabled"], "splicing.rmats.cryptic.enabled")


rule cryptic_acceptor_sites:
    """A3SS events whose gained acceptor is upstream, and windows around both.

    One pass over every contrast's A3SS table, so the shift window and the call
    rule are applied once rather than per figure.
    """
    input:
        mats=expand(
            op.join(RMATS_DIR, CRYPTIC_READ_SET, "{contrast}", "A3SS.MATS.JC.txt"),
            contrast=sorted(RMATS_CONTRASTS),
        ),
        stats=EVENT_STATS,
    output:
        sites=op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
        bed=op.join(CRYPTIC_SET, "acceptor_windows.bed"),
        funnel=op.join(CRYPTIC_SET, "acceptor_funnel.tsv"),
    params:
        fdr=lambda w: stringency_value(w, "fdr"),
        min_delta_psi=lambda w: stringency_value(w, "min_delta_psi"),
        min_reads=lambda w: stringency_value(w, "min_reads_per_replicate"),
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
        upstream=CRYPTIC["upstream_nt"],
        downstream=CRYPTIC["downstream_nt"],
        background=CRYPTIC["background_per_contrast"],
        seed=CRYPTIC["seed"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_sites_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/cryptic_acceptors.py \
            --mats {input.mats} \
            --event-stats {input.stats} \
            --sites {output.sites} \
            --bed {output.bed} \
            --funnel {output.funnel} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift} \
            --upstream {params.upstream} \
            --downstream {params.downstream} \
            --background-per-contrast {params.background} \
            --seed {params.seed}
        """


rule cryptic_acceptor_sequences:
    """Sequence for each window, then the AG check on it.

    getfasta -s reverse complements the minus strand entries, so every sequence
    comes back in transcript orientation with the acceptor at a fixed offset.
    -nameOnly rather than -name: the latter appends the coordinates to the
    header, and the names then match nothing on the join.
    acceptor_windows.py fails the rule when the AG rate says that offset is
    wrong.
    """
    input:
        bed=op.join(CRYPTIC_SET, "acceptor_windows.bed"),
        sites=op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
        fasta=GENOME_FASTA,
    output:
        fasta=temp(op.join(CRYPTIC_SET, "acceptor_windows.fa")),
        windows=op.join(CRYPTIC_SET, "acceptor_windows.tsv"),
    params:
        upstream=CRYPTIC["upstream_nt"],
        downstream=CRYPTIC["downstream_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_sequences_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        bedtools getfasta -s -nameOnly \
            -fi {input.fasta} -bed {input.bed} -fo {output.fasta}
        python workflow/scripts/acceptor_windows.py \
            --sites {input.sites} \
            --fasta {output.fasta} \
            --output {output.windows} \
            --upstream {params.upstream} \
            --downstream {params.downstream}
        """


rule cryptic_acceptor_distances:
    """Distance between the acceptor profiles of two edits, with its floor.

    The edits differ by an order of magnitude in how many events they carry, so
    the profiles are rarefied to a common window count before the distance is
    taken, and the distance between two resamples of one edit is reported beside
    it. ADR 0015.
    """
    input:
        windows=op.join(CRYPTIC_SET, "acceptor_windows.tsv"),
    output:
        distances=op.join(CRYPTIC_SET, "acceptor_distances.tsv"),
        noise=op.join(CRYPTIC_SET, "acceptor_distance_noise.tsv"),
    params:
        min_events=CRYPTIC["min_events_for_logo"],
        draws=CRYPTIC["distance_draws"],
        seed=CRYPTIC["distance_seed"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_distances_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_profile_distances.py \
            --windows {input.windows} \
            --distances {output.distances} \
            --noise {output.noise} \
            --min-events {params.min_events} \
            --draws {params.draws} \
            --seed {params.seed}
        """


rule acceptor_rmats_overlap:
    """The junction level acceptor readout against rMATS A3SS, on coordinates.

    Both directions: how many acceptors rMATS called are also a junction level
    pair, and how many junction level pairs sit on an acceptor rMATS tested at
    all. The offset between the two coordinate conventions is measured rather
    than assumed. ADR 0026.
    """
    input:
        competing=results("qc", "competing_acceptors.tsv"),
        sites=op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
        a3ss=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "A3SS.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
        ),
    output:
        overlap=op.join(CRYPTIC_SET, "acceptor_rmats_overlap.tsv"),
        offsets=op.join(CRYPTIC_SET, "acceptor_rmats_offsets.tsv"),
    params:
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
        min_reads=RMATS["min_reads_per_replicate"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "acceptor_rmats_overlap_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_rmats_overlap.py \
            --competing {input.competing} \
            --sites {input.sites} \
            --a3ss {input.a3ss} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift} \
            --min-reads-per-replicate {params.min_reads} \
            --overlap-output {output.overlap} \
            --offset-output {output.offsets}
        """


rule acceptor_direction:
    """Which way each edit shifts its acceptors, and whether onto a novel site.

    The sign of the rMATS difference names the gained form; cryptic_acceptors.py
    keeps the upstream gain alone. This keeps both, per event, with the shift
    and the annotation status of the gained and the lost acceptor. ADR 0028.
    """
    input:
        a3ss=expand(
            op.join(RMATS_DIR, "{read_set}", "{contrast}", "A3SS.MATS.JC.txt"),
            read_set=[RMATS["sharing_read_set"]],
            contrast=sorted(RMATS_CONTRASTS),
        ),
        stats=EVENT_STATS,
        gtf=ANNOTATION_GTF,
    output:
        events=op.join(CRYPTIC_SET, "acceptor_direction_events.tsv"),
        summary=op.join(CRYPTIC_SET, "acceptor_direction_summary.tsv"),
    params:
        fdr=lambda w: stringency_value(w, "fdr"),
        min_delta_psi=lambda w: stringency_value(w, "min_delta_psi"),
        min_reads=lambda w: stringency_value(w, "min_reads_per_replicate"),
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=60,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "acceptor_direction_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_direction.py \
            --mats {input.a3ss} \
            --gtf {input.gtf} \
            --events-output {output.events} \
            --summary-output {output.summary} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --event-stats {input.stats} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --min-shift {params.min_shift} \
            --max-shift {params.max_shift}
        """


rule cryptic_acceptor_information:
    """Whether a logo carries more information than its window count buys.

    The plug-in information content a logo draws is biased upward at small n, so
    the edits with the fewest called events draw the most decorated logos. Three
    answers are written beside it: the Miller-Madow correction, a per position
    null at that edit's own composition, and a leave-one-out pooled null at the
    edit's own window count. ADR 0024.
    """
    input:
        windows=op.join(CRYPTIC_SET, "acceptor_windows.tsv"),
    output:
        positions=op.join(CRYPTIC_SET, "acceptor_logo_information.tsv"),
        totals=op.join(CRYPTIC_SET, "acceptor_logo_information_totals.tsv"),
    params:
        min_events=CRYPTIC["min_events_for_logo"],
        upstream=CRYPTIC["upstream_nt"],
        draws=CRYPTIC["information_draws"],
        seed=CRYPTIC["information_seed"],
        q_value=CRYPTIC["information_q"],
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_information_{stringency}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/logo_information.py \
            --windows {input.windows} \
            --positions-output {output.positions} \
            --totals-output {output.totals} \
            --min-events {params.min_events} \
            --upstream {params.upstream} \
            --draws {params.draws} \
            --q-value {params.q_value} \
            --seed {params.seed}
        """


rule cryptic_acceptor_report:
    """Logos on both scales, and the edits placed against the distance floor."""
    input:
        windows=expand(op.join(CRYPTIC_SET, "acceptor_windows.tsv"),
                       stringency=list(CRYPTIC_STRINGENCY)),
        information=expand(
            op.join(CRYPTIC_SET, "acceptor_logo_information.tsv"),
            stringency=list(CRYPTIC_STRINGENCY)),
        information_totals=expand(
            op.join(CRYPTIC_SET, "acceptor_logo_information_totals.tsv"),
            stringency=list(CRYPTIC_STRINGENCY)),
        direction=expand(
            op.join(CRYPTIC_SET, "acceptor_direction_summary.tsv"),
            stringency=list(CRYPTIC_STRINGENCY)),
        direction_events=expand(
            op.join(CRYPTIC_SET, "acceptor_direction_events.tsv"),
            stringency=list(CRYPTIC_STRINGENCY)),
        sites=expand(op.join(CRYPTIC_SET, "acceptor_sites.tsv"),
                     stringency=list(CRYPTIC_STRINGENCY)),
        distances=expand(op.join(CRYPTIC_SET, "acceptor_distances.tsv"),
                         stringency=list(CRYPTIC_STRINGENCY)),
        distance_noise=expand(op.join(CRYPTIC_SET, "acceptor_distance_noise.tsv"),
                              stringency=list(CRYPTIC_STRINGENCY)),
        funnel=expand(op.join(CRYPTIC_SET, "acceptor_funnel.tsv"),
                      stringency=list(CRYPTIC_STRINGENCY)),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        correlations="workflow/report/correlations.R",
        rmd="workflow/report/cryptic_acceptor_logos.Rmd",
    output:
        html=results("reports", "cryptic_acceptor_logos.html"),
    params:
        upstream=CRYPTIC["upstream_nt"],
        downstream=CRYPTIC["downstream_nt"],
        min_shift=CRYPTIC["min_shift_nt"],
        max_shift=CRYPTIC["max_shift_nt"],
        min_events=CRYPTIC["min_events_for_logo"],
        background=CRYPTIC["background_per_contrast"],
        draws=CRYPTIC["distance_draws"],
        information_draws=CRYPTIC["information_draws"],
        information_q=CRYPTIC["information_q"],
        cryptic_dir=CRYPTIC_DIR,
        stringency=",".join(CRYPTIC_STRINGENCY),
        commit=report_version("workflow/report/cryptic_acceptor_logos.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=60,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "cryptic_acceptor_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                cryptic_dir = '{params.cryptic_dir}',
                stringency = '{params.stringency}',
                distance_draws = {params.draws},
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                upstream_nt = {params.upstream},
                downstream_nt = {params.downstream},
                min_shift_nt = {params.min_shift},
                max_shift_nt = {params.max_shift},
                min_events_for_logo = {params.min_events},
                background_per_contrast = {params.background},
                information_draws = {params.information_draws},
                information_q = {params.information_q},
                commit = '{params.commit}'))"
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
        outliers="workflow/report/outliers.R",
        rmats_helpers="workflow/report/rmats.R",
        stats=EVENT_STATS,
        rmd="workflow/report/splicing_rmats.Rmd",
    output:
        html=results("reports", "splicing_rmats.html"),
    params:
        rmats_dir=RMATS_DIR,
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        distance_metric=RMATS["distance_metric"],
        top_genes=RMATS["top_genes"],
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
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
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
                min_reads_per_replicate = {params.min_reads},
                psi_floor = {params.psi_floor},
                min_mean_reads = {params.min_mean_reads},
                event_stats = '{input.stats}',
                distance_metric = '{params.distance_metric}',
                top_genes = {params.top_genes},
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
        literature=op.join(REFERENCE_DIR, "literature_genes.tsv"),
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmats_helpers="workflow/report/rmats.R",
        stats=EVENT_STATS,
        sharing_pairs=op.join(RMATS_DIR, "event_sharing_pairs.tsv"),
        sharing_sets=op.join(RMATS_DIR, "event_sharing_sets.tsv"),
        correlations="workflow/report/correlations.R",
        rmd="workflow/report/splicing_event_overlaps_across_edits.Rmd",
    output:
        html=results("reports", "splicing_event_overlaps_across_edits.html"),
    params:
        rmats_dir=RMATS_DIR,
        read_set=RMATS["sharing_read_set"],
        sharing_q=SHARING["q_value"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        commit=report_version("workflow/report/splicing_event_overlaps_across_edits.Rmd"),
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
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                manifest = '{input.manifest}',
                rmats_dir = '{params.rmats_dir}',
                conditions = '{input.conditions}',
                literature = '{input.literature}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                sharing_pairs = '{input.sharing_pairs}',
                sharing_sets = '{input.sharing_sets}',
                sharing_q = {params.sharing_q},
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                psi_floor = {params.psi_floor},
                min_mean_reads = {params.min_mean_reads},
                event_stats = '{input.stats}',
                commit = '{params.commit}'))"
        """


rule splicing_calibration_report:
    """How the splicing thresholds were chosen against the control comparison."""
    input:
        calibration=op.join(RMATS_DIR, "rmats_calibration.tsv"),
        sweep=(op.join(RMATS_DIR, "rmats_cstat_calibration.tsv")
               if cstat_values() else []),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        rmd="workflow/report/splicing_calibration.Rmd",
    output:
        html=results("reports", "splicing_calibration.html"),
    params:
        sweep=op.join(RMATS_DIR, "rmats_cstat_calibration.tsv"),
        read_set=CSTAT_SWEEP["read_set"],
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        cstat=RMATS["cstat"],
        commit=report_version("workflow/report/splicing_calibration.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "splicing", "splicing_calibration_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                calibration = '{input.calibration}',
                cstat_calibration = '{params.sweep}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                min_delta_psi = {params.min_delta_psi},
                min_reads_per_replicate = {params.min_reads},
                cstat = {params.cstat},
                commit = '{params.commit}'))"
        """


def splicing_targets():
    if not as_bool(RMATS["enabled"], "splicing.rmats.enabled"):
        return []
    targets = [
        results("reports", "splicing_rmats.html"),
        results("reports", "splicing_event_overlaps_across_edits.html"),
        results("reports", "splicing_calibration.html"),
        op.join(RMATS_DIR, "read_outcomes.txt"),
    ]
    if cryptic_enabled():
        targets.append(results("reports", "cryptic_acceptor_logos.html"))
    if tract_enabled():
        targets.append(op.join(TRACT_DIR, "acceptor_tract_summary.tsv"))
    return targets


def tract_enabled():
    return as_bool(TRACT.get("enabled", False), "splicing.rmats.tract.enabled")


rule acceptor_tract_sites:
    """One window per A3SS acceptor the control libraries use, per contrast.

    The anchor does not depend on the call, so a called event and a background
    event are measured the same way. Windows repeat across contrasts and the
    BED carries each one once. ADR 0030.
    """
    input:
        mats=expand(
            op.join(RMATS_DIR, CRYPTIC_READ_SET, "{contrast}", "A3SS.MATS.JC.txt"),
            contrast=sorted(RMATS_CONTRASTS),
        ),
        stats=EVENT_STATS,
    output:
        sites=op.join(TRACT_DIR, "acceptor_tract_sites.tsv"),
        bed=op.join(TRACT_DIR, "acceptor_tract_windows.bed"),
    params:
        fdr=RMATS["fdr"],
        min_delta_psi=RMATS["min_delta_psi"],
        min_reads=RMATS["min_reads_per_replicate"],
        psi_floor=EVENT_FILTER["psi_floor"],
        min_mean_reads=EVENT_FILTER["min_mean_reads"],
        upstream=TRACT.get("upstream_nt", 50),
        downstream=TRACT.get("downstream_nt", 3),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "acceptor_tract_sites.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/acceptor_tract.py sites \
            --mats {input.mats} \
            --event-stats {input.stats} \
            --sites {output.sites} \
            --bed {output.bed} \
            --fdr {params.fdr} \
            --min-delta-psi {params.min_delta_psi} \
            --min-reads-per-replicate {params.min_reads} \
            --psi-floor {params.psi_floor} \
            --min-mean-reads {params.min_mean_reads} \
            --upstream {params.upstream} \
            --downstream {params.downstream}
        """


rule acceptor_tract_features:
    """Tract features per acceptor, and the called against background test.

    getfasta -s reverse complements the minus strand windows, so the acceptor
    AG sits at the same offset in every sequence; the script fails the rule
    when that rate says otherwise.
    """
    input:
        bed=op.join(TRACT_DIR, "acceptor_tract_windows.bed"),
        sites=op.join(TRACT_DIR, "acceptor_tract_sites.tsv"),
        genome=GENOME_FASTA,
    output:
        fasta=temp(op.join(TRACT_DIR, "acceptor_tract_windows.fa")),
        features=op.join(TRACT_DIR, "acceptor_tract_features.tsv"),
        summary=op.join(TRACT_DIR, "acceptor_tract_summary.tsv"),
    params:
        upstream=TRACT.get("upstream_nt", 50),
        downstream=TRACT.get("downstream_nt", 3),
        near=TRACT.get("near_nt", 25),
        far=TRACT.get("far_nt", 40),
        margin=TRACT.get("margin_nt", 5),
        permutations=TRACT.get("permutations", 10000),
        bins=TRACT.get("coverage_bins", 10),
        seed=TRACT.get("seed", 1),
    threads: 1
    resources:
        mem_mb_per_cpu=16000,
        runtime=180,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "splicing", "acceptor_tract_features.log"),
    shell:
        """
        exec > {log} 2>&1
        bedtools getfasta -s -nameOnly \
            -fi {input.genome} -bed {input.bed} -fo {output.fasta}
        python workflow/scripts/acceptor_tract.py test \
            --sites {input.sites} \
            --fasta {output.fasta} \
            --features {output.features} \
            --summary {output.summary} \
            --upstream {params.upstream} \
            --downstream {params.downstream} \
            --near {params.near} \
            --far {params.far} \
            --margin {params.margin} \
            --permutations {params.permutations} \
            --bins {params.bins} \
            --seed {params.seed}
        """


rule splicing_all:
    input:
        splicing_targets(),
