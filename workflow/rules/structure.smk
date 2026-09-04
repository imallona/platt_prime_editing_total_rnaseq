"""Where the SF3B1 edits sit in the protein and in two spliceosome structures.

Nothing is predicted. The rules download two PDB entries and place each edit
relative to the branch point adenosine, the RNA and the SF3b partners, then a
report reads the table beside this run's splicing readouts. ADR 0029.
"""

STRUCTURE = config.get("structure", {})
STRUCTURE_DIR = op.join(RESOURCES, "structure")
STRUCTURE_OUT = results("structure")


def structure_enabled():
    return as_bool(STRUCTURE.get("enabled", False), "structure.enabled")


rule fetch_pdb_entry:
    """One mmCIF from the PDB, pinned by the checksum of the decompressed file.

    RCSB recompresses on the fly, so the archive's checksum is not stable; the
    file inside it is.
    """
    output:
        cif=op.join(STRUCTURE_DIR, "{entry}.cif"),
    params:
        url=lambda w: STRUCTURE["entries"][w.entry]["url"],
        sha256=lambda w: STRUCTURE["entries"][w.entry]["sha256"],
    wildcard_constraints:
        entry="|".join(STRUCTURE.get("entries", {"none": {}})),
    threads: 1
    resources:
        mem_mb_per_cpu=2000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "fetch_{entry}.log"),
    shell:
        """
        exec > {log} 2>&1
        curl --fail --location --retry 3 --max-time 600 "{params.url}" \\
            | gunzip -c > {output.cif}
        echo "{params.sha256}  {output.cif}" | sha256sum --check
        """


rule sf3b1_placement:
    """One row per edit against one RNA-bound entry and the RNA-free core.

    The UniProt entry is committed under config at a fixed entry version, so
    the numbering control does not move under the structures.
    """
    input:
        conditions=config["conditions"],
        uniprot=STRUCTURE["uniprot"],
        apo=op.join(STRUCTURE_DIR, STRUCTURE["apo"] + ".cif"),
        bound=op.join(STRUCTURE_DIR, "{bound}.cif"),
    output:
        placement=op.join(STRUCTURE_OUT, "sf3b1_placement_{bound}.tsv"),
        background=op.join(STRUCTURE_OUT, "sf3b1_background_{bound}.tsv"),
        pairs=op.join(STRUCTURE_OUT, "sf3b1_pairs_{bound}.tsv"),
        meta=op.join(STRUCTURE_OUT, "sf3b1_meta_{bound}.tsv"),
    params:
        apo=STRUCTURE["apo"],
        heat_4_8=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_8"]),
    wildcard_constraints:
        bound="|".join(STRUCTURE.get("bound", ["none"])),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_placement_{bound}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sf3b1_structure.py \
            --conditions {input.conditions} \
            --uniprot {input.uniprot} \
            --apo {input.apo} --apo-entry {params.apo} \
            --bound {input.bound} --bound-entry {wildcards.bound} \
            --heat-4-8 {params.heat_4_8} \
            --output {output.placement} \
            --background-output {output.background} \
            --pairs-output {output.pairs} \
            --meta-output {output.meta}
        """


rule sf3b1_pymol:
    """A PyMOL script colouring the edits on the core and one bound entry.

    The report draws 2D projections; this is the same colouring for anyone with
    PyMOL, and it is text, so it is reviewable.
    """
    input:
        placement=op.join(STRUCTURE_OUT, "sf3b1_placement_{bound}.tsv"),
        meta=op.join(STRUCTURE_OUT, "sf3b1_meta_{bound}.tsv"),
    output:
        pml=op.join(STRUCTURE_OUT, "sf3b1_edits_{bound}.pml"),
    params:
        heat_4_8=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_8"]),
    threads: 1
    resources:
        runtime=10,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_pymol_{bound}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sf3b1_pymol.py \
            --placement {input.placement} \
            --meta {input.meta} \
            --heat-4-8 {params.heat_4_8} \
            --output {output.pml}
        """


rule sf3b1_structure_report:
    input:
        placements=expand(op.join(STRUCTURE_OUT, "sf3b1_placement_{bound}.tsv"),
                          bound=STRUCTURE.get("bound", [])),
        backgrounds=expand(op.join(STRUCTURE_OUT, "sf3b1_background_{bound}.tsv"),
                           bound=STRUCTURE.get("bound", [])),
        pairs=expand(op.join(STRUCTURE_OUT, "sf3b1_pairs_{bound}.tsv"),
                     bound=STRUCTURE.get("bound", [])),
        pymol=expand(op.join(STRUCTURE_OUT, "sf3b1_edits_{bound}.pml"),
                     bound=STRUCTURE.get("bound", [])),
        summary=op.join(RMATS_DIR, "rmats_summary.tsv"),
        direction=op.join(CRYPTIC_DIR, CONFIGURED, "acceptor_direction_summary.tsv"),
        tract=op.join(TRACT_DIR, "acceptor_tract_summary.tsv"),
        differential=expand(
            op.join(EXPRESSION_DIR, "edger_dge_results_{contrast}.tsv"),
            contrast=sorted(EXPRESSION_CONTRASTS)),
        conditions=config["conditions"],
        palette=config["palette"],
        theme="workflow/report/theme.R",
        condition_names="workflow/report/conditions.R",
        correlations="workflow/report/correlations.R",
        rmd="workflow/report/sf3b1_structure.Rmd",
    output:
        html=results("reports", "sf3b1_structure.html"),
        figure=results("reports", "sf3b1_structure_figure.pdf"),
    params:
        bound=",".join(STRUCTURE.get("bound", [])),
        placements=lambda w, input: ",".join(input.placements),
        backgrounds=lambda w, input: ",".join(input.backgrounds),
        pairs=lambda w, input: ",".join(input.pairs),
        pymol=lambda w, input: ",".join(input.pymol),
        read_set=RMATS["sharing_read_set"],
        fdr=EXPRESSION["fdr"],
        heat_4_8=lambda w: "{}-{}".format(*config["sf3b1"]["windows"]["heat_4_8"]),
        differential_prefix=op.join(EXPRESSION_DIR, "edger_dge_results"),
        commit=report_version("workflow/report/sf3b1_structure.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_structure_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                bound = '{params.bound}',
                placements = '{params.placements}',
                backgrounds = '{params.backgrounds}',
                pairs = '{params.pairs}',
                pymol = '{params.pymol}',
                summary = '{input.summary}',
                direction = '{input.direction}',
                tract = '{input.tract}',
                differential = '{params.differential_prefix}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                heat_4_8 = '{params.heat_4_8}',
                figure = '{output.figure}',
                commit = '{params.commit}'))"
        """


def structure_targets():
    if not structure_enabled():
        return []
    return [results("reports", "sf3b1_structure.html")]


rule structure_all:
    input:
        structure_targets(),
