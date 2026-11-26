"""Where the SF3B1 edits sit in the protein and in two spliceosome structures.

Nothing is predicted. The rules download two PDB entries and place each edit
relative to the branch point adenosine, the RNA and the SF3b partners, then a
report reads the table beside this run's splicing readouts. ADR 0029.
"""

STRUCTURE = config.get("structure", {})
STRUCTURE_DIR = op.join(RESOURCES, "structure")
STRUCTURE_OUT = results("structure")
# The HEAT repeats of Cretu et al. 2016, Supplemental Data S1, as a tracked
# table; the residue numbering is UniProt's in every entry, so one table serves
# all of them. ADR 0051.
HEAT_REPEATS = STRUCTURE.get("heat_repeats", "config/sf3b1_heat_repeats_cretu2016.tsv")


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
        heat_repeats=HEAT_REPEATS,
        apo=op.join(STRUCTURE_DIR, STRUCTURE["apo"] + ".cif"),
        bound=op.join(STRUCTURE_DIR, "{bound}.cif"),
        script="workflow/scripts/sf3b1_structure.py",
        helper="workflow/scripts/mmcif.py",
    output:
        placement=op.join(STRUCTURE_OUT, "sf3b1_placement_{bound}.tsv"),
        background=op.join(STRUCTURE_OUT, "sf3b1_background_{bound}.tsv"),
        pairs=op.join(STRUCTURE_OUT, "sf3b1_pairs_{bound}.tsv"),
        meta=op.join(STRUCTURE_OUT, "sf3b1_meta_{bound}.tsv"),
    params:
        apo=STRUCTURE["apo"],
        heat_4_7=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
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
            --heat-4-7 {params.heat_4_7} \
            --heat-repeats {input.heat_repeats} \
            --output {output.placement} \
            --background-output {output.background} \
            --pairs-output {output.pairs} \
            --meta-output {output.meta}
        """


rule sf3b1_heat_repeats:
    """Deprecated as the source of the repeats, which is HEAT_REPEATS (ADR 0051).

    Pairs one entry's helices into 20 repeats, as a check of the published
    ranges against a structure. No rule reads the output, so it runs only when
    asked for by name. An entry with a helix missing from its records fails
    the antiparallel check (5IFE lacks residues 1093 to 1107).
    """
    input:
        cif=op.join(STRUCTURE_DIR, "{entry}.cif"),
        script="workflow/scripts/sf3b1_heat_repeats.py",
        helper="workflow/scripts/mmcif.py",
    output:
        op.join(STRUCTURE_OUT, "sf3b1_heat_repeats_{entry}.tsv"),
    wildcard_constraints:
        entry="|".join(STRUCTURE.get("entries", {"none": {}})),
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=10,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_heat_repeats_{entry}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sf3b1_heat_repeats.py \
            --cif {input.cif} --entry {wildcards.entry} --output {output}
        """


SUGP1 = STRUCTURE.get("sugp1", {})
SUGP1_EDITS = op.join(STRUCTURE_OUT, "sf3b1_sugp1_edits.tsv")


def sugp1_enabled():
    return structure_enabled() and bool(SUGP1)


rule sf3b1_sugp1_interface:
    """Distance of every SF3B1 residue and edit to SUGP1 in the predicted complex. ADR 0045."""
    input:
        cif=lambda w: op.join(STRUCTURE_DIR, SUGP1["model"] + ".cif"),
        conditions=config["conditions"],
        script="workflow/scripts/sf3b1_sugp1_interface.py",
        helper="workflow/scripts/mmcif.py",
    output:
        residues=op.join(STRUCTURE_OUT, "sf3b1_sugp1_residues.tsv"),
        edits=SUGP1_EDITS,
    params:
        contact=lambda w: SUGP1["contact_A"],
        neighbouring=lambda w: SUGP1["neighbouring_A"],
    threads: 1
    resources:
        mem_mb_per_cpu=4000,
        runtime=10,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_sugp1_interface.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sf3b1_sugp1_interface.py \
            --cif {input.cif} --conditions {input.conditions} \
            --contact-A {params.contact} --neighbouring-A {params.neighbouring} \
            --residues-output {output.residues} --edits-output {output.edits}
        """


rule sf3b1_pymol:
    """A PyMOL script colouring the edits on the core and one bound entry.

    The report draws 2D projections; this is the same colouring for anyone with
    PyMOL, and it is text, so it is reviewable.
    """
    input:
        placement=op.join(STRUCTURE_OUT, "sf3b1_placement_{bound}.tsv"),
        meta=op.join(STRUCTURE_OUT, "sf3b1_meta_{bound}.tsv"),
        heat_repeats=HEAT_REPEATS,
    output:
        pml=op.join(STRUCTURE_OUT, "sf3b1_edits_{bound}.pml"),
    params:
        heat_4_7=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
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
            --heat-repeats {input.heat_repeats} \
            --heat-4-7 {params.heat_4_7} \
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
        heat_repeats=HEAT_REPEATS,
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
        heat_4_7=lambda w: "{}-{}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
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
                heat_repeats = '{input.heat_repeats}',
                summary = '{input.summary}',
                direction = '{input.direction}',
                tract = '{input.tract}',
                differential = '{params.differential_prefix}',
                conditions = '{input.conditions}',
                palette = '{input.palette}',
                read_set = '{params.read_set}',
                fdr = {params.fdr},
                heat_4_7 = '{params.heat_4_7}',
                figure = '{output.figure}',
                commit = '{params.commit}'))"
        """


MUTANTS = STRUCTURE.get("mutants", {})


rule sf3b1_mutant_shift:
    """One mutant entry superposed on the wild type: what moved. ADR 0031."""
    input:
        conditions=config["conditions"],
        uniprot=STRUCTURE["uniprot"],
        heat_repeats=HEAT_REPEATS,
        wild_type=op.join(STRUCTURE_DIR, STRUCTURE.get("wild_type", "none") + ".cif"),
        mutant=op.join(STRUCTURE_DIR, "{mutant}.cif"),
    output:
        residues=op.join(STRUCTURE_OUT, "sf3b1_shift_residues_{mutant}.tsv"),
        nucleotides=op.join(STRUCTURE_OUT, "sf3b1_shift_nucleotides_{mutant}.tsv"),
        edits=op.join(STRUCTURE_OUT, "sf3b1_shift_edits_{mutant}.tsv"),
        meta=op.join(STRUCTURE_OUT, "sf3b1_shift_meta_{mutant}.tsv"),
    params:
        wild_type=STRUCTURE.get("wild_type", "none"),
        substitution=lambda w: MUTANTS[w.mutant],
        rmsd_ceiling=STRUCTURE.get("rmsd_ceiling_A", 2.0),
        heat_4_7=lambda w: "{} {}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
    wildcard_constraints:
        mutant="|".join(MUTANTS or ["none"]),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/utils.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_mutant_shift_{mutant}.log"),
    shell:
        """
        exec > {log} 2>&1
        python workflow/scripts/sf3b1_mutant_shift.py \
            --conditions {input.conditions} \
            --uniprot {input.uniprot} \
            --wild-type {input.wild_type} --wild-type-entry {params.wild_type} \
            --mutant {input.mutant} --mutant-entry {wildcards.mutant} \
            --substitution {params.substitution} \
            --rmsd-ceiling {params.rmsd_ceiling} \
            --heat-4-7 {params.heat_4_7} \
            --heat-repeats {input.heat_repeats} \
            --residues-output {output.residues} \
            --nucleotides-output {output.nucleotides} \
            --edits-output {output.edits} \
            --meta-output {output.meta}
        """


rule sf3b1_mutant_structures_report:
    """Reads nothing from the run, so it renders on a laptop from the PDB files."""
    input:
        residues=expand(op.join(STRUCTURE_OUT, "sf3b1_shift_residues_{mutant}.tsv"),
                        mutant=sorted(MUTANTS)),
        nucleotides=expand(op.join(STRUCTURE_OUT, "sf3b1_shift_nucleotides_{mutant}.tsv"),
                           mutant=sorted(MUTANTS)),
        edits=expand(op.join(STRUCTURE_OUT, "sf3b1_shift_edits_{mutant}.tsv"),
                     mutant=sorted(MUTANTS)),
        meta=expand(op.join(STRUCTURE_OUT, "sf3b1_shift_meta_{mutant}.tsv"),
                    mutant=sorted(MUTANTS)),
        palette=config["palette"],
        theme="workflow/report/theme.R",
        rmd="workflow/report/sf3b1_mutant_structures.Rmd",
    output:
        html=results("reports", "sf3b1_mutant_structures.html"),
    params:
        residues=lambda w, input: ",".join(input.residues),
        nucleotides=lambda w, input: ",".join(input.nucleotides),
        edits=lambda w, input: ",".join(input.edits),
        meta=lambda w, input: ",".join(input.meta),
        heat_4_7=lambda w: "{}-{}".format(*config["sf3b1"]["windows"]["heat_4_7"]),
        commit=report_version("workflow/report/sf3b1_mutant_structures.Rmd"),
    threads: 1
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    conda:
        "../envs/qc-report.yaml"
    log:
        op.join(LOGS, "structure", "sf3b1_mutant_structures_report.log"),
    shell:
        """
        exec > {log} 2>&1
        Rscript -e "rmarkdown::render(
            input = normalizePath('{input.rmd}'),
            output_file = basename('{output.html}'),
            output_dir = normalizePath(dirname('{output.html}')),
            knit_root_dir = getwd(),
            params = list(
                residues = '{params.residues}',
                nucleotides = '{params.nucleotides}',
                edits = '{params.edits}',
                meta = '{params.meta}',
                palette = '{input.palette}',
                heat_4_7 = '{params.heat_4_7}',
                commit = '{params.commit}'))"
        """


def structure_targets():
    if not structure_enabled():
        return []
    targets = [results("reports", "sf3b1_structure.html")]
    if MUTANTS:
        targets.append(results("reports", "sf3b1_mutant_structures.html"))
    return targets


rule structure_all:
    input:
        structure_targets(),
