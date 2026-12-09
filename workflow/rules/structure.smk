STRUCTURE = config.get("structure", {})
STRUCTURE_DIR = op.join(RESOURCES, "structure")
STRUCTURE_OUT = results("structure")
HEAT_REPEATS = STRUCTURE.get("heat_repeats", "config/sf3b1_heat_repeats_cretu2016.tsv")


def structure_enabled():
    return as_bool(STRUCTURE.get("enabled", False), "structure.enabled")


rule fetch_pdb_entry:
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
