"""IGV session and sample attribute file over the sliced BAMs in results/igv.

`session.xml` carries a coverage, junction and alignment track per library,
coloured by condition from the shared palette, with the literature loci and the
18 edit sites as regions of interest. `attributes.txt` is an IGV sample
information file holding variant, consequence, fitness and editing efficiency.

Track ids are absolute paths, so moving results/igv needs the session rebuilt.
Alignments are coloured by first-of-pair strand, which on a dUTP library
separates reads by transcribed strand.
"""

import argparse
import csv
import re
from pathlib import Path
from xml.sax.saxutils import escape

# The attribute panel columns, in the order IGV draws them left to right.
ATTRIBUTES = ["variant", "consequence", "group", "fitness_day9", "fitness_day19",
              "editing_eff", "replicate", "clone", "read_length", "priority"]

# Which palette scope colours which attribute column. Columns absent here are
# drawn in IGV's own greys, which is what a continuous attribute wants.
ATTRIBUTE_SCOPES = {
    "variant": "condition",
    "consequence": "consequence",
    "group": "group",
    "fitness_day9": "fitness",
    "fitness_day19": "fitness",
}

SESSION_HEADER = '<?xml version="1.0" encoding="UTF-8" standalone="no"?>\n'


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_palette(path):
    palette = {}
    with open(path) as handle:
        rows = (line for line in handle if not line.startswith("#"))
        for row in csv.DictReader(rows, delimiter="\t"):
            palette[(row["scope"], row["key"])] = row["hex"]
    return palette


def rgb(hex_colour):
    value = hex_colour.lstrip("#")
    return ",".join(str(int(value[i:i + 2], 16)) for i in (0, 2, 4))


def residue(row):
    """Sort key putting the edits along the protein, N terminus first, controls last.

    The order every report uses.
    """
    if row["group"] != "edited":
        return (1, 0)
    match = re.search(r"\d+", row["condition_id"])
    return (0, int(match.group()) if match else 0)


def track_names(sample, condition_id, replicate):
    label = f"{condition_id} {replicate}"
    return {
        "alignment": label,
        "coverage": f"{label} coverage",
        "junctions": f"{label} junctions",
    }


def write_attributes(path, samples, palette):
    lines = ["#sampleTable", "\t".join(["Linking_id"] + ATTRIBUTES)]
    for sample in samples:
        values = [sample["row"].get(name, "") for name in ATTRIBUTES]
        for name in sample["names"].values():
            lines.append("\t".join([name] + values))

    lines.append("#colors")
    for attribute, scope in ATTRIBUTE_SCOPES.items():
        seen = {sample["row"].get(attribute, "") for sample in samples}
        for key in sorted(value for value in seen if value):
            colour = palette.get((scope, key))
            if colour:
                lines.append(f"{attribute}\t{key}\t{rgb(colour)}")

    Path(path).write_text("\n".join(lines) + "\n")


def regions_element(regions_bed, conditions):
    lines = ["    <Regions>"]
    with open(regions_bed) as handle:
        for row in csv.reader(handle, delimiter="\t"):
            chrom, start, end, name = row[0], row[1], row[2], row[3]
            lines.append(f'        <Region chromosome="{chrom}" start="{start}" '
                         f'end="{end}" description="{escape(name)}"/>')
    for row in conditions:
        if not row["genome_ref"]:
            continue
        start = int(row["pos"]) - 1
        label = (f'{row["condition_id"]} {row["genome_ref"]}>{row["genome_alt"]} '
                 f'({row["consequence"]})')
        lines.append(f'        <Region chromosome="{row["chrom"]}" start="{start}" '
                     f'end="{row["pos"]}" description="{escape(label)}"/>')
    lines.append("    </Regions>")
    return lines


def track_elements(sample, colour, options):
    """The tracks IGV makes of one BAM: coverage, junctions and reads.

    All libraries go into one panel. IGV gives every panel an equal share of the
    window, so 54 panels would leave each a few pixels tall.

    `snpThreshold` 0.02 splits the coverage bar into allele colours at any site
    above 2 percent, which shows an edit with the alignment tracks hidden. The
    RNA allele fractions here run from 2 to 60 percent, so IGV's default of 0.2
    would hide the weakest.

    `autoscaleGroup` puts the coverage tracks on one shared scale. Without it
    each scales to its own maximum and heights do not compare.
    """
    bam = sample["bam"]
    names = sample["names"]
    group = ' autoscaleGroup="coverage"' if options["autoscale_group"] else ""
    lines = [
        f'        <Track attributeKey="{escape(names["coverage"])}" autoScale="true"'
        f'{group} clazz="org.broad.igv.sam.CoverageTrack" color="{colour}"'
        f' fontSize="10" height="{options["coverage_height"]}"'
        f' id="{escape(bam)}_coverage"'
        f' name="{escape(names["coverage"])}" snpThreshold="0.02" visible="true">',
        '            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false"'
        ' maximum="100.0" minimum="0.0" type="LINEAR"/>',
        "        </Track>",
        f'        <Track attributeKey="{escape(names["junctions"])}" autoScale="false"'
        f' clazz="org.broad.igv.sam.SpliceJunctionTrack" color="{colour}"'
        f' fontSize="10" groupByStrand="false"'
        f' height="{options["junction_height"]}" maxdepth="50"'
        f' id="{escape(bam)}_junctions" name="{escape(names["junctions"])}"'
        ' visible="true"/>',
    ]
    # The read track is written even when hidden: IGV builds one from every BAM
    # resource regardless, and omitting the element leaves it unnamed, grey and
    # expanded to a thousand pixels.
    #
    # colorOption and showAllBases belong to RenderOptions; on Track they are
    # ignored. showAllBases off overrides the global preference, which paints
    # every base and hides the mismatches.
    #
    # experimentType must be RNA. IGV gates the RNA track menu items on it,
    # Sashimi Plot among them, and writes OTHER when it saves a session.
    lines += [
        f'        <Track attributeKey="{escape(names["alignment"])}"'
        f' clazz="org.broad.igv.sam.AlignmentTrack" color="{colour}"'
        ' displayMode="SQUISHED" experimentType="RNA" fontSize="10"'
        f' id="{escape(bam)}" name="{escape(names["alignment"])}"'
        f' visible="{"true" if options["alignments"] else "false"}">',
        '            <RenderOptions colorOption="FIRST_OF_PAIR_STRAND"'
        ' groupByOption="NONE" showAllBases="false" showMismatches="true"/>',
        "        </Track>",
    ]
    return lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", default="config/samples.tsv")
    parser.add_argument("--conditions", default="config/conditions.tsv")
    parser.add_argument("--palette", default="config/palette.tsv")
    parser.add_argument("--bam-dir", default="results/igv")
    parser.add_argument("--regions", default="results/igv/regions.bed")
    parser.add_argument("--session", default="results/igv/session.xml")
    parser.add_argument("--attributes", default="results/igv/attributes.txt")
    parser.add_argument("--genome", default="hg38")
    parser.add_argument("--locus", default="chr2:197402010-197402210",
                        help="opening view, by default the K700E site")
    parser.add_argument("--alignments", action="store_true",
                        help="show the read level tracks; 54 libraries then "
                             "stop fitting on a screen")
    parser.add_argument("--only", default="",
                        help="comma separated condition ids, for a focused session")
    parser.add_argument("--autoscale-group", action="store_true",
                        help="one shared coverage scale over all libraries")
    parser.add_argument("--coverage-height", type=int, default=30)
    parser.add_argument("--junction-height", type=int, default=40)
    parser.add_argument("--annotation", default="",
                        help="GTF to add as a track. IGV's own gene track is "
                             "NCBI RefSeq, not the GENCODE the calls used")
    args = parser.parse_args()
    wanted = {name for name in args.only.split(",") if name}

    palette = read_palette(args.palette)
    conditions = read_tsv(args.conditions)
    bam_dir = Path(args.bam_dir).resolve()

    # The attribute file describes every library with a BAM, whatever --only
    # selects, so two sessions built from the same directory can share it.
    everything = []
    for row in read_tsv(args.samples):
        bam = bam_dir / f'{row["sample_id"]}.bam'
        if not bam.exists():
            continue
        everything.append({
            "sample_id": row["sample_id"],
            "condition_id": row["condition_id"],
            "bam": str(bam),
            "row": dict(row, variant=row["condition_id"]),
            "names": track_names(row["sample_id"], row["condition_id"],
                                 row["replicate"]),
        })
    if not everything:
        raise SystemExit(f"no BAM in {bam_dir} matches {args.samples}")

    everything.sort(key=lambda s: (residue(s["row"]), s["condition_id"],
                                   s["row"]["replicate"]))
    write_attributes(args.attributes, everything, palette)

    samples = [s for s in everything
               if not wanted or s["condition_id"] in wanted]
    if not samples:
        raise SystemExit(f"--only {args.only} matches no library with a BAM")

    options = {
        "alignments": args.alignments,
        "autoscale_group": args.autoscale_group,
        "coverage_height": args.coverage_height,
        "junction_height": args.junction_height,
    }

    fallback = palette[("unknown", "fallback")]
    lines = [
        f'<Session genome="{args.genome}" hasGeneTrack="true"'
        f' hasSequenceTrack="true" locus="{args.locus}" version="8">',
        "    <Resources>",
    ]
    lines += [f'        <Resource path="{escape(sample["bam"])}"/>'
              for sample in samples]
    lines.append(f'        <Resource path="{escape(str(Path(args.attributes).resolve()))}"/>')
    annotation = str(Path(args.annotation).resolve()) if args.annotation else ""
    if annotation:
        lines.append(f'        <Resource path="{escape(annotation)}"/>')
    lines.append("    </Resources>")
    lines.append('    <Panel height="1000" name="DataPanel" width="1200">')
    if annotation:
        lines.append(
            f'        <Track attributeKey="GENCODE" clazz="org.broad.igv.track.FeatureTrack"'
            f' colorScale="ContinuousColorScale;0.0;0.0;255,255,255;0,0,178"'
            f' displayMode="EXPANDED" fontSize="10" height="120"'
            f' id="{escape(annotation)}" name="GENCODE" visible="true"/>')
    for sample in samples:
        colour = palette.get(("condition", sample["condition_id"]), fallback)
        lines += track_elements(sample, rgb(colour), options)
    lines.append("    </Panel>")
    lines += regions_element(args.regions, conditions)
    lines.append("    <HiddenAttributes>")
    lines += ['        <Attribute name="Linking_id"/>',
              '        <Attribute name="DATA FILE"/>',
              '        <Attribute name="DATA TYPE"/>',
              '        <Attribute name="NAME"/>',
              "    </HiddenAttributes>"]
    lines.append("</Session>")

    Path(args.session).write_text(SESSION_HEADER + "\n".join(lines) + "\n")
    print(f"{len(samples)} libraries into {args.session}")
    print(f"attribute panel columns: {', '.join(ATTRIBUTES)}")


if __name__ == "__main__":
    main()
