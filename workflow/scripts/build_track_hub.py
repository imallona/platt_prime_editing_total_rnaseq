"""Write a UCSC track hub over the stranded coverage bigwigs.

One composite per condition; within it each library is a two-track overlay with
forward coverage up and reverse down from the same baseline, so sense and
antisense intronic signal never land in the same pixel.

bigDataUrl paths are relative to the directory holding trackDb.txt, which is
<hub-dir>/<ucsc-db>, not to the hub root. They are derived from where the
bigwigs actually sit, so the served root has to hold both the hub directory and
the coverage directory. --bigwig-prefix overrides that with a literal prefix,
which is what a deployment serving the bigwigs from another host needs.

Labels carry the variant, replicate, clone and editing efficiency rather than the
internal library id, which reads as nothing in a browser.
"""

import argparse
import io
import os
from pathlib import Path

import pandas as pd


def read_palette(path):
    """scope, key, hex from config/palette.tsv, as {scope: {key: 'R,G,B'}}.

    UCSC takes a decimal triple, so the hex is converted here.

    Only whole comment lines are skipped; a comment character would also strip
    the hex values, which start with the same character.
    """
    with open(path) as handle:
        rows = [line for line in handle if not line.startswith("#")]
    table = pd.read_table(io.StringIO("".join(rows)), dtype=str)
    palette = {}
    for _, row in table.iterrows():
        rgb = tuple(int(row["hex"].lstrip("#")[i:i + 2], 16) for i in (0, 2, 4))
        palette.setdefault(row["scope"], {})[row["key"]] = ",".join(map(str, rgb))
    return palette


# UCSC truncates past these without saying so, so labels are clipped here.
SHORT_LABEL_MAX = 17
LONG_LABEL_MAX = 80

# The denominator is every mapped read, residual rRNA included, so a library with
# poorer depletion sits lower for that reason alone.
NORMALIZATION = "RPM over all mapped reads, rRNA included"


def clip(text, limit):
    """Cut at the last space before the limit, so no word is left half written."""
    if len(text) <= limit:
        return text
    cut = text[:limit].rstrip()
    space = cut.rfind(" ")
    return cut[:space].rstrip(" ,") if space > limit // 2 else cut


def library_label(sample):
    """Variant and replicate, which is what a reader recognises."""
    return f"{sample['condition_id']} {sample['replicate']}"


def library_description(sample):
    million = float(sample["pf_clusters"]) / 1e6
    if sample["group"] == "control":
        detail = f"{sample['consequence']} control"
    else:
        detail = f"{sample['consequence']}, {float(sample['editing_eff']):.0f}% edited"
    flag = f" [{sample['qc_flag']}]" if sample["qc_flag"] else ""
    return (f"{library_label(sample)}, {detail}, clone {sample['clone']}, "
            f"{million:.0f}M reads{flag}")


def condition_color(palette, condition, consequence):
    """Colour carries the condition, falling back to its consequence class."""
    if condition in palette["condition"]:
        return palette["condition"][condition]
    return palette["consequence"].get(consequence,
                                      palette["unknown"]["fallback"])


# hubCheck reports a hub without one as a problem and exits non-zero.
DESCRIPTION_FILE = "description.html"


def write_hub(path, name, email, short_label, long_label):
    path.write_text(
        f"hub {name}\n"
        f"shortLabel {short_label}\n"
        f"longLabel {long_label}\n"
        f"genomesFile genomes.txt\n"
        f"email {email}\n"
        f"descriptionUrl {DESCRIPTION_FILE}\n"
        f"useOneFile off\n"
    )


def write_description(path, long_label, email, samples, normalization):
    """The overview page UCSC shows when a reader opens the hub."""
    conditions = samples["condition_id"].nunique()
    path.write_text(
        "<h2>SF3B1 prime editing</h2>\n"
        f"<p>{long_label}.</p>\n"
        f"<p>{len(samples)} libraries in {conditions} conditions, one composite "
        "per condition. Within a condition each library is an overlay with "
        "forward coverage above the baseline and reverse below it.</p>\n"
        f"<p>Coverage is {normalization}, so track heights are not comparable "
        "between libraries: one with more residual rRNA sits lower for that "
        "reason alone.</p>\n"
        f"<p>Contact: {email}</p>\n"
    )


def write_genomes(path, ucsc_db, default_pos=None):
    """genomes.txt takes the UCSC database name, hg38, not the assembly GRCh38.

    An assembly name here is not recognised and the hub fails to load before any
    bigwig is read.

    default_pos is where the browser opens. Without it UCSC lands wherever the
    session was left, which for a first-time reader is chr1.
    """
    lines = [f"genome {ucsc_db}", f"trackDb {ucsc_db}/trackDb.txt"]
    if default_pos:
        lines.append(f"defaultPos {default_pos}")
    path.write_text("\n".join(lines) + "\n")


def composite_stanza(condition, rows, palette, bigwig_prefix, bin_size=1):
    """Return the trackDb text for one condition."""
    group = rows.iloc[0]["group"]
    consequence = rows.iloc[0]["consequence"]
    color = condition_color(palette, condition, consequence)
    priority = rows.iloc[0]["priority"] == "TRUE"

    lines = [
        f"track {condition}",
        "compositeTrack on",
        f"shortLabel {clip(condition, SHORT_LABEL_MAX)}",
        "longLabel " + clip(f"{condition}, {consequence} {group}, "
                            f"{len(rows)} replicates", LONG_LABEL_MAX),
        "type bigWig",
        "autoScale group",
        "maxHeightPixels 100:40:8",
        f"visibility {'full' if priority else 'hide'}",
        f"color {color}",
        "",
    ]

    resolution = f", {bin_size} bp bins" if bin_size > 1 else ""

    for _, sample in rows.iterrows():
        sample_id = sample["sample_id"]
        label = library_label(sample)
        lines += [
            f"    track {sample_id}_overlay",
            f"    parent {condition}",
            "    container multiWig",
            f"    shortLabel {clip(label, SHORT_LABEL_MAX)}",
            "    longLabel " + clip(library_description(sample), LONG_LABEL_MAX),
            "    type bigWig",
            "    aggregate transparentOverlay",
            "    showSubtrackColorOnUi on",
            "    autoScale group",
            "    maxHeightPixels 100:40:8",
            "",
        ]
        for strand, sign_color in (("forward", color), ("reverse", "0,0,0")):
            abbreviation = "fwd" if strand == "forward" else "rev"
            lines += [
                f"        track {sample_id}_{strand}",
                f"        parent {sample_id}_overlay",
                f"        bigDataUrl {bigwig_prefix}/{sample_id}.{strand}.bw",
                "        shortLabel " + clip(f"{label} {abbreviation}",
                                              SHORT_LABEL_MAX),
                "        longLabel " + clip(
                    f"{label} {strand} strand, {NORMALIZATION}"
                    f"{resolution}", LONG_LABEL_MAX),
                "        type bigWig",
                f"        color {sign_color}",
                # Reverse strand transcripts are drawn below the baseline so
                # sense and antisense signal never overlap in the same pixel.
                f"        negateValues {'on' if strand == 'reverse' else 'off'}",
                "",
            ]

    return "\n".join(lines)


def bigwig_prefix(hub_dir, ucsc_db, bigwig_dir):
    """Path a browser follows from trackDb.txt to the bigwigs.

    trackDb.txt sits in <hub_dir>/<ucsc_db>, so the prefix is two levels away
    from the hub root, not one. The served root has to contain both the hub
    directory and whatever this path walks up into.
    """
    return os.path.relpath(Path(bigwig_dir).resolve(),
                           (Path(hub_dir) / ucsc_db).resolve())


def unresolved_urls(trackdb_path):
    """bigDataUrl entries in trackDb.txt that name no file on disk.

    Only relative entries are checked; an http or ftp prefix points at another
    host and cannot be resolved here. UCSC reports a hub whose bigDataUrl are
    all broken as an empty hub with no error, so this is checked before the hub
    is served rather than in the browser.
    """
    base = Path(trackdb_path).parent
    missing = []
    for line in Path(trackdb_path).read_text().splitlines():
        stripped = line.strip()
        if not stripped.startswith("bigDataUrl "):
            continue
        url = stripped[len("bigDataUrl "):]
        if "://" in url:
            continue
        if not (base / url).exists():
            missing.append(url)
    return missing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--bigwig-dir", required=True)
    parser.add_argument("--hub-dir", required=True)
    parser.add_argument("--ucsc-db", required=True,
                        help="UCSC database name, for example hg38")
    parser.add_argument("--hub-name", default="sf3b1_prime_editing")
    parser.add_argument("--email", required=True)
    parser.add_argument("--bin-size", type=int, default=1,
                        help="bases per bigwig value, named in the track labels")
    parser.add_argument("--palette", required=True,
                        help="config/palette.tsv, shared with the reports")
    parser.add_argument("--bigwig-prefix", default=None,
                        help="literal path or URL from trackDb.txt to the "
                             "bigwigs. Derived from --bigwig-dir when omitted")
    parser.add_argument("--default-pos",
                        help="locus the browser opens at, for example "
                             "chr2:197390000-197440000")
    args = parser.parse_args()

    # An empty qc_flag reads back as NaN, which is truthy and would put "[nan]"
    # on every unflagged track.
    samples = pd.read_table(args.samples, dtype=str).fillna("")
    palette = read_palette(args.palette)
    present = {
        path.name.split(".")[0]
        for path in Path(args.bigwig_dir).glob("*.forward.bw")
    }
    samples = samples[samples["sample_id"].isin(present)]
    if samples.empty:
        raise SystemExit(f"no bigwig found under {args.bigwig_dir}")

    hub_dir = Path(args.hub_dir)
    (hub_dir / args.ucsc_db).mkdir(parents=True, exist_ok=True)
    prefix = args.bigwig_prefix or bigwig_prefix(
        hub_dir, args.ucsc_db, args.bigwig_dir)

    write_hub(
        hub_dir / "hub.txt",
        args.hub_name,
        args.email,
        "SF3B1 prime editing",
        "SF3B1 prime edited HAP1, day 6, stranded total RNA-seq coverage",
    )
    write_genomes(hub_dir / "genomes.txt", args.ucsc_db, args.default_pos)
    write_description(hub_dir / DESCRIPTION_FILE,
                      "SF3B1 prime edited HAP1, day 6, stranded total RNA-seq",
                      args.email, samples, NORMALIZATION)

    # Controls first, so the browser opens with the baseline at the top.
    order = sorted(
        samples["condition_id"].unique(),
        key=lambda c: (samples[samples["condition_id"] == c].iloc[0]["group"] != "control", c),
    )
    stanzas = [
        composite_stanza(condition,
                         samples[samples["condition_id"] == condition]
                         .sort_values("replicate"),
                         palette, prefix, args.bin_size)
        for condition in order
    ]
    trackdb = hub_dir / args.ucsc_db / "trackDb.txt"
    trackdb.write_text("\n".join(stanzas))

    missing = unresolved_urls(trackdb)
    if missing:
        raise SystemExit(
            f"{len(missing)} bigDataUrl entries resolve to nothing from "
            f"{trackdb.parent}, first is {missing[0]}")

    print(f"hub for {len(samples)} libraries in {len(order)} conditions "
          f"under {hub_dir}, bigwigs at {prefix}")
    print("serve the directory the prefix walks up into, and give UCSC the URL "
          f"of {hub_dir.name}/hub.txt")


if __name__ == "__main__":
    main()
