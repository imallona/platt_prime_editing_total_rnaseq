"""Write a UCSC track hub over the stranded coverage bigwigs.

One composite per condition; within it each library is a two-track overlay with
forward coverage up and reverse down from the same baseline, so sense and
antisense intronic signal never land in the same pixel.

bigDataUrl paths are relative. UCSC fetches a hub over http, so the directory
has to be served and UCSC given the URL of hub.txt.
"""

import argparse
from pathlib import Path

import pandas as pd

# Controls are grey, the literature hotspot is red, the other priority variants
# are distinguishable from it and from each other.
CONDITION_COLORS = {
    "K700E": "204,0,0",
    "T358A": "0,102,204",
    "L747W": "0,153,51",
    "A1076V": "204,102,0",
}
CONTROL_COLOR = "128,128,128"
OTHER_COLOR = "102,0,153"


def condition_color(condition, group):
    if condition in CONDITION_COLORS:
        return CONDITION_COLORS[condition]
    return CONTROL_COLOR if group == "control" else OTHER_COLOR


def write_hub(path, name, email, short_label, long_label):
    path.write_text(
        f"hub {name}\n"
        f"shortLabel {short_label}\n"
        f"longLabel {long_label}\n"
        f"genomesFile genomes.txt\n"
        f"email {email}\n"
        f"useOneFile off\n"
    )


def write_genomes(path, assembly):
    path.write_text(f"genome {assembly}\ntrackDb {assembly}/trackDb.txt\n")


def composite_stanza(condition, rows, bigwig_prefix):
    """Return the trackDb text for one condition."""
    group = rows.iloc[0]["group"]
    consequence = rows.iloc[0]["consequence"]
    color = condition_color(condition, group)
    priority = rows.iloc[0]["priority"] == "TRUE"

    lines = [
        f"track {condition}",
        "compositeTrack on",
        f"shortLabel {condition}",
        f"longLabel {condition} ({consequence}, {group}), "
        f"{len(rows)} replicates, CPM normalised",
        "type bigWig",
        "autoScale group",
        "maxHeightPixels 100:40:8",
        f"visibility {'full' if priority else 'hide'}",
        f"color {color}",
        "",
    ]

    for _, sample in rows.iterrows():
        sample_id = sample["sample_id"]
        flag = f" [{sample['qc_flag']}]" if sample["qc_flag"] else ""
        lines += [
            f"    track {sample_id}_overlay",
            f"    parent {condition}",
            "    container multiWig",
            f"    shortLabel {sample_id}",
            f"    longLabel {sample_id}, {condition} {sample['replicate']}, "
            f"editing efficiency {float(sample['editing_eff']):.0f} percent{flag}",
            "    type bigWig",
            "    aggregate transparentOverlay",
            "    showSubtrackColorOnUi on",
            "    autoScale group",
            "    maxHeightPixels 100:40:8",
            "",
        ]
        for strand, sign_color in (("forward", color), ("reverse", "0,0,0")):
            lines += [
                f"        track {sample_id}_{strand}",
                f"        parent {sample_id}_overlay",
                f"        bigDataUrl {bigwig_prefix}/{sample_id}.{strand}.bw",
                f"        shortLabel {sample_id} {strand[:3]}",
                f"        longLabel {sample_id} {strand} strand coverage",
                "        type bigWig",
                f"        color {sign_color}",
                # Reverse strand transcripts are drawn below the baseline so
                # sense and antisense signal never overlap in the same pixel.
                f"        negateValues {'on' if strand == 'reverse' else 'off'}",
                "",
            ]

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--bigwig-dir", required=True)
    parser.add_argument("--hub-dir", required=True)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--hub-name", default="sf3b1_prime_editing")
    parser.add_argument("--email", required=True)
    parser.add_argument("--bigwig-prefix", default="../coverage",
                        help="path from trackDb.txt to the bigwigs, as UCSC "
                             "will resolve it once the hub is served")
    args = parser.parse_args()

    samples = pd.read_table(args.samples, dtype=str)
    present = {
        path.name.split(".")[0]
        for path in Path(args.bigwig_dir).glob("*.forward.bw")
    }
    samples = samples[samples["sample_id"].isin(present)]
    if samples.empty:
        raise SystemExit(f"no bigwig found under {args.bigwig_dir}")

    hub_dir = Path(args.hub_dir)
    (hub_dir / args.assembly).mkdir(parents=True, exist_ok=True)

    write_hub(
        hub_dir / "hub.txt",
        args.hub_name,
        args.email,
        "SF3B1 prime editing",
        "SF3B1 prime edited HAP1, day 6, stranded total RNA-seq coverage",
    )
    write_genomes(hub_dir / "genomes.txt", args.assembly)

    # Controls first, so the browser opens with the baseline at the top.
    order = sorted(
        samples["condition_id"].unique(),
        key=lambda c: (samples[samples["condition_id"] == c].iloc[0]["group"] != "control", c),
    )
    stanzas = [
        composite_stanza(condition,
                         samples[samples["condition_id"] == condition]
                         .sort_values("replicate"),
                         args.bigwig_prefix)
        for condition in order
    ]
    (hub_dir / args.assembly / "trackDb.txt").write_text("\n".join(stanzas))

    print(f"hub for {len(samples)} libraries in {len(order)} conditions "
          f"under {hub_dir}")
    print("serve this directory over http and give UCSC the URL of hub.txt")


if __name__ == "__main__":
    main()
