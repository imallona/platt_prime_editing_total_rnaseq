"""UCSC browser links for the events drawn as sashimi figures.

One link per event, over the event plus a flank, with the coverage tracks of
both sides of the contrast set to full. The hub carries stranded coverage and no
splicing model, so the link shows the reads and the sashimi figure shows the
junctions.

The event tables are the rMATS slices handed to rmats2sashimiplot, one per event
class, so a row here is a figure there.
"""

import argparse
import glob
import os.path as op
import re
from urllib.parse import quote

import pandas as pd

UCSC_CGI = "https://genome.ucsc.edu/cgi-bin/hgTracks"
# rMATS names every exon boundary with one of these suffixes, whatever the event
# class, so the span does not need a column list per class.
COORDINATE_COLUMN = re.compile(r"(Start_0base|End|ES|EE)$")


def coordinate_columns(columns):
    return [c for c in columns if COORDINATE_COLUMN.search(c)]


def event_span(row, columns, flank):
    """First and last base of an event, one based and inclusive, plus flank.

    rMATS writes exon starts zero based and ends one based, so the start is
    shifted by one and the end is left alone.
    """
    values = [int(row[c]) for c in columns]
    return max(1, min(values) + 1 - flank), max(values) + flank


def browser_url(hub_url, db, chrom, start, end, tracks):
    position = f"{chrom}:{start}-{end}"
    parts = [f"db={db}", f"hubUrl={quote(hub_url, safe='')}",
             f"position={quote(position, safe='')}"]
    parts += [f"{track}=full" for track in tracks]
    return f"{UCSC_CGI}?" + "&".join(parts)


def contrast_tracks(manifest, samples):
    """Condition ids on either side of each contrast, in manifest order.

    The hub names one composite per condition, so these are track names.
    """
    condition_of = dict(zip(samples["sample_id"], samples["condition_id"],
                            strict=True))
    tracks = {}
    for contrast, rows in manifest.groupby("contrast", sort=False):
        seen = []
        for sample_id in rows["sample_id"]:
            condition = condition_of.get(sample_id)
            if condition and condition not in seen:
                seen.append(condition)
        tracks[contrast] = seen
    return tracks


def read_events(path):
    """One rMATS event table, or an empty frame when only a header is there."""
    table = pd.read_table(path)
    return table if len(table) else None


def links_for_contrast(directory, contrast, tracks, hub_url, db, flank):
    rows = []
    for path in sorted(glob.glob(op.join(directory, "*.txt"))):
        event_class = op.basename(path)[: -len(".txt")]
        events = read_events(path)
        if events is None:
            continue
        columns = coordinate_columns(events.columns)
        if not columns:
            continue
        for _, event in events.iterrows():
            start, end = event_span(event, columns, flank)
            rows.append({
                "contrast": contrast,
                "event_class": event_class,
                "event_id": event["ID"],
                "gene": event["geneSymbol"],
                "chrom": event["chr"],
                "strand": event["strand"],
                "start": start,
                "end": end,
                "tracks": ",".join(tracks),
                "url": browser_url(hub_url, db, event["chr"], start, end,
                                   tracks),
            })
    return rows


def build_links(sashimi_dir, manifest, samples, hub_url, db, flank):
    tracks = contrast_tracks(manifest, samples)
    rows = []
    for contrast in sorted(tracks):
        directory = op.join(sashimi_dir, contrast)
        if not op.isdir(directory):
            continue
        rows += links_for_contrast(directory, contrast, tracks[contrast],
                                   hub_url, db, flank)
    columns = ["contrast", "event_class", "event_id", "gene", "chrom",
               "strand", "start", "end", "tracks", "url"]
    return pd.DataFrame(rows, columns=columns)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sashimi-dir", required=True)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--hub-url", required=True)
    parser.add_argument("--db", default="hg38")
    # Wide enough that the exons either side of the event are on screen.
    parser.add_argument("--flank", type=int, default=1000)
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    links = build_links(
        args.sashimi_dir,
        pd.read_table(args.manifest),
        pd.read_table(args.samples),
        args.hub_url,
        args.db,
        args.flank)
    links.to_csv(args.output, sep="\t", index=False)
    print(f"{len(links)} links over {links['contrast'].nunique()} contrasts")


if __name__ == "__main__":
    main()
