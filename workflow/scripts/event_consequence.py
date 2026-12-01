"""Protein coding consequence of each significant event, from the annotation.

The coordinates are read back from the event key, which rmats_tables.event_key
builds from the class's coordinate columns in sorted order. Against the CDS of
the gene's coding transcripts an event is:

- outside CDS: its alternative segment lies outside every coding span;
- retained intron: a retained intron inside a coding span, prone to a premature
  stop whatever its length;
- frameshift: an alternative segment whose length is not a multiple of 3;
- in frame: otherwise.

The productive form is the one the annotated CDS carries: for SE and MXE the
exon that overlaps a CDS, for A3SS and A5SS the splice site at an annotated CDS
boundary. The other form is non-productive; `ambiguous` where both or neither
are annotated. rMATS inclusion is the exon for SE, the long form for A3SS and
A5SS, the retained intron for RI and the first exon for MXE, so a positive
deltaPSI moves the edit toward inclusion. ADR 0041.
"""

import argparse
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

ATTRIBUTE_PATTERN = re.compile(r'(\S+) "([^"]*)"')
COORDINATE_PATTERN = r"(Start_0base|End|ES|EE)$"
CLASS_COLUMNS = {
    "SE": ["exonStart_0base", "exonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
    "RI": ["riExonStart_0base", "riExonEnd", "upstreamES", "upstreamEE",
           "downstreamES", "downstreamEE"],
    "A3SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "A5SS": ["longExonStart_0base", "longExonEnd", "shortES", "shortEE",
             "flankingES", "flankingEE"],
    "MXE": ["1stExonStart_0base", "1stExonEnd", "2ndExonStart_0base", "2ndExonEnd",
            "upstreamES", "upstreamEE", "downstreamES", "downstreamEE"],
}
PTC_PRONE = ("frameshift", "retained intron")


def parse_key(key, event_class):
    """Chromosome, strand and a column to 0-based value map from an event key."""
    columns = sorted(c for c in CLASS_COLUMNS[event_class] if re.search(COORDINATE_PATTERN, c))
    parts = key.split(":")
    if len(parts) != len(columns) + 2:
        raise ValueError(f"{key} does not have the {event_class} coordinates")
    return parts[0], parts[1], dict(zip(columns, map(int, parts[2:]), strict=True))


class CodingAnnotation:
    """CDS pieces per protein coding transcript, per gene, 1-based inclusive."""

    def __init__(self, cds):
        self.spans = defaultdict(list)
        self.pieces = defaultdict(list)
        self.starts = defaultdict(set)
        self.ends = defaultdict(set)
        for (gene, _transcript), blocks in cds.items():
            self.spans[gene].append((min(s for s, _ in blocks), max(e for _, e in blocks)))
            for start, end in blocks:
                self.pieces[gene].append((start, end))
                self.starts[gene].add(start)
                self.ends[gene].add(end)

    @classmethod
    def from_gtf(cls, path, genes):
        cds = defaultdict(list)
        with open(path) as handle:
            for line in handle:
                if "\tCDS\t" not in line:
                    continue
                fields = line.split("\t")
                attributes = dict(ATTRIBUTE_PATTERN.findall(fields[8]))
                gene = attributes.get("gene_id")
                if gene not in genes:
                    continue
                # An NMD transcript annotates CDS up to its premature stop, so
                # a poison exon looks coding unless these are left out.
                if attributes.get("transcript_type") != "protein_coding":
                    continue
                cds[(gene, attributes.get("transcript_id"))].append(
                    (int(fields[3]), int(fields[4])))
        return cls(cds)

    def in_coding_span(self, gene, start, end):
        return any(low <= start and end <= high for low, high in self.spans[gene])

    def overlaps_cds(self, gene, start, end):
        return any(start <= high and low <= end for low, high in self.pieces[gene])

    def boundary(self, gene, position, side):
        return position in (self.starts[gene] if side == "start" else self.ends[gene])


def productive_by_boundary(long_annotated, short_annotated):
    if short_annotated and not long_annotated:
        return "inclusion"
    if long_annotated and not short_annotated:
        return "skipping"
    return "ambiguous"


def classify(event_class, key, gene, annotation):
    """(alternative length, consequence, non-productive form) of one event."""
    _, _, c = parse_key(key, event_class)
    if event_class == "SE":
        start, end = c["exonStart_0base"] + 1, c["exonEnd"]
        length = end - start + 1
        coding = annotation.in_coding_span(gene, start, end)
        nonproductive = "skipping" if annotation.overlaps_cds(gene, start, end) else "inclusion"
    elif event_class == "RI":
        start, end = c["upstreamEE"] + 1, c["downstreamES"]
        length = end - start + 1
        coding = annotation.in_coding_span(gene, start, end)
        nonproductive = "inclusion"
    elif event_class in ("A3SS", "A5SS"):
        long_start, long_end = c["longExonStart_0base"] + 1, c["longExonEnd"]
        short_start, short_end = c["shortES"] + 1, c["shortEE"]
        if long_start < short_start:
            start, end = long_start, short_start - 1
            nonproductive = productive_by_boundary(
                annotation.boundary(gene, long_start, "start"),
                annotation.boundary(gene, short_start, "start"))
        else:
            start, end = short_end + 1, long_end
            nonproductive = productive_by_boundary(
                annotation.boundary(gene, long_end, "end"),
                annotation.boundary(gene, short_end, "end"))
        length = end - start + 1
        coding = annotation.in_coding_span(gene, start, end)
    elif event_class == "MXE":
        first = (c["1stExonStart_0base"] + 1, c["1stExonEnd"])
        second = (c["2ndExonStart_0base"] + 1, c["2ndExonEnd"])
        length = abs((first[1] - first[0]) - (second[1] - second[0]))
        coding = (annotation.in_coding_span(gene, *first)
                  or annotation.in_coding_span(gene, *second))
        first_cds = annotation.overlaps_cds(gene, *first)
        second_cds = annotation.overlaps_cds(gene, *second)
        if first_cds and not second_cds:
            nonproductive = "skipping"
        elif second_cds and not first_cds:
            nonproductive = "inclusion"
        else:
            nonproductive = "ambiguous"
    else:
        raise ValueError(f"unknown event class {event_class}")

    if not coding:
        return length, "outside CDS", "not coding"
    if event_class == "RI":
        return length, "retained intron", nonproductive
    return length, "frameshift" if length % 3 else "in frame", nonproductive


def toward_nonproductive(delta_psi, nonproductive):
    if nonproductive == "inclusion":
        return delta_psi > 0
    if nonproductive == "skipping":
        return delta_psi < 0
    return pd.NA


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", required=True, help="significant_events.tsv")
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    events = pd.read_table(args.events)
    annotation = CodingAnnotation.from_gtf(args.gtf, set(events["gene_id"]))
    classified = [classify(e, k, g, annotation)
                  for e, k, g in zip(events["event"], events["key"], events["gene_id"],
                                     strict=True)]
    events["alt_length"] = [c[0] for c in classified]
    events["consequence"] = [c[1] for c in classified]
    events["nonproductive_form"] = [c[2] for c in classified]
    events["toward_nonproductive"] = [
        toward_nonproductive(d, n) for d, n in zip(events["delta_psi"],
                                                   events["nonproductive_form"], strict=True)]
    events["ptc_prone"] = events["consequence"].isin(PTC_PRONE)
    columns = ["contrast", "event", "key", "event_id", "gene_id", "gene_name", "delta_psi",
               "alt_length", "consequence", "nonproductive_form", "toward_nonproductive",
               "ptc_prone"]
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    events[columns].to_csv(args.output, sep="\t", index=False)
    print(events["consequence"].value_counts().to_string())


if __name__ == "__main__":
    main()
