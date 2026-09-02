"""Read Tang and Brooks 2020 Supplementary Data 3, the CLL call set.

Tang AD, Soulette CM, van Baren MJ, et al. Nat Commun 11:1438 (2020).

One sheet of 337 events called by FLAIR diffSplice and DRIMSeq at p < 0.1 and
abs(dPSI) > 10: 215 exon skipping, 77 intron retention, 35 alternative 3 prime
and 10 alternative 5 prime. GRCh38 by way of GENCODE v24.

`Event coordinates` is one interval for a retained intron or a skipped exon and
two for a competing pair, written `chrom:shared-a_chrom:shared-b`. The shared
coordinate comes first in both, which is the donor of an alternative 3 prime
event and the acceptor of an alternative 5 prime one, so the strand follows from
which side the variable end falls on. Checked against GENCODE gene strands.

The reported dPSI belongs to the site nearer the shared coordinate. Recomputing
usage per group from the isoform expression of Supplementary Data 2 agrees in
sign on 31 of the 35 alternative 3 prime events, and each of the four
disagreements is under 6 dPSI. ADR 0023.
"""

import argparse
import csv
import re
from pathlib import Path

from tang_supplement import read_sheet

ALT_ACCEPTOR = "alternative 3' SS"
ALT_DONOR = "alternative 5' SS"
INTERVAL = re.compile(r"^(chr[^:]+):(\d+)-(\d+)$")

PSI_COLUMNS = ["WT 1 PSI", "WT 2 PSI", "WT 3 PSI",
               "K700E 1 PSI", "K700E 2 PSI", "K700E 3 PSI"]

COLUMNS = ["event_type", "chrom", "strand", "anchor", "site", "site_alt",
           "shift_nt", "psi_wt_1", "psi_wt_2", "psi_wt_3", "psi_k700e_1",
           "psi_k700e_2", "psi_k700e_3", "delta_psi", "p_value", "fdr"]


def intervals(text):
    """The one or two intervals of an event coordinate string."""
    parsed = []
    for part in text.split("_"):
        match = INTERVAL.match(part.strip())
        if not match:
            return []
        parsed.append((match.group(1), int(match.group(2)), int(match.group(3))))
    return parsed


def competing_sites(parsed, event_type):
    """Contig, strand, shared end and the two variable ends of a pair.

    An alternative 3 prime event shares its donor, so the variable end lies
    downstream of it on the plus strand. An alternative 5 prime event shares its
    acceptor, so the variable end lies upstream and the test reverses.
    """
    (chrom, anchor, site), (other_chrom, other_anchor, site_alt) = parsed
    if chrom != other_chrom or anchor != other_anchor:
        return None
    downstream = site > anchor
    plus = downstream if event_type == ALT_ACCEPTOR else not downstream
    return chrom, "+" if plus else "-", anchor, site, site_alt


def event_rows(path, sheet):
    """One row per event, competing pairs resolved to a strand and a shift."""
    for row in read_sheet(path, sheet):
        event_type = row.get("Event type", "").strip()
        parsed = intervals(row.get("Event coordinates", ""))
        if not event_type or not parsed:
            continue
        record = {"event_type": event_type, "site_alt": "", "shift_nt": ""}
        if len(parsed) == 2:
            sites = competing_sites(parsed, event_type)
            if sites is None:
                continue
            chrom, strand, anchor, site, site_alt = sites
            record.update(chrom=chrom, strand=strand, anchor=anchor, site=site,
                          site_alt=site_alt, shift_nt=abs(site_alt - site))
        else:
            chrom, start, end = parsed[0]
            # A single interval carries no second end to read a strand from.
            record.update(chrom=chrom, strand="", anchor=start, site=end)
        for column, name in zip(PSI_COLUMNS, COLUMNS[7:13], strict=True):
            record[name] = row.get(column, "")
        record["delta_psi"] = row.get("Delta PSI", "")
        record["p_value"] = row.get("p-value", "")
        record["fdr"] = row.get("corrected p-value", "")
        yield record


def write(path, records):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xlsx", required=True)
    parser.add_argument("--sheet", default="Sheet1")
    parser.add_argument("--output", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_args(argv)
    records = list(event_rows(args.xlsx, args.sheet))
    write(args.output, records)
    counts = {}
    for record in records:
        counts[record["event_type"]] = counts.get(record["event_type"], 0) + 1
    print(f"{len(records)} events: "
          + ", ".join(f"{name} {n}" for name, n in sorted(counts.items())))


if __name__ == "__main__":
    main()
