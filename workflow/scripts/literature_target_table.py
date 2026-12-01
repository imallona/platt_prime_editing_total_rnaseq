"""Supplementary table of the known SF3B1 missplicing targets.

One row per literature gene and called event, plus one row for a gene with no
call, so an untested gene is told apart from a tested one with nothing called.
Coordinates are 1-based on the configured assembly and every alternative form is
looked up in the configured GENCODE annotation, NMD transcripts included: a
poison exon is annotated only in those.
"""

import argparse
import re
from collections import defaultdict
from pathlib import Path

import pandas as pd

from event_consequence import parse_key

ATTRIBUTE_PATTERN = re.compile(r'(\S+) "([^"]*)"')


def read_exons(path, genes):
    """Exons, acceptor sites and donor sites of `genes`, each to its transcript types."""
    exons, acceptors, donors = defaultdict(set), defaultdict(set), defaultdict(set)
    with open(path) as handle:
        for line in handle:
            if "\texon\t" not in line:
                continue
            fields = line.split("\t")
            attributes = dict(ATTRIBUTE_PATTERN.findall(fields[8]))
            if attributes.get("gene_id") not in genes:
                continue
            kind = attributes.get("transcript_type", "unknown")
            chrom, start, end = fields[0], int(fields[3]), int(fields[4])
            exons[(chrom, start, end)].add(kind)
            first, last = (start, end) if fields[6] == "+" else (end, start)
            acceptors[(chrom, first)].add(kind)
            donors[(chrom, last)].add(kind)
    return exons, acceptors, donors


def junction(chrom, strand, left, right):
    """A spliced junction as its two sites, each named by what it is on `strand`."""
    left_kind, right_kind = ("donor", "acceptor") if strand == "+" else ("acceptor", "donor")
    return ("junction", ((left_kind, (chrom, left)), (right_kind, (chrom, right))))


def forms(event_class, chrom, strand, site):
    """The inclusion and skipping forms of an event as annotation lookups.

    Each is a (kind, value) pair: an exon as its span, a splice site as its
    position, a junction as its two sites. The inclusion form is the one rMATS
    counts as inclusion, so the retained intron for RI, which no transcript
    annotates as a feature of its own.
    """
    if event_class == "SE":
        return (("exon", (chrom, site["exonStart_0base"] + 1, site["exonEnd"])),
                junction(chrom, strand, site["upstreamEE"], site["downstreamES"] + 1))
    if event_class == "RI":
        return (("exon", None),
                junction(chrom, strand, site["upstreamEE"], site["downstreamES"] + 1))
    if event_class == "MXE":
        return (("exon", (chrom, site["1stExonStart_0base"] + 1, site["1stExonEnd"])),
                ("exon", (chrom, site["2ndExonStart_0base"] + 1, site["2ndExonEnd"])))
    acceptor = event_class == "A3SS"
    at_end = (strand == "-") if acceptor else (strand == "+")
    long_site = site["longExonEnd"] if at_end else site["longExonStart_0base"] + 1
    short_site = site["shortEE"] if at_end else site["shortES"] + 1
    kind = "acceptor" if acceptor else "donor"
    return ((kind, (chrom, long_site)), (kind, (chrom, short_site)))


def annotation_of(form, exons, acceptors, donors):
    """The transcript types annotating one form, or an empty list.

    A junction takes the types annotating both of its sites.
    """
    kind, value = form
    if value is None:
        return []
    tables = {"exon": exons, "acceptor": acceptors, "donor": donors}
    if kind == "junction":
        types = [set(tables[side_kind].get(position, ())) for side_kind, position in value]
        return sorted(types[0] & types[1])
    return sorted(tables[kind].get(value, ()))


def coordinate_label(event_class, chrom, strand, site):
    """The alternative segment as one string, 1-based."""
    def span(start, end):
        return f"{start + 1:,}-{end:,}"

    if event_class == "SE":
        body = span(site["exonStart_0base"], site["exonEnd"])
    elif event_class == "RI":
        body = span(site["upstreamEE"], site["downstreamES"])
    elif event_class == "MXE":
        body = (f'{span(site["1stExonStart_0base"], site["1stExonEnd"])} vs '
                f'{span(site["2ndExonStart_0base"], site["2ndExonEnd"])}')
    else:
        acceptor = event_class == "A3SS"
        at_end = (strand == "-") if acceptor else (strand == "+")
        long_site = site["longExonEnd"] if at_end else site["longExonStart_0base"] + 1
        short_site = site["shortEE"] if at_end else site["shortES"] + 1
        body = f"{long_site:,} vs {short_site:,}"
    return f"{chrom}:{body} ({strand})"


def variant_of(contrast):
    return contrast.split("_vs_")[0].replace("ter", "*")


def listed(frame, column, digits=2):
    return "; ".join(f"{variant_of(c)} {v:+.{digits}f}"
                     for c, v in zip(frame["contrast"], frame[column], strict=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--literature", required=True, help="literature_genes.tsv")
    parser.add_argument("--events", required=True, help="significant_events.tsv")
    parser.add_argument("--consequence", required=True, help="event_consequence.tsv")
    parser.add_argument("--tested", required=True, help="tested_genes.tsv")
    parser.add_argument("--expression", required=True, nargs="+",
                        help="edgeR result tables, one per contrast")
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--panels", help="gene, event, key and panel of the drawn events")
    parser.add_argument("--references", help="citation to PMID table")
    parser.add_argument("--read-set", required=True)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--annotation", required=True, help="GENCODE release")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--min-delta-psi", type=float, default=0.1)
    parser.add_argument("--expression-fdr", type=float, default=0.05)
    parser.add_argument("--contrast-suffix", default="_vs_intergenic")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    literature = pd.read_table(args.literature)
    gene_ids = literature.groupby("gencode_symbol")["gene_id"].apply(list)
    exons, acceptors, donors = read_exons(args.gtf, set(literature["gene_id"]))
    literature = literature.drop_duplicates(subset=["gencode_symbol"])
    symbols = set(literature["gencode_symbol"].str.upper())

    events = pd.read_table(args.events)
    events = events[(events["read_set"] == args.read_set)
                    & events["contrast"].str.endswith(args.contrast_suffix)
                    & (events["refiltered_fdr"] < args.fdr)
                    & (events["delta_psi"].abs() >= args.min_delta_psi)
                    & events["gene_name"].str.upper().isin(symbols)]

    consequence = (pd.read_table(args.consequence)
                   .drop_duplicates(subset=["event", "key"])
                   .set_index(["event", "key"]))

    tested = pd.read_table(args.tested)
    tested = tested[(tested["read_set"] == args.read_set)
                    & tested["contrast"].str.endswith(args.contrast_suffix)]
    variants_tested = tested.groupby("gene_id")["contrast"].nunique()
    n_variants_tested = tested["contrast"].nunique()

    differential = []
    for path in args.expression:
        table = pd.read_table(path)
        table = table[table["gene_name"].str.upper().isin(symbols)
                      & (table["FDR"] < args.expression_fdr)]
        differential.append(table.assign(contrast=Path(path).stem.split("results_")[-1]))
    differential = pd.concat(differential) if differential else pd.DataFrame()

    panels = pd.read_table(args.panels) if args.panels else pd.DataFrame(
        columns=["gene", "event", "key", "panel"])

    pmid_of = {}
    if args.references:
        references = pd.read_table(args.references, dtype=str)
        pmid_of = dict(zip(references["citation"], references["pmid"], strict=True))
    unresolved = set()

    def pmids(citations):
        out = []
        for citation in str(citations).split("; "):
            if citation in pmid_of:
                out.append(pmid_of[citation])
            elif citation and citation != "nan":
                unresolved.add(citation)
                out.append("NA")
        return "; ".join(out)

    rows = []
    for gene in literature.itertuples():
        called = events[events["gene_name"].str.upper() == gene.gencode_symbol.upper()]
        de = (differential[differential["gene_name"].str.upper() == gene.gencode_symbol.upper()]
              if len(differential) else differential)
        # A symbol with two loci, such as GUSBP11, takes the better covered one.
        ids = gene_ids[gene.gencode_symbol]
        base = {"gene": gene.gencode_symbol, "gene_id": "; ".join(ids),
                "literature": gene.literature, "literature_pmids": pmids(gene.literature),
                "literature_mutants": gene.mutants,
                "cancer_types": gene.cancer_types,
                "prime_edited_variants_tested": max(int(variants_tested.get(one, 0)) for one in ids),
                "prime_edited_variants_in_run": n_variants_tested,
                "prime_edited_variants_with_a_dse": "; ".join(
                    sorted({variant_of(c) for c in called["contrast"]})),
                "prime_edited_variants_lfc": listed(de, "logFC") if len(de) else "",
                "assembly": args.assembly, "annotation": f"GENCODE_v{args.annotation}"}
        if called.empty:
            rows.append(base)
            continue
        for (event_class, key), group in called.groupby(["event", "key"], sort=False):
            chrom, strand, site = parse_key(key, event_class)
            inclusion, skipping = forms(event_class, chrom, strand, site)
            values = consequence.loc[(event_class, key)] if (event_class, key) in consequence.index \
                else None
            drawn = panels[(panels["key"] == key) & (panels["gene"] == gene.gencode_symbol)] \
                if len(panels) else panels
            group = group.sort_values("contrast")
            rows.append({
                **base,
                "event": event_class,
                "coordinates": coordinate_label(event_class, chrom, strand, site),
                "alt_length": None if values is None else values["alt_length"],
                "consequence": None if values is None else values["consequence"],
                "nonproductive_form": None if values is None else values["nonproductive_form"],
                "inclusion_annotated_in": "; ".join(
                    annotation_of(inclusion, exons, acceptors, donors)),
                "skipping_annotated_in": "; ".join(
                    annotation_of(skipping, exons, acceptors, donors)),
                "prime_edited_variants_dpsi": listed(group, "delta_psi"),
                "n_prime_edited_variants": len(group),
                "max_abs_delta_psi": group["delta_psi"].abs().max(),
                "figure_panel": drawn["panel"].iloc[0] if len(drawn) else "",
                "rmats_event_key": key,
            })

    columns = ["gene", "gene_id", "literature", "literature_pmids", "literature_mutants",
               "cancer_types",
               "prime_edited_variants_tested", "prime_edited_variants_in_run",
               "prime_edited_variants_with_a_dse",
               "event", "coordinates", "alt_length", "consequence", "nonproductive_form",
               "inclusion_annotated_in", "skipping_annotated_in",
               "prime_edited_variants_dpsi", "n_prime_edited_variants",
               "max_abs_delta_psi", "prime_edited_variants_lfc", "figure_panel",
               "rmats_event_key", "assembly", "annotation"]
    table = pd.DataFrame(rows).reindex(columns=columns)
    table = table.sort_values(["gene", "n_prime_edited_variants", "max_abs_delta_psi"],
                              ascending=[True, False, False])
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    table = table.replace("", pd.NA)
    table.to_csv(args.output, sep="\t", index=False, na_rep="NA")
    if unresolved:
        print("citations with no PMID: " + ", ".join(sorted(unresolved)))
    tested_everywhere = (table["prime_edited_variants_tested"] == n_variants_tested).sum()
    print(f"{len(table)} rows, {table['gene'].nunique()} genes, "
          f"{table['event'].notna().sum()} events, "
          f"{tested_everywhere} rows tested in all {n_variants_tested} variants, "
          f"{(table['prime_edited_variants_tested'] == 0).sum()} rows with no tested event")


if __name__ == "__main__":
    main()
