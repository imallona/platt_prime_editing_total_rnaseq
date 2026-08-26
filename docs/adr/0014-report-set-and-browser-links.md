# ADR 0014: the report set after the sashimi figures, and the browser links

Status: accepted
Date: 2026-08-26

## Context

`genome_tracks.html` drew locus views with Gviz over the literature genes. `splicing_sashimi.html` replaced it on 2026-08-21: rmats2sashimiplot draws coverage with junction arcs and read counts, which a binned coverage track cannot give at a 10 to 30 nt shift.

The rule went with that change. Left behind: the `tracks-report` environment, its pin, and `literature_genes_gtf`, which cut the GENCODE file down to the literature loci so Gviz would not parse 1.5 GB inside the report. Nothing consumed its output.

A sashimi figure is static and at a fixed window. Another zoom, or the same locus against the rest of the hub, means finding it in UCSC by hand.

## Decision

Remove the leftovers: `workflow/envs/tracks-report.yaml`, its pin, and `literature_genes_gtf`.

Add a UCSC browser link per drawn event. `ucsc_links.py` reads the per class event tables rmats2sashimiplot was given, so a row is a figure. The span comes from every coordinate column of the rMATS row plus a flank, and the link sets the coverage tracks of both sides of the contrast to full. The hub URL is `hub.ucsc_url`.

The link opens coverage and no splicing model. The junction arcs stay in the figure above it.

## Consequences

Coordinate columns are matched by suffix, `Start_0base`, `End`, `ES` or `EE`, so the five event classes need no per class column list.

rMATS writes exon starts zero based and UCSC positions are one based and inclusive, so the span start is shifted by one. `tests/test_ucsc_links.py` pins that, since a link that resolves to a window one base off renders without complaint.

The links resolve only once the hub is deployed and reachable from outside ETH. `hub.ucsc_url` is its own config entry because the deployed layout is not the results tree layout.
