# ADR 0014: the report set after the sashimi figures, and the browser links

Status: accepted
Date: 2026-08-26

## Context

`genome_tracks.html` drew locus views with Gviz over the literature genes. `splicing_sashimi.html` replaced it on 2026-08-21: rmats2sashimiplot reads a slice of a MATS table and draws coverage with junction arcs and read counts, which is the picture a 10 to 30 nt acceptor shift needs and a binned coverage track cannot give.

The rule went with that change. What stayed behind was the `tracks-report` environment, its pin, and `literature_genes_gtf`, a rule that cut the GENCODE file down to the literature loci so Gviz would not parse 1.5 GB inside the report. Nothing consumed its output.

A sashimi figure is a static image at a fixed window. Reading the same locus at another zoom, or against the other tracks of the hub, means finding it in UCSC by hand.

## Decision

Remove the leftovers: `workflow/envs/tracks-report.yaml`, its pin, and `literature_genes_gtf`.

Add a UCSC browser link per drawn event. `ucsc_links.py` reads the same per class event tables that rmats2sashimiplot was given, so a row is a figure, takes the span from every coordinate column of the rMATS row plus a flank, and writes the link with the coverage tracks of both sides of the contrast set to full. The hub URL is `hub.ucsc_url` in the config.

The link opens coverage and no splicing model. The junction arcs are in the figure above it; the browser adds the read pileup, the neighbouring genes, and the rest of the hub.

## Consequences

The coordinate columns are matched by name suffix, `Start_0base`, `End`, `ES` or `EE`, so the five event classes need no per class column list and a sixth would work unchanged.

rMATS writes exon starts zero based and UCSC positions are one based and inclusive, so the span start is shifted by one. `tests/test_ucsc_links.py` pins that, since a link that resolves to a window one base off renders without complaint.

The links resolve only once the hub is deployed and reachable from outside ETH. `hub.ucsc_url` is a config entry rather than something derived from `base_url`, because the deployed layout is not the results tree layout.
