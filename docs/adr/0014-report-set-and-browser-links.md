# ADR 0014: report set and browser links

Status: accepted
Date: 2026-08-26

## Context

`splicing_sashimi.html` replaced `genome_tracks.html` on 2026-08-21, because a binned Gviz track cannot show a 10 to 30 nt shift. The `tracks-report` environment, its pin and `literature_genes_gtf` were left unused. A sashimi figure has a fixed window.

## Decision

- Remove `workflow/envs/tracks-report.yaml`, its pin, and `literature_genes_gtf`.
- `ucsc_links.py` adds a UCSC browser link per drawn event, from the event tables given to rmats2sashimiplot. The span is every coordinate column of the rMATS row plus a flank, with the coverage tracks of both sides of the contrast at full. The hub URL is `hub.ucsc_url`.

## Consequences

- Coordinate columns are matched by suffix: `Start_0base`, `End`, `ES` or `EE`.
- rMATS starts are zero based and UCSC positions one based, so the span start is shifted by one. `tests/test_ucsc_links.py` asserts it.
- Links resolve once the hub is deployed and reachable from outside. The deployed layout differs from the results tree, so `hub.ucsc_url` is its own config entry.
