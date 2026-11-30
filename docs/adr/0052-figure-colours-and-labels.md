# ADR 0052: figure colours and labels after the second review round

Status: accepted
Date: 2026-11-30

## Context

The second round of comments on Figures 3 and 4 asked for one palette for the DSE types, a different colour for the nonsense consequence, and consistent naming between the figures and the manuscript text. The lab scheme had the nonsense consequence in red (#e1475e) and the five rMATS event types in Paul Tol's bright set, which shares no hue with the consequences and put A3SS in a red close to the nonsense red.

The variant names also differed between the two: the tables and the figures key the nonsense edit as `G241ter`, which a file name and a Snakemake wildcard can carry, while the text writes G241\*.

## Decision

The DSE types take the five colours the lab agreed on, in the order the legends list them: SE #f5b452, A5SS #467db8, A3SS #019e73, MXE #882d77, RI #cb78a7. The nonsense consequence takes #882d77.

Three of the five are already consequence colours (#f5b452 missense, #467db8 intergenic, #019e73 synonymous) and #882d77 is now both the nonsense consequence and the MXE type. A colour therefore means one thing within a panel and not across the figure. No panel keys both scopes at once, and the request was explicit, so the overlap stands.

Figure 3g drew the HEAT 4-7 edits in #882d77, which the DSE types now use. Its points are black against grey for the edits elsewhere in the protein, so the panel needs no sixth hue; the shaded band still marks the HEAT 4-7 rows. The protein schematic of Figure 4 keeps the structure purple as a 55% tint.

Names are drawn through `display_edit` in `workflow/report/theme.R`, which writes a trailing "ter" as an asterisk at the point where a name is drawn: axis labels, matrix row and column names, and the point labels of the scatters. No data column, file name or wildcard changes, so nothing that joins on a condition id is touched.

dPSI is the one spelling of the quantity, in the panels and in the written legends, and LFC replaces logFC, log2FC and log2 fold change. Axis titles, legend titles, facet strips and the values inside a key start with a capital. `display_level`, beside `display_edit`, capitalizes a drawn level and leaves a term whose first word carries an upper case letter of its own: cNMF, gDNA, dPSI, scPE-seq.

The Greek letter was tried first and dropped. R's pdf device draws the standard Helvetica, which is not embedded and whose encoding holds no Greek, so a drawn delta reaches the page as a dot; the png and svg devices draw it. Plotmath would place it from the Symbol font, at the cost of writing every such label as an expression.

The pies of Figure 4b are one radius. The radius grew with the events in the cell against a key that was never drawn, so the pies now show which types a cell holds and not how many events.

## Consequences

Every figure and every report that sources `figures.R` changes colour. The ramps keep the lab red (#e1475e): enrichment, the signed PSI scale, the readout colours and the significance marks are not consequences or DSE types.

A reader of Figure 4b can no longer see which gene and variant hold the most events; the panel beside it still counts the known targets misspliced per variant.

Anything that parses a drawn figure label for a condition id has to undo the asterisk. Nothing in the workflow does; `tests/test_figure4_panels.py` compares against the drawn names.

Figure 4 is 4 mm taller: panel c and the row under it moved down to open the gap over c that the review asked for.
