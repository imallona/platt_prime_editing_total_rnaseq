# ADR 0040: split edit Sankey

Status: accepted
Date: 2026-09-28
HEAT repeats and the hotspot region superseded by ADR 0051 (2026-11-26).

Supersedes ADR 0038.

## Context

The ADR 0038 Sankey chained splicing and the cNMF program as successive stages, though both are readouts of the same edit. Its program stage kept one program per edit, the one with the largest mean usage difference. Usage sums to one per cell, so a rise in one program shows as falls in the others.

## Decision

`variant_figure_4_sankey` shows two Sankeys with the same edits in the same order: protein region, edit and consequence, then (a) the cNMF programs rising against the intergenic controls, (b) the classes of the edit's significant splicing events. One lane per edit, coloured by the first day called depleted in the dropout screen.

- Regions: the 20 HEAT repeats of `sf3b1_heat_repeats.py`, grouped as N-terminal, H1-3, H4-8, H9-12 (Seiler et al. 2018) and H13-20. A linker residue goes with the repeat before it.
- Programs: centred log2 ratios of mean usage per variant over all moi 1 cells, minus the mean of the intergenic controls. A program counts when its rise exceeds the largest rise of any control against the other controls, scaled by the square root of the median control cell count over the edit's. At most three per edit, the lane split in proportion to the rises.
- Splicing: the lane split by the edit's fraction of significant events per class, A3SS split by `a3ss_upstream_share`.
- Node orders, searched at render time: regions in protein order, consequences in every order, edits within a region and the last stage by pairwise swaps lowering the crossing count. The search is deterministic, so no order table is stored.

## Consequences

- Removed: `sankey_node_order.R`, `config/sankey_node_order.tsv`, `check_sankey_order` and the screen effects input.
- The cNMF usage and label tables are optional inputs. Without them panel (a) is a placeholder.
- Widths after the split are fractions within one edit and do not compare between edits.
- The mixscape perturbed subset is not used.
- 2026-09-14 feature table: 6 crossings in (a), 282 in (b), where every edit has events in most classes.
