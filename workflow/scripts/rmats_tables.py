"""Reading rMATS MATS tables: the coverage rule, the PSI filter, and the FDR.

collect_rmats.py and rmats_calibration.py both count events out of the same
tables and have to agree. workflow/report/rmats.R is the R half of this, for the
reports; changing one without the other makes a report disagree with the summary
table. ADR 0007 and ADR 0008.
"""

import re
from pathlib import Path

import numpy as np
import pandas as pd

# rMATS writes NA rather than a number when a test could not be run.
REQUIRED_COLUMNS = ["PValue", "FDR", "IncLevelDifference"]

# Inclusion and skipping junction counts, comma separated, one value per
# replicate.
COUNT_COLUMNS = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]

# Per replicate PSI, comma separated, one column per group.
PSI_COLUMNS = ["IncLevel1", "IncLevel2"]


def require_columns(table, columns, path):
    missing = set(columns) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}; is it an rMATS MATS file?")


def informative_reads(table):
    """Lowest inclusion plus skipping count over the replicates of both groups.

    ADR 0007: an event resting on one or two reads reaches |dPSI| 0.1 by chance.
    """
    def per_group(inclusion, skipping):
        pairs = zip(table[inclusion].astype(str), table[skipping].astype(str),
                    strict=True)
        return [
            min(int(i) + int(s)
                for i, s in zip(a.split(","), b.split(","), strict=True))
            for a, b in pairs
        ]

    # strict=True throughout: an event whose inclusion and skipping counts list
    # a different number of replicates is a malformed table, not a short read.
    group_1 = per_group("IJC_SAMPLE_1", "SJC_SAMPLE_1")
    group_2 = per_group("IJC_SAMPLE_2", "SJC_SAMPLE_2")
    return pd.Series([min(a, b) for a, b in zip(group_1, group_2, strict=True)],
                     index=table.index)


# rMATS writes PSI to three decimals, so a quantile over 53 of them carries no
# information past the sixth. rmats_event_stats.py rounds there, which is what
# keeps a value sitting exactly on a threshold from landing on different sides
# of it in different languages.
PSI_DECIMALS = 6


def variable_events(stats, psi_floor, min_mean_reads):
    """Event keys worth testing, from rmats_event_stats.py.

    An event whose PSI sits at one extreme in every library carries no splicing
    difference to find, and a 3 read wobble at PSI 0.99 moves deltaPSI past any
    threshold on no biology. The protocol (Wang et al. 2024, procedure 1 step 4)
    drops these within a comparison, at 0.05 and 0.95.

    Here the same idea is applied once over all libraries instead. Within a
    comparison it removes a different number of tests from each contrast, so the
    Benjamini-Hochberg threshold ends up looser for some comparisons than for
    others; measured on the cstat 0.0001 tables it took the control against
    control contrast from 6 A3SS calls to 33 while K700E went from 177 to 231.
    Deciding it once means every contrast corrects across the same family. ADR
    0008.
    """
    keep = stats["mean_reads"] >= min_mean_reads
    if psi_floor > 0:
        ceiling = 1 - psi_floor
        keep &= ~((stats["psi_q95"] < psi_floor) | (stats["psi_q05"] > ceiling))
    return set(stats.loc[keep, "key"])


def benjamini_hochberg(pvalues):
    """BH adjusted p values, in the order given.

    numpy rather than statsmodels, which the utils environment does not carry.
    Ties take the same adjusted value, as R's p.adjust does.
    """
    values = np.asarray(pvalues, dtype=float)
    if values.size == 0:
        return values
    order = np.argsort(values, kind="mergesort")
    ranks = np.arange(1, values.size + 1)
    scaled = values[order] * values.size / ranks
    # Running minimum from the largest p value down, so the sequence never falls.
    monotone = np.minimum.accumulate(scaled[::-1])[::-1]
    adjusted = np.empty_like(monotone)
    adjusted[order] = np.minimum(monotone, 1.0)
    return adjusted


def read_mats(path):
    """One MATS table, with the coverage column added."""
    table = pd.read_table(path)
    require_columns(table, REQUIRED_COLUMNS + COUNT_COLUMNS + PSI_COLUMNS, path)
    return table.assign(informative=informative_reads(table))


def read_event_stats(path):
    """rmats_event_stats.py output, or None when the filter is not in use."""
    if not path:
        return None
    stats = pd.read_table(path)
    require_columns(stats, ["key", "mean_reads", "psi_q05", "psi_q95"], path)
    return stats


def interpretable(table, min_reads, keys=None):
    """The events the filters leave, before any test is applied.

    Coverage and PSI range are independent of the p value under the null, which
    is what makes it admissible to filter before Benjamini-Hochberg rather than
    after. keys is the shared set from variable_events, or None to skip it.
    """
    kept = table.dropna(subset=REQUIRED_COLUMNS)
    kept = kept[kept["informative"] >= min_reads]
    if keys is not None:
        kept = kept[event_key(kept).isin(keys)]
    return kept


def called(table, fdr, min_delta_psi, min_reads, keys=None):
    """Events passing the filters and then the recomputed test.

    rMATS corrects across every event it could count. Selecting on that FDR and
    filtering afterwards does not control the false discovery rate of what is
    left, so the filters run first and BH is recomputed over the survivors. One
    MATS file is one event class of one contrast, which is the family rMATS
    itself corrects within. ADR 0008.
    """
    kept = interpretable(table, min_reads, keys)
    kept = kept.assign(refiltered_fdr=benjamini_hochberg(kept["PValue"]))
    return kept[(kept["refiltered_fdr"] <= fdr)
                & (kept["IncLevelDifference"].abs() >= min_delta_psi)]


# The coordinate columns that define an event, so the same event is recognised
# across runs: rMATS renumbers IDs. They differ between the classes, so they are
# taken by name pattern rather than listed. The R half is rmats_event_key in
# workflow/report/rmats.R and the two have to produce the same string.
COORDINATE_PATTERN = r"(Start_0base|End|ES|EE)$"


def event_key(table):
    """chr, strand and the event's coordinates, as one string per row."""
    coordinates = sorted(c for c in table.columns
                         if re.search(COORDINATE_PATTERN, c))
    parts = [table["chr"].astype(str), table["strand"].astype(str)]
    parts += [table[c].astype(str) for c in coordinates]
    return pd.Series([":".join(values) for values in zip(*parts, strict=True)],
                     index=table.index)


def parse_path(path):
    """read_set, contrast and event class, from the MATS file path."""
    parts = Path(path).parts
    return {"read_set": parts[-3], "contrast": parts[-2],
            "event": Path(path).name.split(".")[0]}
