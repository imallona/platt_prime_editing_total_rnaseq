import re
from pathlib import Path

import numpy as np
import pandas as pd

REQUIRED_COLUMNS = ["PValue", "FDR", "IncLevelDifference"]

COUNT_COLUMNS = ["IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2"]

PSI_COLUMNS = ["IncLevel1", "IncLevel2"]


def require_columns(table, columns, path):
    missing = set(columns) - set(table.columns)
    if missing:
        raise SystemExit(f"{path} lacks {sorted(missing)}; is it an rMATS MATS file?")


def informative_reads(table):
    def per_group(inclusion, skipping):
        pairs = zip(table[inclusion].astype(str), table[skipping].astype(str),
                    strict=True)
        return [
            min(int(i) + int(s)
                for i, s in zip(a.split(","), b.split(","), strict=True))
            for a, b in pairs
        ]

    group_1 = per_group("IJC_SAMPLE_1", "SJC_SAMPLE_1")
    group_2 = per_group("IJC_SAMPLE_2", "SJC_SAMPLE_2")
    return pd.Series([min(a, b) for a, b in zip(group_1, group_2, strict=True)],
                     index=table.index)


PSI_DECIMALS = 6


def variable_events(stats, psi_floor, min_mean_reads):
    keep = stats["mean_reads"] >= min_mean_reads
    if psi_floor > 0:
        ceiling = 1 - psi_floor
        keep &= ~((stats["psi_q95"] < psi_floor) | (stats["psi_q05"] > ceiling))
    return set(stats.loc[keep, "key"])


def benjamini_hochberg(pvalues):
    values = np.asarray(pvalues, dtype=float)
    if values.size == 0:
        return values
    order = np.argsort(values, kind="mergesort")
    ranks = np.arange(1, values.size + 1)
    scaled = values[order] * values.size / ranks
    monotone = np.minimum.accumulate(scaled[::-1])[::-1]
    adjusted = np.empty_like(monotone)
    adjusted[order] = np.minimum(monotone, 1.0)
    return adjusted


def read_mats(path):
    table = pd.read_table(path)
    require_columns(table, REQUIRED_COLUMNS + COUNT_COLUMNS + PSI_COLUMNS, path)
    return table.assign(informative=informative_reads(table))


def read_event_stats(path):
    if not path:
        return None
    stats = pd.read_table(path)
    require_columns(stats, ["key", "mean_reads", "psi_q05", "psi_q95"], path)
    return stats


def interpretable(table, min_reads, keys=None):
    kept = table.dropna(subset=REQUIRED_COLUMNS)
    kept = kept[kept["informative"] >= min_reads]
    if keys is not None:
        kept = kept[event_key(kept).isin(keys)]
    return kept


def called(table, fdr, min_delta_psi, min_reads, keys=None):
    kept = interpretable(table, min_reads, keys)
    kept = kept.assign(refiltered_fdr=benjamini_hochberg(kept["PValue"]))
    return kept[(kept["refiltered_fdr"] < fdr)
                & (kept["IncLevelDifference"].abs() >= min_delta_psi)]


COORDINATE_PATTERN = r"(Start_0base|End|ES|EE)$"


def event_key(table):
    coordinates = sorted(c for c in table.columns
                         if re.search(COORDINATE_PATTERN, c))
    parts = [table["chr"].astype(str), table["strand"].astype(str)]
    parts += [table[c].astype(str) for c in coordinates]
    return pd.Series([":".join(values) for values in zip(*parts, strict=True)],
                     index=table.index)


def parse_path(path):
    parts = Path(path).parts
    return {"read_set": parts[-3], "contrast": parts[-2],
            "event": Path(path).name.split(".")[0]}
