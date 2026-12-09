"""Read a Bracken combined table (``G_bracken_combined.tsv``) as genus x sample read counts.

The pipeline's combine jobs write these with Bracken's own ``combine_bracken_outputs.py``.
Each sample has a ``<sample>.bracken_num`` column (Bracken's ``new_est_reads``, an integer)
and a ``<sample>.bracken_frac`` column. Only the ``_num`` columns are used. Sample names are the
column names minus ``_num`` and any ``.bracken`` suffix (combine_bracken_outputs.py labels
columns with the input file name unless given ``--names``).

Genera and samples are returned in sorted order, so every script sees the same layout
whichever run the table came from.
"""
import csv

import numpy as np
import pandas as pd


def sample_name(column: str) -> str:
    """'CTC_1203_BUFFY_1.bracken_num' -> 'CTC_1203_BUFFY_1'"""
    name = column[:-len("_num")]
    return name[:-len(".bracken")] if name.endswith(".bracken") else name


def load(path):
    """Return (genera, samples, counts) with counts a genera x samples int64 array."""
    with open(path) as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        if hdr[0] != "name":
            raise ValueError(f"{path} is not a Bracken combined table (first column {hdr[0]!r}, expected 'name')")
        num_cols = [j for j, c in enumerate(hdr) if c.endswith("_num")]
        samples = [sample_name(hdr[j]) for j in num_cols]
        rows = {}
        for row in rdr:
            if row[0] in rows:
                raise ValueError(f"{path}: genus {row[0]!r} appears twice")
            rows[row[0]] = [int(row[j]) for j in num_cols]
    if not num_cols:
        raise ValueError(f"{path} has no *_num columns")
    if len(set(samples)) != len(samples):
        raise ValueError(f"{path}: duplicate sample names after removing '.bracken'")
    genera = sorted(rows)
    s_order = sorted(range(len(samples)), key=lambda k: samples[k])
    mat = np.array([[rows[g][k] for k in s_order] for g in genera], dtype=np.int64)
    return genera, [samples[k] for k in s_order], mat


def frame(path) -> pd.DataFrame:
    """Same counts as a DataFrame: index genus (named 'genus'), one column per sample."""
    genera, samples, mat = load(path)
    return pd.DataFrame(mat, index=pd.Index(genera, name="genus"), columns=samples)
