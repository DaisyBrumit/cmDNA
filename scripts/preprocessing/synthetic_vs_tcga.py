#!/usr/bin/env python3
"""Step 8 analysis: synthetic GC=0.458 Bracken profile vs pooled TCGA genus counts, per cancer.

Python port of UNCC's CancerAnalysis.java (daisy-cmdna-verification/synthetic_workflow),
same inputs, same statistics, same column names. For every TCGA investigation (cancer type):
pool the genus counts of all its samples, take the genera present in both tables, and compare
log10(synthetic + 1) with log10(pooled TCGA + 1) (Spearman, Pearson, OLS slope), with
Benjamini-Hochberg q-values across investigations. A positive-only sensitivity analysis uses
genera > 0 in both, log10 without a pseudocount.

    python synthetic_vs_tcga.py --bracken random_gc0458.bracken \
        --tcga-counts TableS8_....csv --tcga-metadata TableS9_....csv --out-dir DIR

Writes to DIR:
    synthetic_vs_tcga.tsv                 primary analysis, with q-values (July 2026 Fig 7)
    synthetic_vs_tcga_positive_only.tsv   sensitivity analysis
    synthetic_genus_matching.tsv          which genera matched between the two tables
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats as st

COLUMNS = ["investigation", "n_samples", "n_genera", "random_positive_count_total",
           "tcga_positive_count_total", "spearman_rho", "spearman_p", "pearson_r", "pearson_p",
           "pearson_r_squared", "ols_slope", "ols_intercept", "ols_r_squared", "ols_slope_p",
           "ols_slope_se"]


def normalize(s):
    return " ".join(str(s).strip().lower().split())


def p_from_t(t, df):
    return float(2 * st.t.sf(abs(t), df)) if np.isfinite(t) else 0.0


def p_correlation(r, n):
    if not np.isfinite(r) or n < 3:
        return np.nan
    t = abs(r) * np.sqrt((n - 2) / max(1e-300, 1 - r * r))
    return p_from_t(t, n - 2)


def compare(cancer, n_samples, x, y, pseudocount):
    """x, y: log10 values. Returns one row in COLUMNS order (as CancerAnalysis.stats)."""
    n = len(x)
    back = (10 ** x - (1 if pseudocount else 0)).sum(), (10 ** y - (1 if pseudocount else 0)).sum()
    if n < 3:
        return [cancer, n_samples, n, *back] + [np.nan] * 10
    r = float(np.corrcoef(x, y)[0, 1])
    rho = float(np.corrcoef(st.rankdata(x), st.rankdata(y))[0, 1])
    mx, my = x.mean(), y.mean()
    sxx = ((x - mx) ** 2).sum()
    slope = ((x - mx) * (y - my)).sum() / sxx
    intercept = my - slope * mx
    sse = ((y - intercept - slope * x) ** 2).sum()
    se = np.sqrt((sse / (n - 2)) / sxx)
    return [cancer, n_samples, n, *back, rho, p_correlation(rho, n), r, p_correlation(r, n),
            r * r, slope, intercept, r * r, p_from_t(slope / se, n - 2), se]


def bh(p):
    """Benjamini-Hochberg q-values; NaN p-values stay NaN and don't count towards n."""
    p = np.asarray(p, dtype=float)
    q = np.full(p.shape, np.nan)
    ok = np.flatnonzero(np.isfinite(p))
    order = ok[np.argsort(p[ok], kind="stable")]
    n, prev = len(order), 1.0
    for k in range(n - 1, -1, -1):
        i = order[k]
        prev = min(prev, p[i] * n / (k + 1))
        q[i] = min(1.0, prev)
    return q


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bracken", required=True, help="Bracken genus file of the synthetic reads")
    ap.add_argument("--tcga-counts", required=True, help="TCGA genus counts (TableS8), rows sampleid")
    ap.add_argument("--tcga-metadata", required=True, help="TCGA metadata (TableS9), sampleid + investigation")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--compare-bracken", help="optional: a Bracken file to compare with, e.g. UNCC's July 2026 run")
    a = ap.parse_args()

    counts = pd.read_csv(a.tcga_counts)
    if counts.columns[0] != "sampleid":
        sys.exit("Error: first column of the TCGA counts table must be sampleid")
    meta = pd.read_csv(a.tcga_metadata, usecols=["sampleid", "investigation"]).dropna()
    meta = meta[(meta.sampleid.astype(str).str.strip() != "") & (meta.investigation.astype(str).str.strip() != "")]
    inv = meta.groupby("sampleid").investigation.agg(lambda s: sorted(set(s)))
    ambiguous = inv[inv.map(len) != 1]
    if len(ambiguous):
        sys.exit(f"Error: {len(ambiguous)} TCGA sample(s) map to more than one investigation")
    inv = inv.map(lambda v: v[0])
    if counts.sampleid.duplicated().any():
        print(f"Warning: {counts.sampleid.duplicated().sum()} duplicate sampleid row(s) in the counts table")
    unmatched = counts.loc[~counts.sampleid.isin(inv.index), "sampleid"]
    counts = counts[counts.sampleid.isin(inv.index)]

    genus_col = {normalize(c): c for c in counts.columns[1:]}
    b = pd.read_csv(a.bracken, sep="\t")
    display = b.groupby(b["name"].map(normalize))["name"].first()
    synth = b.groupby(b["name"].map(normalize))["new_est_reads"].sum().astype(float)
    shared = sorted(set(genus_col) & set(synth.index))
    if not shared:
        sys.exit("Error: no genus names in common between the Bracken file and the TCGA table")

    os.makedirs(a.out_dir, exist_ok=True)
    match = pd.DataFrame(
        [(g, genus_col[g], display[g], "shared") for g in shared]
        + [(g, genus_col[g], "", "tcga_only") for g in sorted(set(genus_col) - set(synth.index))]
        + [(g, "", display[g], "bracken_only") for g in sorted(set(synth.index) - set(genus_col))],
        columns=["normalized_name", "tcga_name", "bracken_name", "status"])
    match.to_csv(os.path.join(a.out_dir, "synthetic_genus_matching.tsv"), sep="\t", index=False)

    x_all = synth.loc[shared].to_numpy()
    primary, positive = [], []
    cols = [genus_col[g] for g in shared]
    np.seterr(all="ignore")   # constant vectors give NaN statistics, as in the Java original
    for cancer, grp in counts.groupby(counts.sampleid.map(inv), sort=True):
        pooled = grp[cols].fillna(0).astype(float).sum().to_numpy()
        primary.append(compare(cancer, len(grp), np.log10(x_all + 1), np.log10(pooled + 1), True))
        keep = (x_all > 0) & (pooled > 0)
        positive.append(compare(cancer, len(grp), np.log10(x_all[keep]), np.log10(pooled[keep]), False))

    prim = pd.DataFrame(primary, columns=COLUMNS)
    for c, q in (("spearman_p", "spearman_q"), ("pearson_p", "pearson_q"), ("ols_slope_p", "ols_slope_q")):
        prim[q] = bh(prim[c])
    prim.to_csv(os.path.join(a.out_dir, "synthetic_vs_tcga.tsv"), sep="\t", index=False, float_format="%.10g")
    pd.DataFrame(positive, columns=COLUMNS).to_csv(
        os.path.join(a.out_dir, "synthetic_vs_tcga_positive_only.tsv"), sep="\t", index=False, float_format="%.10g")

    print(f"Synthetic Bracken: {synth.sum():,.0f} genus reads, {len(synth)} genera")
    print(f"TCGA: {len(counts):,} samples in {prim.shape[0]} investigations"
          f" ({len(unmatched)} without metadata, skipped); {len(shared)} shared genera")
    luad = prim[prim.investigation == "TCGA-LUAD"]
    if len(luad):
        r = luad.iloc[0]
        print(f"TCGA-LUAD: rho={r.spearman_rho:.4f} (q={r.spearman_q:.3g}), OLS slope={r.ols_slope:.3f}, R2={r.ols_r_squared:.3f}")
    if a.compare_bracken:
        if os.path.exists(a.compare_bracken):
            ref = pd.read_csv(a.compare_bracken, sep="\t")
            ref = ref.groupby(ref["name"].map(normalize))["new_est_reads"].sum().astype(float)
            both = synth.index.union(ref.index)
            diff = (synth.reindex(both, fill_value=0) != ref.reindex(both, fill_value=0)).sum()
            print(f"Compared with {a.compare_bracken}: "
                  + ("identical genus counts" if diff == 0 else f"{diff} genera differ"))
        else:
            print(f"Comparison file not found, skipped: {a.compare_bracken}")
    print(f"Wrote {a.out_dir}/synthetic_vs_tcga.tsv, synthetic_vs_tcga_positive_only.tsv, synthetic_genus_matching.tsv")


if __name__ == "__main__":
    main()
