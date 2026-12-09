#!/usr/bin/env python3
"""Build fig_7C_table.tsv, the input of fig5.py (manuscript Fig 5 and Table 2).

UNCC's verification bundle shipped this table precomputed, with no script. This rebuilds it
from the two Bracken combined tables (steps 4 and 5) with the method recovered
from that table, which reproduces it from UNCC's own count tables (same 3,048 genera, same 23
outliers, every value within 5e-13 relative; see README.md):

  1. sum each genus over the 40 samples; keep genera with count > 0 in BOTH tables
  2. OLS of log10(unshuffled + 1) on log10(shuffled + 1); residual = observed - fitted
  3. z = residual / SD(residuals, ddof=1); two-sided normal p = 2 * (1 - Phi(|z|))
  4. Benjamini-Hochberg q over all kept genera
  5. outlier (fdr_significant_5pct = 1) if q <= 0.05 and residual > 0 (above the line)

Rows are written in order of q, then p.

    python build_outlier_table.py --unshuffled 04_bracken/G_bracken_combined.tsv \\
        --shuffled 05_shuffled/bracken/G_bracken_combined.tsv --output fig_7C_table.tsv
"""
import argparse

import numpy as np
import pandas as pd
from scipy import stats

import bracken_combined


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--unshuffled", required=True, help="Bracken combined table, unshuffled reads")
    ap.add_argument("--shuffled", required=True, help="Bracken combined table, shuffled reads")
    ap.add_argument("--output", required=True)
    a = ap.parse_args()

    u = bracken_combined.frame(a.unshuffled).sum(axis=1)
    s = bracken_combined.frame(a.shuffled).sum(axis=1)
    s = s.reindex(u.index.union(s.index), fill_value=0)
    u = u.reindex(s.index, fill_value=0)
    keep = (u > 0) & (s > 0)
    t = pd.DataFrame({"genus": u.index[keep],
                      "unshuffled_count": u[keep].astype(int).to_numpy(),
                      "shuffled_count": s[keep].astype(int).to_numpy()})

    t["log10_unshuffled_plus1"] = np.log10(t["unshuffled_count"] + 1)
    t["log10_shuffled_plus1"] = np.log10(t["shuffled_count"] + 1)
    fit = stats.linregress(t["log10_shuffled_plus1"], t["log10_unshuffled_plus1"])
    t["residual"] = t["log10_unshuffled_plus1"] - (fit.slope * t["log10_shuffled_plus1"] + fit.intercept)
    z = t["residual"] / t["residual"].std(ddof=1)
    t["abs_z"] = z.abs()
    t["p_value"] = 2 * (1 - stats.norm.cdf(t["abs_z"]))
    t["fdr_q"] = stats.false_discovery_control(t["p_value"])
    t["fdr_significant_5pct"] = ((t["fdr_q"] <= 0.05) & (t["residual"] > 0)).astype(int)

    t = t.sort_values(["fdr_q", "p_value"], kind="mergesort")
    t.to_csv(a.output, sep="\t", index=False)
    print(f"wrote {a.output}: {len(t)} genera, {int(t['fdr_significant_5pct'].sum())} outliers "
          f"(OLS slope {fit.slope:.3f}, r2 {fit.rvalue ** 2:.3f})")


if __name__ == "__main__":
    main()
