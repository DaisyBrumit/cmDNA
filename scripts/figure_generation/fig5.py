#!/usr/bin/env python3
"""Manuscript Figure 5 (UNCC July draft: Figure 6), to go with the FDR outlier table (Table 2):
log10(unshuffled count + 1) vs log10(shuffled count + 1) per genus, with
the 23 BH-FDR <= 5% outliers above the regression line highlighted and
labeled. These are the taxa whose Kraken signal exceeds what the
GC-only shuffled baseline predicts.
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import linregress

import paths

SRC = paths.require(paths.FIG6_TABLE, "fig_7C_table.tsv")
OUT = paths.OUT / "fig5.png"


def main():
    rows = []
    with open(SRC) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                rows.append({
                    "genus": r["genus"],
                    "x": float(r["log10_shuffled_plus1"]),
                    "y": float(r["log10_unshuffled_plus1"]),
                    "resid": float(r["residual"]),
                    "sig":   r["fdr_significant_5pct"] == "1",
                })
            except (ValueError, KeyError): continue
    print(f"loaded {len(rows)} genera; {sum(1 for r in rows if r['sig'])} FDR<=5% outliers")

    xs = np.array([r["x"] for r in rows])
    ys = np.array([r["y"] for r in rows])
    sig = np.array([r["sig"] for r in rows])

    slope, intercept, rval, pval, _ = linregress(xs, ys)
    r2 = rval*rval

    fig, ax = plt.subplots(figsize=(8.5, 7), dpi=160)
    ax.set_facecolor("#f4f4f4")
    ax.grid(True, color="white", lw=0.6); ax.set_axisbelow(True)

    ax.scatter(xs[~sig], ys[~sig], s=8, alpha=0.25,
               color="#7e7e7e", edgecolor="none", label="within GC artifact baseline")

    x_lo, x_hi = xs.min(), xs.max()
    ax.plot([x_lo, x_hi],
            [slope*x_lo + intercept, slope*x_hi + intercept],
            color="#666", lw=1.4, ls="--",
            label=f"OLS fit  (slope={slope:.2f}, r²={r2:.3f})")

    ax.scatter(xs[sig], ys[sig], s=55, alpha=0.95,
               color="#c2362f", edgecolor="white", lw=0.8,
               label="BH FDR ≤ 5% above baseline")

    for i, r in enumerate(rows):
        if not r["sig"]: continue
        dx, dy = (6, 4) if i % 2 == 0 else (6, -8)
        italic = (r["genus"] != "Homo")
        ax.annotate(r["genus"], (r["x"], r["y"]),
                    xytext=(dx, dy), textcoords="offset points",
                    fontsize=8, fontstyle="italic" if italic else "normal",
                    color="#8b1f1f")

    ax.set_xlabel(r"log$_{10}$(shuffled-DNA Kraken count + 1)", fontsize=11)
    ax.set_ylabel(r"log$_{10}$(unshuffled Kraken count + 1)", fontsize=11)
    ax.set_title(
        "Per-genus shuffled-vs-unshuffled Kraken counts with FDR outliers\n"
        f"n = {len(rows)} genera;  OLS r² = {r2:.3f};  "
        f"{int(sig.sum())} taxa exceed the GC-only artifact baseline at BH-FDR ≤ 5%",
        fontsize=10)
    ax.legend(loc="lower right", fontsize=9, frameon=True)
    for s in ("top", "right"): ax.spines[s].set_visible(False)

    fig.tight_layout()
    fig.savefig(OUT, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
