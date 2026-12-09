#!/usr/bin/env python3
"""Manuscript Figure 6 (UNCC July draft: Figure 7) from the step 8 synthetic-read run.

The GC target shown in the labels comes from the synthetic sample's name (SYNTH_NAME,
e.g. random_gc0435 -> 0.435), or from --synthetic-gc.
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from scipy.stats import linregress, spearmanr

import bracken_combined


def sci_tex(value):
    """1.318e-28 -> '1.3$\\times10^{-28}$' (mathtext), as in the reference figure."""
    mantissa, exponent = f"{value:.1e}".split("e")
    return f"{mantissa}$\\times10^{{{int(exponent)}}}$"


def normalize(value):
    return " ".join(str(value).strip().lower().split())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--statistics", required=True)
    parser.add_argument("--bracken", required=True)
    parser.add_argument("--table-s8", required=True)
    parser.add_argument("--table-s9", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--synthetic-gc", help="GC target for the labels (default: from the sample name, random_gcNNNN)")
    args = parser.parse_args()

    stats = pd.read_csv(args.statistics).sort_values("spearman_rho", ascending=True)
    s8 = pd.read_csv(args.table_s8).set_index("sampleid")
    s9 = pd.read_csv(args.table_s9).set_index("sampleid")
    luad_ids = s9.index[s9["investigation"] == "TCGA-LUAD"]
    luad = s8.loc[s8.index.intersection(luad_ids)].sum(axis=0)
    luad.index = [normalize(x) for x in luad.index]

    bracken_table = bracken_combined.frame(args.bracken)          # Bracken combined table (step 8)
    gc_label = args.synthetic_gc
    if gc_label is None:
        m = re.fullmatch(r"random_gc(\d+)", str(bracken_table.columns[0]))
        if not m:
            raise ValueError(f"can't read the GC target from sample {bracken_table.columns[0]!r}; pass --synthetic-gc")
        gc_label = f"0.{m.group(1)[1:]}" if m.group(1).startswith("0") else f"0.{m.group(1)}"
    bracken = bracken_table.sum(axis=1)
    synthetic = bracken.groupby(bracken.index.map(normalize)).sum()
    shared = sorted(set(luad.index) & set(synthetic.index))
    if len(shared) != 282:
        raise RuntimeError(f"Expected 282 shared genera; found {len(shared)}")

    x = np.log10(synthetic.loc[shared].to_numpy(dtype=float) + 1)
    y = np.log10(luad.loc[shared].to_numpy(dtype=float) + 1)
    spear = spearmanr(x, y)
    ols = linregress(x, y)

    # ---- layout, titles and legends as in the NatureComms reference figure ----
    teal, grey = "#4ba39c", "#bbbbbb"
    fig, axes = plt.subplots(1, 2, figsize=(13.2, 6.2), dpi=180,
                             gridspec_kw={"width_ratios": [1.15, 1], "wspace": 0.28})
    ax = axes[0]
    sig = (stats["spearman_q"] < 0.05).to_numpy()
    colors = np.where(sig, teal, grey)
    positions = np.arange(len(stats))
    ax.barh(positions, stats["spearman_rho"], color=colors, edgecolor="none")
    ax.set_yticks(positions, stats["investigation"].str.replace("TCGA-", "", regex=False))
    ax.axvline(0, color="#222222", linewidth=0.8)
    ax.set_xlabel(f"Spearman ρ  (random GC={gc_label} vs TCGA pooled per-genus counts)")
    ax.set_facecolor("#f4f4f4")
    ax.grid(axis="x", color="white", linewidth=0.8)
    ax.set_axisbelow(True)
    for pos, (_, row) in zip(positions, stats.iterrows()):
        x_lab = row["spearman_rho"] + 0.008 if row["spearman_rho"] >= 0 else row["spearman_rho"] + 0.004
        ax.text(x_lab, pos, f'n={int(row["n_samples"])}', va="center", fontsize=6.5, color="#444444")
    n_all = len(stats)
    ax.legend(handles=[Patch(color=teal, label=f"BH FDR q < 0.05  ({int(sig.sum())}/{n_all})"),
                       Patch(color=grey, label=f"n.s.  ({int((~sig).sum())}/{n_all})")],
              loc="lower right", fontsize=9, frameon=True)
    ax.text(-0.16, 1.03, "A", transform=ax.transAxes, fontsize=18, fontweight="bold")

    ax = axes[1]
    ax.scatter(x, y, s=19, alpha=0.62, color="#4B86B4", edgecolors="none")
    xx = np.linspace(x.min(), x.max(), 200)
    ax.plot(xx, ols.intercept + ols.slope * xx, color="#C62828", linewidth=1.6)
    ax.set_xlabel(rf"log$_{{10}}$(random GC={gc_label} Bracken count + 1)")
    ax.set_ylabel(r"log$_{10}$(TCGA-LUAD pooled count + 1)")
    ax.set_facecolor("#f4f4f4")
    ax.grid(color="white", linewidth=0.8)
    ax.set_axisbelow(True)
    luad_q = float(stats.loc[stats["investigation"] == "TCGA-LUAD", "spearman_q"].iloc[0])
    n_luad = len(s8.index.intersection(luad_ids))
    ax.set_title(f"TCGA-LUAD (n = {n_luad} samples, {len(shared)} shared genera)\n"
                 f"ρ = {spear.statistic:.3f}, slope = {ols.slope:.2f}, BH q = {sci_tex(luad_q)}",
                 fontsize=11)
    ax.text(-0.12, 1.03, "B", transform=ax.transAxes, fontsize=18, fontweight="bold")
    for a in axes:
        for spine in ("top", "right"):
            a.spines[spine].set_visible(False)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    pd.DataFrame([{
        "comparison": "synthetic_vs_TCGA-LUAD",
        "n_tcga_samples": len(s8.index.intersection(luad_ids)),
        "n_shared_genera": len(shared),
        "spearman_rho": spear.statistic,
        "spearman_p": spear.pvalue,
        "spearman_q": luad_q,
        "ols_slope": ols.slope,
        "ols_intercept": ols.intercept,
        "ols_r_squared": ols.rvalue**2,
        "ols_p": ols.pvalue,
    }]).to_csv(args.summary, sep="\t", index=False)


if __name__ == "__main__":
    main()

