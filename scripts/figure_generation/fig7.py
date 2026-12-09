#!/usr/bin/env python3
"""Manuscript Figure 7 (UNCC July draft: Figure 8) from the long per-shuffle count table."""

import argparse
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# The two samples come from the long table (GCPOWER_SAMPLES), ordered low/high by gc_pair().
LOW = HIGH = None


def gc_pair(samples, gc_table):
    """The two GC-shuffle samples (step 7, GCPOWER_SAMPLES), ordered (low-GC, high-GC) by the
    mean GC of their host-removed reads in gc_per_sample.tsv (step 6)."""
    gc = pd.read_csv(gc_table, sep="\t").set_index("sample")["mean_gc"]
    samples = sorted(set(samples))
    if len(samples) != 2:
        raise ValueError(f"expected 2 samples in the GC-shuffle table, found {samples}")
    missing = [s for s in samples if s not in gc.index]
    if missing:
        raise ValueError(f"{missing} not in {gc_table}")
    low, high = sorted(samples, key=lambda s: gc[s])
    return low, high, gc


def sample_points(values, sample):
    subset = values.loc[values["sample"] == sample].copy()
    means = subset.groupby("genus")["value"].mean()
    return subset["genus"].map(means).to_numpy(), subset["value"].to_numpy(), means


def style_panel(ax, upper, legend_label):
    ax.plot([0, upper], [0, upper], "--", color="#555555", linewidth=0.8, label=legend_label)
    ax.set_xlim(0, upper)
    ax.set_ylim(0, upper)
    ax.set_facecolor("#e8e8e8")
    ax.grid(color="white", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", fontsize=6.5, frameon=True)
    ax.tick_params(labelsize=8)


def label_top(ax, means, x, y):
    """Name the genus with the highest mean (Homo), as in the reference figure."""
    top = means.idxmax()
    ax.annotate(top, (x, y), xytext=(-4, 0), textcoords="offset points",
                ha="right", va="center", fontsize=8, style="italic")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--gc-table",
                        default=str(Path(os.environ.get("OUT_ROOT", Path(__file__).resolve().parents[2] / "data"))
                                    / "06_tables" / "gc_per_sample.tsv"),
                        help="step 6 gc_per_sample.tsv (mean GC of each sample's host-removed reads)")
    args = parser.parse_args()

    values = pd.read_csv(args.input, sep="\t")
    global LOW, HIGH
    LOW, HIGH, gc = gc_pair(values["sample"], args.gc_table)
    depths = values.groupby(["sample", "seed"])["count"].sum()
    cbar = float(depths.mean())
    values = values.merge(depths.rename("depth"), left_on=["sample", "seed"], right_index=True)
    values["value"] = np.log10((values["count"] / values["depth"]) * cbar + 1.0)

    x_low, y_low, mean_low = sample_points(values, LOW)
    x_high, y_high, mean_high = sample_points(values, HIGH)
    genera = sorted(set(mean_low.index) | set(mean_high.index))
    x_cross = np.array([mean_low.get(genus, 0.0) for genus in genera])
    y_cross = np.array([mean_high.get(genus, 0.0) for genus in genera])
    top = max(x_low.max(), y_low.max(), x_high.max(), y_high.max())
    upper = top * 1.02

    # ---- titles, labels and legends as in the NatureComms reference figure ----
    tex = r"log$_{10}$(rel$\cdot\bar{c}$+1)"
    n_seeds = {s_: values.loc[values["sample"] == s_, "seed"].nunique() for s_ in (LOW, HIGH)}
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.4), dpi=180)
    panels = [
        (axes[0], x_low, y_low, mean_low, "#79bcc5",
         f"{LOW}  --  low GC ({gc[LOW]:.3f})\n({n_seeds[LOW]} shuffles x {len(mean_low)} genera)",
         "y = x  (per-shuffle = mean)"),
        (axes[1], x_high, y_high, mean_high, "#f08b8d",
         f"{HIGH}  --  high GC ({gc[HIGH]:.3f})\n({n_seeds[HIGH]} shuffles x {len(mean_high)} genera)",
         "y = x  (per-shuffle = mean)"),
    ]
    for ax, x, y, means, color, title, leg in panels:
        ax.scatter(x, y, s=8, alpha=0.35, color=color, edgecolors="none")
        style_panel(ax, upper, leg)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel(f"mean {tex} across {n_seeds[LOW if means is mean_low else HIGH]} shuffles", fontsize=8)
        ax.set_ylabel(f"per-shuffle {tex}", fontsize=8)
        label_top(ax, means, means.max(), means.max())
    ax = axes[2]
    ax.scatter(x_cross, y_cross, s=9, alpha=0.45, color="#75508A", edgecolors="none")
    style_panel(ax, upper, "y = x")
    ax.set_title(f"low-GC vs high-GC mean per genus\n({len(genera)} genera)", fontsize=10)
    ax.set_xlabel(f"mean low-GC  {tex}", fontsize=8)
    ax.set_ylabel(f"mean high-GC  {tex}", fontsize=8)
    k = int(np.argmax(x_cross + y_cross))
    ax.annotate(genera[k], (x_cross[k], y_cross[k]), xytext=(-4, 0), textcoords="offset points",
                ha="right", va="center", fontsize=8, style="italic")
    fig.suptitle("Per-taxon transformed-abundance: shuffle spread per sample + low-GC vs high-GC mean comparison",
                 fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    pd.DataFrame([{
        "cbar": cbar,
        "low_sample": LOW,
        "high_sample": HIGH,
        "n_low_shuffles": values.loc[values["sample"] == LOW, "seed"].nunique(),
        "n_high_shuffles": values.loc[values["sample"] == HIGH, "seed"].nunique(),
        "n_union_genera": len(genera),
    }]).to_csv(args.summary, sep="\t", index=False)


if __name__ == "__main__":
    main()

