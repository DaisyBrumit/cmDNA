#!/usr/bin/env python3
"""Manuscript Figure 8 (UNCC July draft: Figure 9): p-value histograms from the GC-shuffle long table.

The input table already contains the 20 per-base shuffle counts for each of the
two plasma samples used in the GC analysis. The manuscript's Fig. 9 caption says
the tests are computed on:

    log10(relative_abundance * cbar + 1)

where cbar is the average per-shuffle sequencing depth across the 40 shuffles.
Each comparison uses n=10 shuffles per arm.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind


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


def transformed_matrix(long_df: pd.DataFrame) -> tuple[pd.DataFrame, float]:
    totals = long_df.groupby(["sample", "seed"])["count"].sum()
    cbar = float(totals.mean())
    merged = long_df.merge(totals.rename("depth"), left_on=["sample", "seed"], right_index=True)
    merged["value"] = np.log10((merged["count"] / merged["depth"]) * cbar + 1.0)
    matrix = merged.pivot_table(index="genus", columns=["sample", "seed"], values="value", fill_value=0.0)
    return matrix, cbar


def pvalues(matrix: pd.DataFrame, sample_a: str, seeds_a: list[int], sample_b: str, seeds_b: list[int]) -> pd.Series:
    a = matrix.loc[:, [(sample_a, seed) for seed in seeds_a]].to_numpy()
    b = matrix.loc[:, [(sample_b, seed) for seed in seeds_b]].to_numpy()
    res = ttest_ind(a, b, axis=1, equal_var=False, nan_policy="omit")
    return pd.Series(res.pvalue, index=matrix.index).dropna()


def summarize(label: str, pvals: pd.Series) -> dict[str, float | int | str]:
    return {
        "comparison": label,
        "n": int(pvals.shape[0]),
        "p_lt_0_05_pct": float((pvals < 0.05).mean() * 100),
        "p_lt_0_01_pct": float((pvals < 0.01).mean() * 100),
        "median_p": float(pvals.median()),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input",
        default=str(Path(os.environ.get("OUT_ROOT", Path(__file__).resolve().parents[2] / "data")) / "06_tables" / "gc_shuffles_long.tsv.gz"),
        help="Long per-shuffle count table from power_simple.py.",
    )
    parser.add_argument(
        "--outdir",
        default=os.environ.get("FIGURE_DIR", str(Path(__file__).resolve().parents[2] / "figures")),
        help="Directory for PNG and TSV outputs.",
    )
    parser.add_argument("--min-pooled", type=float, default=1.0)
    parser.add_argument("--gc-table",
                        default=str(Path(os.environ.get("OUT_ROOT", Path(__file__).resolve().parents[2] / "data"))
                                    / "06_tables" / "gc_per_sample.tsv"),
                        help="step 6 gc_per_sample.tsv (mean GC of each sample's host-removed reads)")
    args = parser.parse_args()

    input_path = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    long_df = pd.read_csv(input_path, sep="\t")
    global LOW, HIGH
    LOW, HIGH, _ = gc_pair(long_df["sample"], args.gc_table)
    matrix, cbar = transformed_matrix(long_df)

    # The manuscript uses taxa with non-trivial counts, mu_pooled >= 1 read.
    raw_counts = long_df.pivot_table(index="genus", columns=["sample", "seed"], values="count", fill_value=0.0)
    pooled_mean = raw_counts.mean(axis=1)
    keep = pooled_mean[pooled_mean >= args.min_pooled].index
    matrix = matrix.loc[keep]

    comparisons = [
        ("low vs low", pvalues(matrix, LOW, list(range(1, 11)), LOW, list(range(11, 21)))),
        ("high vs high", pvalues(matrix, HIGH, list(range(1, 11)), HIGH, list(range(11, 21)))),
        ("high vs low", pvalues(matrix, HIGH, list(range(1, 11)), LOW, list(range(1, 11)))),
    ]

    summary = pd.DataFrame([summarize(label, vals) for label, vals in comparisons])
    summary.insert(1, "cbar", cbar)
    summary.to_csv(outdir / "fig8_summary.tsv", sep="\t", index=False)

    # ---- titles, labels and legends as in the NatureComms reference figure ----
    titles = [
        f"low-GC vs low-GC\n{LOW}\nshuffles 1-10 vs 11-20",
        f"high-GC vs high-GC\n{HIGH}\nshuffles 1-10 vs 11-20",
        f"high-GC vs low-GC\n{HIGH} vs {LOW}\nshuffles 1-10 vs 1-10",
    ]
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.6), dpi=180, sharey=True)
    bins = np.linspace(0, 1, 21)
    colors = ["#79bcc5", "#f08b8d", "#7a3f8c"]
    for ax, (label, vals), color, title in zip(axes, comparisons, colors, titles):
        ax.hist(vals, bins=bins, color=color, edgecolor="white", linewidth=0.7)
        expected = len(vals) / (len(bins) - 1)
        ax.axhline(expected, color="#333333", linestyle="--", linewidth=1.0,
                   label=f"uniform null ({expected:.1f}/bin)")
        ax.axvline(0.05, color="#555555", linestyle=":", linewidth=0.9)
        n05, n01 = int((vals < 0.05).sum()), int((vals < 0.01).sum())
        ax.text(0.97, 0.95,
                f"n = {len(vals)}\np<0.05: {n05} ({n05 / len(vals):.0%})\n p<0.01: {n01} ({n01 / len(vals):.0%})",
                transform=ax.transAxes, ha="right", va="top", fontsize=8, family="monospace",
                bbox={"boxstyle": "round", "facecolor": "white", "edgecolor": "#999999"})
        ax.legend(loc="upper center", fontsize=7.5, frameon=True)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("p-value (Welch's t on transformed values)")
        ax.set_xlim(0, 1)
        ax.set_facecolor("#e8e8e8")
        ax.grid(axis="y", color="white", linewidth=0.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("number of genera per bin\n"
                       rf"(of {len(comparisons[0][1])} taxa with $\mu_{{pooled}} \geq {args.min_pooled:g}$)")
    fig.suptitle("Per-taxon Welch's t-test p-value distributions on transformed values, "
                 "three two-sample comparisons (n = 10 per arm)", fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    out_png = outdir / "fig8.png"
    fig.savefig(out_png, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print(f"wrote {out_png}")
    print(f"wrote {outdir / 'fig8_summary.tsv'}")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
