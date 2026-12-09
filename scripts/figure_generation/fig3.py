#!/usr/bin/env python3
"""Manuscript Figure 3 (UNCC July draft: Figure 4): the selected six-cancer 2x3 panel."""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import bracken_combined
from scipy.stats import linregress, spearmanr


CANCERS = [
    "TCGA-STAD",
    "TCGA-OV",
    "TCGA-KIRC",
    "TCGA-LUAD",
    "TCGA-SKCM",
    "TCGA-ESCA",
]
EPS = 0.5


def fmt_p(value: float) -> str:
    if value == 0 or value < 1e-300:
        return "<1e-300"
    if value < 1e-3:
        return f"{value:.1e}"
    return f"{value:.3f}"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", required=True, help="Unpacked data/ directory (see data/daisy_data.zip)")
    parser.add_argument("--shuffled", required=True, help="Bracken combined table of the shuffled reads (step 5 G_bracken_combined.tsv)")
    parser.add_argument("--output", required=True, help="Output PNG")
    parser.add_argument("--summary", help="Optional output TSV for panel statistics")
    args = parser.parse_args()

    data = Path(args.data)
    output = Path(args.output)
    shuf = bracken_combined.frame(args.shuffled).sum(axis=1)
    shuf = shuf.drop(index="Homo", errors="ignore")
    s8 = pd.read_csv(data / "TableS8_T2T_KrakenUniq_BIO_Fullset.csv").set_index("sampleid")
    s9 = pd.read_csv(data / "TableS9_metadata_KrakenUniq_BIO_Fullset.csv").set_index("sampleid")

    shared = [g for g in s8.columns if g in shuf.index]
    fig, axes = plt.subplots(2, 3, figsize=(14.2, 8.2), dpi=180)
    rows = []

    for ax, cancer in zip(axes.ravel(), CANCERS):
        sample_ids = s9.index[s9["investigation"] == cancer]
        pooled = s8.loc[sample_ids, shared].sum(axis=0)
        x_raw = shuf.loc[shared].to_numpy(dtype=float)
        y_raw = pooled.to_numpy(dtype=float)
        positive = (x_raw > 0) & (y_raw > 0)
        x = [math.log10(v) for v in x_raw[positive]]
        y = [math.log10(v) for v in y_raw[positive]]
        reg = linregress(x, y)
        rho, rho_p = spearmanr(x, y)
        rows.append(
            {
                "cancer": cancer,
                "tcga_samples": len(sample_ids),
                "shared_positive_genera": len(x),
                "slope": reg.slope,
                "r_squared": reg.rvalue**2,
                "ols_p": reg.pvalue,
                "spearman_rho": rho,
                "spearman_p": rho_p,
            }
        )

        ax.set_facecolor("#f4f4f4")
        ax.grid(True, color="white", linewidth=0.6)
        ax.set_axisbelow(True)
        ax.scatter(
            [max(v, EPS) for v in x_raw],
            [max(v, EPS) for v in y_raw],
            s=11,
            alpha=0.48,
            color="#6f9fc9",
            edgecolor="none",
        )
        ax.set_xscale("log")
        ax.set_yscale("log")
        x_lo, x_hi = min(x), max(x)
        ax.plot(
            [10**x_lo, 10**x_hi],
            [10 ** (reg.slope * x_lo + reg.intercept), 10 ** (reg.slope * x_hi + reg.intercept)],
            color="#d33a32",
            linewidth=1.3,
        )
        ax.set_title(
            f"{cancer} (n={len(sample_ids)})\n"
            f"n={len(x)}, slope={reg.slope:.2f}, r$^2$={reg.rvalue**2:.2f} "
            f"(p={fmt_p(reg.pvalue)}), rho={rho:.2f} (p={fmt_p(rho_p)})",
            fontsize=8.2,
        )
        ax.set_xlabel("USC shuffled-DNA Kraken counts (summed, all 40 samples)", fontsize=7.3)
        ax.set_ylabel("Table S8 KrakenUniq counts (summed across samples)", fontsize=7.3)
        ax.tick_params(labelsize=6.5)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    fig.suptitle(
        "USC shuffled classifications compared with selected TCGA cancer cohorts",
        fontsize=11,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output, bbox_inches="tight")
    plt.close(fig)
    summary = Path(args.summary) if args.summary else output.with_name(f"{output.stem}_summary.tsv")
    pd.DataFrame(rows).to_csv(summary, sep="\t", index=False)
    print(output)
    print(summary)


if __name__ == "__main__":
    main()
