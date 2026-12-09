#!/usr/bin/env python3
"""Manuscript Figure 4 (UNCC July draft: Figure 5): per-genus observed read counts plotted against the
number of k-mers that genus contributes to the Kraken2 standard database.

  (A) log10(unshuffled Daisy reads + 1)   vs log10(k-mer count + 1)
  (B) log10(shuffled  Daisy reads + 1)    vs log10(k-mer count + 1)
  (C) log10(TableS8 reads + 1)            vs log10(k-mer count + 1)
      where TableS8 counts are summed across all TCGA cancers / samples.

Each dot is a genus.  OLS regression line shown in red; correlation
statistics in the title.
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, pearsonr

import paths
import bracken_combined

UNS  = paths.require(paths.UNS,  "unshuffled G_bracken_combined.tsv")
SHUF = paths.require(paths.SHUF, "shuffled G_bracken_combined.tsv")
KMER = paths.require(paths.KMER, "genus_kmers.tsv")
S8   = paths.require(paths.TCGA_S8, "TableS8_T2T_KrakenUniq_BIO_Fullset.csv")
OUT  = paths.OUT / "fig4.png"

DOT_COLOR = "#4ba39c"
FIT_COLOR = "#c2362f"


def load_kmer():
    out = {}
    with open(KMER) as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for row in rdr:
            try: out[row["genus"]] = int(row["kmer_count_standard_db"])
            except (KeyError, ValueError): continue
    return out


def load_counts_summed(path):
    genera, _, mat = bracken_combined.load(path)   # Bracken combined table
    return dict(zip(genera, mat.sum(axis=1).tolist()))


def load_s8_summed():
    with open(S8) as f:
        rdr = csv.reader(f); hdr = next(rdr)
        genera = hdr[1:]
        totals = [0]*len(genera)
        for row in rdr:
            for j, v in enumerate(row[1:]): totals[j] += int(v)
    return dict(zip(genera, totals))


def fmt_p(pv):
    if pv == 0 or pv < 1e-300: return "<1e-300"
    if pv < 1e-3: return f"{pv:.1e}"
    return f"{pv:.3f}"


def panel(ax, counts, kmer, title, dot_size=8, dot_alpha=0.30):
    shared = sorted(set(counts) & set(kmer))
    xs = np.log10(np.array([counts[g] for g in shared]) + 1)
    ys = np.log10(np.array([kmer[g]   for g in shared]) + 1)
    mask = (xs > 0) | (ys > 0)
    x_fit, y_fit = xs[mask], ys[mask]
    slope, intercept = np.polyfit(x_fit, y_fit, 1)
    rho, p_sp = spearmanr(x_fit, y_fit)
    r,   p_pe = pearsonr(x_fit, y_fit)

    ax.set_facecolor("#ececec")
    ax.grid(True, color="white", lw=0.7); ax.set_axisbelow(True)
    ax.scatter(xs, ys, s=dot_size, alpha=dot_alpha,
               color=DOT_COLOR, edgecolor="none")
    x_lo, x_hi = xs.min(), xs.max()
    ax.plot([x_lo, x_hi],
            [slope*x_lo + intercept, slope*x_hi + intercept],
            color=FIT_COLOR, lw=1.4)
    ax.set_xlabel(r"log$_{10}$(observed read counts + 1)", fontsize=10)
    ax.set_ylabel(r"log$_{10}$(k-mer count in Kraken std DB + 1)", fontsize=10)
    ax.set_title(f"{title}\n"
                 f"n={len(x_fit)} genera,  "
                 f"r$^2$={r*r:.3f},  slope={slope:.2f},  "
                 f"ρ={rho:.3f} (p={fmt_p(p_sp)})", fontsize=9)
    for s in ("top", "right"): ax.spines[s].set_visible(False)


def main():
    print("loading...")
    kmer    = load_kmer()
    unshuf  = load_counts_summed(UNS)
    shuf    = load_counts_summed(SHUF)
    s8      = load_s8_summed()
    print(f"  k-mer table: {len(kmer)} genera")
    print(f"  unshuffled : {len(unshuf)} genera (sum across 40 Daisy samples)")
    print(f"  shuffled   : {len(shuf)} genera")
    print(f"  TableS8    : {len(s8)} genera (sum across all TCGA samples)")

    fig, axes = plt.subplots(1, 3, figsize=(16, 5.2), dpi=160)
    panel(axes[0], unshuf, kmer, "Unshuffled (USC)")
    panel(axes[1], shuf,   kmer, "Shuffled (USC)")
    panel(axes[2], s8,     kmer, "TableS8 (pooled across all TCGA cancers)",
          dot_size=32, dot_alpha=0.55)

    for ax, lab in zip(axes, "ABC"):
        ax.text(-0.13, 1.06, lab, transform=ax.transAxes,
                fontsize=18, fontweight="bold")

    fig.tight_layout()
    fig.savefig(OUT, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
