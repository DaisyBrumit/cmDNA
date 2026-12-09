#!/usr/bin/env python3
"""Manuscript Figure 9: genus-level results on unshuffled reads classified against the
random-DNA ("toy") Kraken2 database, laid out as in the NatureComms reference figure.

  (A) stacked relative-abundance bars, samples grouped by SpecimenType; the 8 taxa with the
      highest mean relative abundance are named, the rest binned into "Other"
  (B) PCoA on Bray-Curtis distance over taxon relative abundance
  (C) observed reads per synthetic taxon (summed over the 40 samples) vs base pairs of that
      taxon in the database library; OLS fit in log10 space

Merges UNCC's fig2_synth.py (A, B) and fig5_synth.py (C), later fig9ab.py and fig9c.py; the
computations are unchanged. There is no Homo row to remove: the database holds no human
sequence.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import spearmanr, pearsonr

import synth_data

OUT = synth_data.OUT / "fig9.png"

SPECIMEN_ORDER = ["DNA_control", "Mock_blood_draw_control", "PBMC", "Plasma"]
SPECIMEN_LABEL = {
    "DNA_control":             "DNA Control",
    "Mock_blood_draw_control": "Mock Blood",
    "PBMC":                    "Buffy Coat",
    "Plasma":                  "Plasma",
}
SPECIMEN_COLOR = {
    "DNA_control":             "#e8884c",
    "Mock_blood_draw_control": "#d2b94c",
    "PBMC":                    "#4ba39c",
    "Plasma":                  "#7a5aa3",
}
# fig1.py palette, assigned to taxa by mean relative abundance rank.
NAMED_PALETTE = ["#b6dad0", "#f0d57a", "#d9b8c9", "#9bbcd4",
                 "#c79f6f", "#f4ad7e", "#d04434", "#5d7896"]
OTHER_COLOR = "#4a9396"


# Same as fig1.py (copied so this runs without the manuscript data).
def bray_curtis(P):
    """P: n_samples x n_features (rel abundance, rows sum to 1).
    Returns n_samples x n_samples distance matrix."""
    n = P.shape[0]
    D = np.zeros((n, n))
    for i in range(n):
        for j in range(i+1, n):
            num = np.abs(P[i] - P[j]).sum()
            den = (P[i] + P[j]).sum()
            d = num/den if den > 0 else 0.0
            D[i, j] = D[j, i] = d
    return D

def pcoa(D, k=2):
    """Classical MDS / PCoA on distance matrix D."""
    n = D.shape[0]
    D2 = D**2
    J = np.eye(n) - np.ones((n, n))/n
    B = -0.5 * J @ D2 @ J
    vals, vecs = np.linalg.eigh(B)         # ascending order
    idx = np.argsort(vals)[::-1]
    vals, vecs = vals[idx], vecs[:, idx]
    pos = vals > 1e-9
    coords = vecs[:, pos][:, :k] * np.sqrt(vals[pos][:k])
    var_explained = vals[pos][:k] / vals[pos].sum()
    return coords, var_explained


DOT_COLOR = "#4ba39c"
FIT_COLOR = "#c2362f"


def fmt_p(pv):
    if pv == 0 or pv < 1e-300: return "<1e-300"
    if pv < 1e-3: return f"{pv:.1e}"
    return f"{pv:.3f}"


def main():
    taxa, samples, mat = synth_data.load_bracken()
    spec_map = synth_data.load_specimen_map()
    unknown = [s for s in samples if s not in spec_map]
    if unknown:
        raise ValueError(f"Samples missing from {synth_data.META}: {unknown}")

    col_tot = mat.sum(axis=0)
    empty = [s for s, t in zip(samples, col_tot) if t == 0]
    if empty:
        print(f"  WARNING: no Bracken reads in {empty}")
    col_tot[col_tot == 0] = 1
    P = (mat / col_tot).T          # n_samples x n_taxa

    mean_ra = P.mean(axis=0)
    order = np.argsort(-mean_ra)
    chosen = [taxa[i] for i in order[:len(NAMED_PALETTE)]]
    colors = dict(zip(chosen, NAMED_PALETTE))
    name_idx = {t: taxa.index(t) for t in chosen}
    print("Named taxa (mean rel abundance across samples):")
    for t in chosen:
        print(f"  {t:6s} {mean_ra[name_idx[t]]*100:5.2f}%")

    # Order samples within each specimen type by the top taxon's share.
    top_i = name_idx[chosen[0]]
    order_within = {}
    for st in SPECIMEN_ORDER:
        sids = [s for s in samples if spec_map[s] == st]
        sids.sort(key=lambda s: P[samples.index(s), top_i])
        order_within[st] = sids
    flat = [s for st in SPECIMEN_ORDER for s in order_within[st]]

    print("computing Bray-Curtis...")
    D = bray_curtis(P)
    coords, var_exp = pcoa(D, k=2)
    pc1, pc2 = coords[:, 0], coords[:, 1]

    rep, rep_label = synth_data.load_db_representation()
    counts = dict(zip(taxa, mat.sum(axis=1).tolist()))
    print(f"  Bracken : {len(taxa)} taxa, {len(samples)} samples")
    print(f"  DB      : {len(rep)} taxa ({rep_label})")
    missing = sorted(set(rep) - set(counts))
    if missing:
        print(f"  taxa in DB with no Bracken estimate (counted as 0): {missing}")
        counts.update({t: 0 for t in missing})

    shared = sorted(set(counts) & set(rep))
    xs = np.log10(np.array([counts[t] for t in shared]) + 1)
    ys = np.log10(np.array([rep[t]    for t in shared]) + 1)
    slope, intercept = np.polyfit(xs, ys, 1)
    rho, p_sp = spearmanr(xs, ys)
    r,   p_pe = pearsonr(xs, ys)
    print(f"  n={len(shared)} r^2={r*r:.3f} slope={slope:.2f} rho={rho:.3f} p={fmt_p(p_sp)}")


    fig = plt.figure(figsize=(14.5, 10.5), dpi=160)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.05], hspace=0.30, wspace=0.28,
                          width_ratios=[1.1, 1.0])

    # --- panel A ---
    axA = fig.add_subplot(gs[0, :])
    n = len(flat)
    bottom = np.zeros(n)
    Pf = P[[samples.index(s) for s in flat]]
    for t in chosen:
        axA.bar(range(n), Pf[:, name_idx[t]], bottom=bottom,
                color=colors[t], width=0.85, edgecolor="none")
        bottom = bottom + Pf[:, name_idx[t]]
    other = np.clip(1.0 - bottom, 0, None)
    axA.bar(range(n), other, bottom=bottom,
            color=OTHER_COLOR, width=0.85, edgecolor="none")
    axA.set_ylim(0, 1)
    axA.set_ylabel("Relative abundance", fontsize=11)
    axA.set_xticks([])
    axA.set_xlim(-0.7, n - 0.3)
    x = 0
    for st in SPECIMEN_ORDER:
        k = len(order_within[st])
        if k == 0: continue
        axA.plot([x - 0.3, x + k - 0.7], [-0.025, -0.025],
                 color="black", lw=0.8, clip_on=False)
        axA.text(x + (k - 1)/2, -0.07, SPECIMEN_LABEL[st],
                 ha="center", va="top", fontsize=10)
        x += k
    handles = [Patch(color=colors[t], label=t) for t in chosen]
    handles.append(Patch(color=OTHER_COLOR, label="Other"))
    axA.legend(handles=handles, loc="center left", bbox_to_anchor=(1.005, 0.5),
               frameon=False, fontsize=9, handlelength=1.4, handleheight=1.0,
               title="Synthetic taxon", title_fontsize=9)
    axA.text(-0.04, 1.04, "A", transform=axA.transAxes,
             fontsize=18, fontweight="bold")
    for s in ("top", "right"): axA.spines[s].set_visible(False)

    # --- panel B (PCoA) ---
    axB = fig.add_subplot(gs[1, 0])
    for st in SPECIMEN_ORDER:
        idxs = [k for k, s in enumerate(samples) if spec_map[s] == st]
        if not idxs: continue
        axB.scatter(pc1[idxs], pc2[idxs], s=55, alpha=0.85,
                    color=SPECIMEN_COLOR[st], edgecolor="white", lw=0.6,
                    label=st)
    axB.set_xlabel(f"PCoA 1 ({var_exp[0]*100:.1f}%)", fontsize=10)
    axB.set_ylabel(f"PCoA 2 ({var_exp[1]*100:.1f}%)", fontsize=10)
    axB.grid(True, color="#dadada", lw=0.5)
    axB.set_axisbelow(True)
    axB.legend(title="SpecimenType", loc="best", fontsize=8,
               title_fontsize=9, frameon=True)
    axB.text(-0.13, 1.04, "B", transform=axB.transAxes,
             fontsize=18, fontweight="bold")
    for s in ("top", "right"): axB.spines[s].set_visible(False)

    # --- panel C (reads vs database representation) ---
    ax = fig.add_subplot(gs[1, 1])
    ax.set_facecolor("#ececec")
    ax.grid(True, color="white", lw=0.7); ax.set_axisbelow(True)
    ax.scatter(xs, ys, s=40, alpha=0.8, color=DOT_COLOR, edgecolor="none")
    for t, x, y in zip(shared, xs, ys):
        ax.annotate(t, (x, y), xytext=(3, 3), textcoords="offset points", fontsize=7)
    x_lo, x_hi = xs.min(), xs.max()
    ax.plot([x_lo, x_hi],
            [slope*x_lo + intercept, slope*x_hi + intercept],
            color=FIT_COLOR, lw=1.4)
    ax.set_xlabel(r"log$_{10}$(observed read counts + 1)", fontsize=10)
    ax.set_ylabel(rf"log$_{{10}}$({rep_label} + 1)", fontsize=10)
    ax.set_title(f"Unshuffled (USC) vs random-DNA DB\n"
                 f"n={len(shared)} taxa,  "
                 f"r$^2$={r*r:.3f},  slope={slope:.2f},  "
                 f"ρ={rho:.3f} (p={fmt_p(p_sp)})", fontsize=9)
    ax.text(-0.15, 1.04, "C", transform=ax.transAxes, fontsize=18, fontweight="bold")
    for s in ("top", "right"): ax.spines[s].set_visible(False)


    fig.savefig(OUT, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
