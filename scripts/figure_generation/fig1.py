#!/usr/bin/env python3
"""Manuscript Figure 1 (UNCC July draft: Figure 2), with three panels:
  (A) Genus-level stacked relative-abundance bar chart, samples grouped by
      SpecimenType (DNA control / Mock blood / Buffy coat / Plasma). Top
      genera shown with named colors, everything else binned into "Other".
      Palette matched to the original Fig 2 vibe (muted; cream Bradyrhizobium,
      teal Other).
  (B) PCoA on Bray-Curtis distance over genus rel abundance, colored by
      SpecimenType (DNA_control / Mock_blood_draw_control / PBMC / Plasma).
  (C) NEW: pooled per-genus Kraken counts in Daisy plasma vs TCGA-LUAD --
      the apparent biology that turns out to be a classification artifact.
"""
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.stats import spearmanr, pearsonr

import paths
import bracken_combined

UNS  = paths.require(paths.UNS,     "unshuffled G_bracken_combined.tsv")
META = paths.require(paths.META,    "sample_categories.txt")
S8   = paths.require(paths.TCGA_S8, "TableS8_T2T_KrakenUniq_BIO_Fullset.csv")
S9   = paths.require(paths.TCGA_S9, "TableS9_metadata_KrakenUniq_BIO_Fullset.csv")
OUT  = paths.OUT / "fig1.png"

SPECIMEN_ORDER = ["DNA_control", "Mock_blood_draw_control", "PBMC", "Plasma"]
SPECIMEN_LABEL = {
    "DNA_control":             "DNA Control",
    "Mock_blood_draw_control": "Mock Blood",
    "PBMC":                    "Buffy Coat",
    "Plasma":                  "Plasma",
}
SPECIMEN_COLOR = {
    "DNA_control":             "#e8884c",   # orange
    "Mock_blood_draw_control": "#d2b94c",   # ochre / dark yellow
    "PBMC":                    "#4ba39c",   # teal
    "Plasma":                  "#7a5aa3",   # purple
}

# The 8 most abundant genera are colored (manuscript caption), the rest pooled as "Other".
# Colors go to genera by abundance rank, in the order fig2.py uses.
PALETTE_SEQ = [
    "#b6dad0",   # pale teal
    "#f0d57a",   # cream / pale yellow
    "#d9b8c9",   # lavender
    "#9bbcd4",   # muted sky blue
    "#c79f6f",   # tan
    "#f4ad7e",   # peach
    "#d04434",   # brick red
    "#5d7896",   # slate blue
]
OTHER_COLOR = "#4a9396"   # dark teal

# -----------------------------------------------------------------
def load_unshuffled():
    return bracken_combined.load(UNS)   # Bracken combined table (step 4)

def load_specimen_map():
    out = {}
    with open(META) as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for row in rdr: out[row["sampList"]] = row["SpecimenType"]
    return out

def load_s8():
    with open(S8) as f:
        rdr = csv.reader(f); hdr = next(rdr)
        genera = hdr[1:]
        per_sample = {row[0]: [int(v) for v in row[1:]] for row in rdr}
    return genera, per_sample

def load_s9_cancer():
    out = {}
    with open(S9) as f:
        rdr = csv.reader(f); hdr = next(rdr)
        sid_i = hdr.index("sampleid"); inv_i = hdr.index("investigation")
        for row in rdr: out[row[sid_i]] = row[inv_i]
    return out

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

# -----------------------------------------------------------------
def main():
    print("loading Daisy unshuffled...")
    genera, samples, mat = load_unshuffled()
    spec_map = load_specimen_map()

    homo = genera.index("Homo")
    mat_nh = np.delete(mat, homo, axis=0)
    genera_nh = [g for i, g in enumerate(genera) if i != homo]
    col_tot = mat_nh.sum(axis=0)
    col_tot[col_tot == 0] = 1
    P = mat_nh / col_tot       # rel abundance, per sample
    P = P.T                    # n_samples x n_features

    # ---- the 8 genera with the highest mean rel abundance ----
    mean_ra = P.mean(axis=0)
    order = np.argsort(-mean_ra)
    chosen = [genera_nh[i] for i in order[:len(PALETTE_SEQ)]]
    NAMED_COLORS = {g: PALETTE_SEQ[i] for i, g in enumerate(chosen)}
    NAMED_COLORS["Other"] = OTHER_COLOR
    name_idx = {g: genera_nh.index(g) for g in chosen}
    print("Named genera (mean rel abundance across 40 samples):")
    for g in chosen:
        print(f"  {g:22s} {mean_ra[name_idx[g]]*100:5.2f}%")

    # ---- (A) stacked bar ----
    # Order samples within each specimen type by Bradyrhizobium share for
    # a clean visual progression (lowest -> highest)
    brady_i = genera_nh.index("Bradyrhizobium")
    order_within = {}
    for st in SPECIMEN_ORDER:
        sids = [s for s in samples if spec_map.get(s) == st]
        sids.sort(key=lambda s: P[samples.index(s), brady_i])
        order_within[st] = sids
    flat = []
    for st in SPECIMEN_ORDER: flat += order_within[st]

    # ---- (B) PCoA on Bray-Curtis ----
    print("computing Bray-Curtis...")
    D = bray_curtis(P)
    coords, var_exp = pcoa(D, k=2)
    pc1, pc2 = coords[:, 0], coords[:, 1]

    # ---- (C) Daisy plasma vs TCGA-LUAD scatter ----
    print("loading TableS8 / S9 and pooling LUAD...")
    s8_g, s8_per = load_s8()
    sid2inv = load_s9_cancer()
    plasma_sids = [s for s in samples if spec_map.get(s) == "Plasma"]
    plasma_idx  = [samples.index(s) for s in plasma_sids]
    daisy_plasma_counts = {g: int(mat[i].sum()) if False else 0
                           for i, g in enumerate(genera)}
    # actual pooling: sum across plasma samples (use raw counts incl Homo? no — drop Homo)
    daisy_plasma_counts = {}
    for i, g in enumerate(genera):
        if g == "Homo": continue
        daisy_plasma_counts[g] = int(mat[i, plasma_idx].sum())
    luad_pool = {g: 0 for g in s8_g}
    luad_n = 0
    for sid, vec in s8_per.items():
        if sid2inv.get(sid) != "TCGA-LUAD": continue
        luad_n += 1
        for j, g in enumerate(s8_g): luad_pool[g] += vec[j]
    shared = sorted(set(daisy_plasma_counts) & set(s8_g))
    xs = np.log10(np.array([daisy_plasma_counts[g] for g in shared]) + 1)
    ys = np.log10(np.array([luad_pool[g]            for g in shared]) + 1)
    rho_c, p_sp = spearmanr(xs, ys)
    r_c,   p_pe = pearsonr(xs, ys)
    print(f"  USC plasma vs TCGA-LUAD (n_LUAD={luad_n}, n_shared={len(shared)}): "
          f"rho={rho_c:.3f}, r={r_c:.3f}")

    # =================================================================
    # figure layout: A = full top row, B / C = bottom row side by side
    # =================================================================
    fig = plt.figure(figsize=(13.5, 10), dpi=160)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.0], width_ratios=[1, 1],
                          hspace=0.32, wspace=0.22)

    # --- panel A ---
    axA = fig.add_subplot(gs[0, :])
    n = len(flat)
    bottom = np.zeros(n)
    flat_idx = [samples.index(s) for s in flat]
    Pf = P[flat_idx]
    # named bars
    for g in chosen:
        col = NAMED_COLORS[g]; i_g = name_idx[g]
        axA.bar(range(n), Pf[:, i_g], bottom=bottom,
                color=col, width=0.85, edgecolor="none")
        bottom = bottom + Pf[:, i_g]
    other = 1.0 - bottom
    other = np.clip(other, 0, None)
    axA.bar(range(n), other, bottom=bottom,
            color=NAMED_COLORS["Other"], width=0.85, edgecolor="none")

    # group bracket annotations
    axA.set_ylim(0, 1)
    axA.set_yscale("linear")
    axA.set_ylabel("Relative abundance", fontsize=11)
    axA.set_xticks([])
    axA.set_xlim(-0.7, n - 0.3)
    # bracket lines + group labels under the x axis
    x = 0
    for st in SPECIMEN_ORDER:
        k = len(order_within[st])
        if k == 0: continue
        axA.plot([x - 0.3, x + k - 0.7], [-0.025, -0.025],
                 color="black", lw=0.8, clip_on=False)
        axA.text(x + (k - 1)/2, -0.07, SPECIMEN_LABEL[st],
                 ha="center", va="top", fontsize=10)
        x += k
    # legend
    handles = [Patch(color=NAMED_COLORS[g], label=g) for g in list(NAMED_COLORS)]
    leg = axA.legend(handles=handles, loc="center left",
                     bbox_to_anchor=(1.005, 0.5),
                     frameon=False, fontsize=9,
                     handlelength=1.4, handleheight=1.0)
    for t in leg.get_texts():
        if t.get_text() != "Other": t.set_fontstyle("italic")
    axA.text(-0.04, 1.04, "A", transform=axA.transAxes,
             fontsize=18, fontweight="bold")
    for s in ("top", "right"): axA.spines[s].set_visible(False)

    # --- panel B (PCoA) ---
    axB = fig.add_subplot(gs[1, 0])
    for st in SPECIMEN_ORDER:
        idxs = [k for k, s in enumerate(samples) if spec_map.get(s) == st]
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

    # --- panel C (Daisy plasma vs TCGA-LUAD) ---
    axC = fig.add_subplot(gs[1, 1])
    axC.set_facecolor("#f4f4f4")
    axC.grid(True, color="white", lw=0.5); axC.set_axisbelow(True)
    axC.scatter(xs, ys, s=18, alpha=0.55, color="#3a6ea5", edgecolor="none")
    # OLS line in log10 space
    slope, intercept = np.polyfit(xs, ys, 1)
    x_lo, x_hi = xs.min(), xs.max()
    axC.plot([x_lo, x_hi], [slope*x_lo + intercept, slope*x_hi + intercept],
             color="#c2362f", lw=1.4)
    def fmt_p(pv):
        if pv == 0 or pv < 1e-300: return "<1e-300"
        if pv < 1e-3: return f"{pv:.1e}"
        return f"{pv:.3f}"
    axC.set_xlabel(r"log$_{10}$(USC plasma pooled Kraken count + 1)",
                   fontsize=10)
    axC.set_ylabel(r"log$_{10}$(TCGA-LUAD pooled count + 1)", fontsize=10)
    axC.set_title(
        f"plasma cmDNA vs TCGA-LUAD\n"
        f"n={luad_n} LUAD, {len(shared)} shared genera;  "
        f"ρ={rho_c:.3f} (p={fmt_p(p_sp)})", fontsize=9)
    axC.text(-0.13, 1.04, "C", transform=axC.transAxes,
             fontsize=18, fontweight="bold")
    for s in ("top", "right"): axC.spines[s].set_visible(False)

    fig.tight_layout()
    fig.savefig(OUT, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {OUT}")

if __name__ == "__main__":
    main()
