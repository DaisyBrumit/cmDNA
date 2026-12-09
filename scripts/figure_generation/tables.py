#!/usr/bin/env python3
"""Manuscript Tables 1-3, written as TSV to FIGURE_DIR (table1.tsv, table2.tsv, table3.tsv).

Table 1  Pearson r of each sample group's pooled genus profile with pooled TCGA-LUAD
         (Sepich-Poore Table S8), unshuffled and shuffled. Homo is dropped, groups are pooled
         by summing counts, and r is computed on log10(count + 1) over the genera shared with
         Table S8 (282). Same computation as fig1.py panel C.
Table 2  The above-baseline genera (fig_7C_table.tsv, fdr_significant_5pct = 1) in UNCC's
         filter order: residual host DNA (Homo), known kit/reagent contaminants and
         control-enriched taxa (author lists in reference/table2_categories.tsv), the power
         floor (< 100 mean reads/sample), and the candidates left after all filters. Counts are
         mean unshuffled reads per sample over all libraries. MetaPhlAn corroboration: the
         genus is non-zero in at least one MetaPhlAn profile.
Table 3  Every genus MetaPhlAn calls in at least one sample, with the number of samples where
         it is non-zero under MetaPhlAn and under Kraken2/Bracken (unshuffled).

Genera that land in "candidate" without being listed as candidates in table2_categories.tsv
are reported in the log: the lists are author judgement and were made for UNCC's 23 genera.

    python tables.py                     # default paths (paths.py)
    python tables.py --mpa DIR --outlier-table fig_7C_table.tsv --outdir DIR
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

import bracken_combined
import paths

CATEGORIES = [  # (key, Table 2 label), in filter order
    ("host", "Residual host DNA"),
    ("contaminant", "Known kit / reagent contaminants"),
    ("control", "Higher in non-patient (healthy or process) controls"),
    ("low", "Low abundance (<100 reads/sample)"),
    ("candidate", "Candidate signals surviving all filters"),
]
LOW_ABUNDANCE = 100   # mean reads/sample


def groups(meta: pd.DataFrame):
    pat = meta["Sample"].fillna("").str.startswith("PC_Patient")
    hea = meta["Sample"].fillna("").str.startswith("Healthy")
    st = meta["SpecimenType"]
    return [
        ("Prostate cancer patient plasma", (st == "Plasma") & pat),
        ("Prostate cancer patient PBMC", (st == "PBMC") & pat),
        ("Healthy plasma", (st == "Plasma") & hea),
        ("Healthy PBMC", (st == "PBMC") & hea),
        ("Mock blood-draw control", st == "Mock_blood_draw_control"),
        ("SeraSeq reference-DNA control", st == "DNA_control"),
        ("All plasma", st == "Plasma"),
        ("All PBMC (buffy coat)", st == "PBMC"),
        ("All samples", st.notna()),
    ]


def table1(uns, shuf, meta, s8, s9):
    luad = s8.loc[s9.index[s9["investigation"] == "TCGA-LUAD"]].sum()
    rows = []
    for name, sel in groups(meta):
        ids = list(meta.index[sel])
        row = {"Study group": name, "n samples": len(ids)}
        for label, t in (("Unshuffled Pearson r", uns), ("Shuffled Pearson r", shuf)):
            pool = t.drop(index="Homo", errors="ignore")[ids].sum(axis=1)
            shared = sorted(set(pool.index) & set(luad.index))
            r = pearsonr(np.log10(pool[shared] + 1), np.log10(luad[shared].astype(float) + 1))[0]
            row[label] = f"{r:+.3f}"
            row[f"n genera ({label.split()[0].lower()})"] = len(shared)
        rows.append(row)
    return pd.DataFrame(rows)


def metaphlan_genera(mpa_dir: Path, samples) -> pd.DataFrame:
    """genus x sample relative abundance from MetaPhlAn *_profile.txt (genus-level rows)."""
    cols = {}
    for s in samples:
        f = mpa_dir / f"{s}_profile.txt"
        if not f.exists():
            raise FileNotFoundError(f"MetaPhlAn profile missing: {f}")
        p = pd.read_csv(f, sep="\t", comment="#", header=None,
                        names=["clade", "taxid", "rel", "extra"], usecols=[0, 1, 2])
        g = p[p["clade"].str.contains(r"\|g__[^|]+$", regex=True)]
        cols[s] = pd.Series(g["rel"].to_numpy(), index=g["clade"].str.replace(r".*\|g__", "", regex=True))
    return pd.DataFrame(cols).fillna(0.0)


def table2(outliers, uns, mpa, cats):
    mean = uns.sum(axis=1) / uns.shape[1]
    in_mpa = set(mpa.index[(mpa > 0).any(axis=1)])
    assign = {}
    for g in outliers:
        if g == "Homo":
            assign[g] = "host"
        elif cats.get(g) in ("contaminant", "control"):
            assign[g] = cats[g]
        elif mean.get(g, 0) < LOW_ABUNDANCE:
            assign[g] = "low"
        else:
            assign[g] = "candidate"
    rows, review = [], []
    for key, label in CATEGORIES:
        gs = sorted((g for g in outliers if assign[g] == key), key=lambda g: (-mean[g], g))
        corr = [g for g in gs if g in in_mpa]
        rows.append({
            "Category": label, "n": len(gs),
            "Taxa (mean reads/sample)": "; ".join(f"{g} ({mean[g]:,.0f})" for g in gs) or "—",
            "n in MPA": len(corr),
            "Corroborated by MetaPhlAn": ", ".join(corr) or "—",
        })
        if key == "candidate":
            review = [g for g in gs if cats.get(g) != "candidate"]
    return pd.DataFrame(rows), assign, mean, review


def table3(mpa, uns):
    nz_mpa = (mpa > 0).sum(axis=1)
    nz_mpa = nz_mpa[nz_mpa > 0]
    nz_k = (uns > 0).sum(axis=1)
    t = pd.DataFrame({"Genus": nz_mpa.index, "MetaPhlAn (n non-zero)": nz_mpa.to_numpy(),
                      "Kraken2 (n non-zero, unshuffled)": [int(nz_k.get(g, 0)) for g in nz_mpa.index]})
    return t.sort_values(["MetaPhlAn (n non-zero)", "Genus"], ascending=[False, True], kind="mergesort")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--unshuffled", default=paths.UNS, type=Path, help="step 4 Bracken combined table")
    ap.add_argument("--shuffled", default=paths.SHUF, type=Path, help="step 5 Bracken combined table")
    ap.add_argument("--outlier-table", default=paths.FIG6_TABLE, type=Path, help="fig_7C_table.tsv")
    ap.add_argument("--mpa", default=paths.MPA_DIR, type=Path, help="folder of MetaPhlAn *_profile.txt")
    ap.add_argument("--meta", default=paths.META, type=Path, help="sample_categories.txt")
    ap.add_argument("--categories", default=paths.REF / "table2_categories.tsv", type=Path)
    ap.add_argument("--table-s8", default=paths.TCGA_S8, type=Path)
    ap.add_argument("--table-s9", default=paths.TCGA_S9, type=Path)
    ap.add_argument("--outdir", default=paths.OUT, type=Path)
    a = ap.parse_args()

    meta = pd.read_csv(paths.require(a.meta, "sample categories"), sep="\t", index_col=0)
    uns = bracken_combined.frame(paths.require(a.unshuffled, "unshuffled Bracken table"))
    shuf = bracken_combined.frame(paths.require(a.shuffled, "shuffled Bracken table"))
    for name, t in (("unshuffled", uns), ("shuffled", shuf)):
        if set(t.columns) != set(meta.index):
            sys.exit(f"Error: {name} table samples differ from {a.meta}: "
                     f"{sorted(set(t.columns) ^ set(meta.index))}")
    s8 = pd.read_csv(paths.require(a.table_s8, "TCGA Table S8"), index_col=0)
    s9 = pd.read_csv(paths.require(a.table_s9, "TCGA Table S9"), index_col=0)
    ft = pd.read_csv(paths.require(a.outlier_table, "outlier table"), sep="\t")
    outliers = list(ft.loc[ft["fdr_significant_5pct"] == 1, "genus"])
    cats = pd.read_csv(a.categories, sep="\t", comment="#").set_index("genus")["category"].to_dict()
    mpa = metaphlan_genera(paths.require(a.mpa, "MetaPhlAn profile folder"), list(uns.columns))
    a.outdir.mkdir(parents=True, exist_ok=True)

    t1 = table1(uns, shuf, meta, s8, s9)
    t2, assign, mean, review = table2(outliers, uns, mpa, cats)
    t3 = table3(mpa, uns)
    for n, t in (("table1", t1), ("table2", t2), ("table3", t3)):
        t.to_csv(a.outdir / f"{n}.tsv", sep="\t", index=False)
        print(f"\n== {n}.tsv\n{t.to_string(index=False)}")

    pd.DataFrame({"genus": outliers, "category": [assign[g] for g in outliers],
                  "mean_reads_per_sample": [round(mean[g], 1) for g in outliers],
                  "in_category_list": [g in cats for g in outliers]}) \
        .to_csv(a.outdir / "table2_assignments.tsv", sep="\t", index=False)
    print(f"\n{len(outliers)} outliers; {len(t3)} MetaPhlAn genera; {mpa.shape[1]} MetaPhlAn profiles")
    if review:
        print("REVIEW: candidates not listed as candidates in table2_categories.tsv (the lists were "
              f"made for UNCC's 23 genera): {', '.join(review)}")
    print(f"wrote table1.tsv, table2.tsv, table2_assignments.tsv, table3.tsv to {a.outdir}")


if __name__ == "__main__":
    main()
