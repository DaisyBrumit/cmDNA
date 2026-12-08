#!/usr/bin/env python3
"""Test for scripts/preprocessing/synthetic_vs_tcga.py (step 8 analysis).

Runs it on UNCC's July 2026 synthetic Bracken file (tests/data/uncc_synthetic/) and the
TCGA tables in reference/tcga, and requires the per-cancer statistics to match UNCC's
per_cancer_statistics_fdr.csv (from their Java CancerAnalysis).

    python scripts/tests/test_synthetic_vs_tcga.py      (cmdna-analysis env)
Exit status 0 = all checks passed.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
DATA = os.path.join(HERE, "data", "uncc_synthetic")
failures = 0


def check(cond, msg):
    global failures
    print(("  ok    " if cond else "  FAIL  ") + msg)
    failures += 0 if cond else 1


with tempfile.TemporaryDirectory() as t:
    p = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "preprocessing", "synthetic_vs_tcga.py"),
                        "--bracken", os.path.join(DATA, "random_gc0458.genus.bracken"),
                        "--tcga-counts", os.path.join(ROOT, "reference", "tcga", "TableS8_T2T_KrakenUniq_BIO_Fullset.csv"),
                        "--tcga-metadata", os.path.join(ROOT, "reference", "tcga", "TableS9_metadata_KrakenUniq_BIO_Fullset.csv"),
                        "--out-dir", t,
                        "--compare-bracken", os.path.join(DATA, "random_gc0458.genus.bracken")],
                       capture_output=True, text=True)
    print(p.stdout.strip())
    check(p.returncode == 0, "runs")
    check("identical genus counts" in p.stdout, "--compare-bracken reports a file identical to itself")
    ours = pd.read_csv(os.path.join(t, "synthetic_vs_tcga.tsv"), sep="\t")
    uncc = pd.read_csv(os.path.join(DATA, "per_cancer_statistics_fdr.csv"))
    check(list(ours.columns) == list(uncc.columns), "same columns as UNCC's table")
    check(list(ours.investigation) == list(uncc.investigation), "same 33 cancer types, same order")
    num = [c for c in uncc.columns if c != "investigation"]
    check(ours[["n_samples", "n_genera"]].equals(uncc[["n_samples", "n_genera"]]), "same sample and genus counts (282 shared genera)")
    rel = ((ours[num] - uncc[num]).abs() / uncc[num].abs().clip(lower=1e-300)).max().max()
    check(rel < 1e-9, f"every statistic matches UNCC's to 1e-9 (max relative difference {rel:.1e})")
    luad = ours.set_index("investigation").loc["TCGA-LUAD"]
    check(round(luad.spearman_rho, 4) == 0.6059 and round(luad.ols_slope, 3) == 1.640,
          "TCGA-LUAD: rho 0.6059, slope 1.640 (July 2026 Fig 7B)")

print(f"\n{'All checks passed' if failures == 0 else f'{failures} check(s) FAILED'}")
sys.exit(1 if failures else 0)
