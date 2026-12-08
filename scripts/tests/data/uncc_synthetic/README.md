# UNCC's July 2026 synthetic-read results (test fixtures)

Copied from `daisy-cmdna-verification/data/` (files dated 2026-07-27):

| File | What it is |
|---|---|
| `random_gc0458.genus.bracken` | Bracken genus output for UNCC's 10M synthetic GC=0.458 read pairs (Kraken2 2.1.3, k2 standard 2025-10-15, Bracken 2.9 `-r 100 -l G`) |
| `per_cancer_statistics_fdr.csv` | Their `CancerAnalysis.java` result: synthetic vs pooled TCGA per cancer type (July 2026 Fig 7) |

Used by `scripts/tests/test_synthetic_vs_tcga.py`, and by step 8c to report whether a new
run's Bracken counts equal UNCC's.
