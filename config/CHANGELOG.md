# Config changelog

Record every change to `pipeline.conf.sh`: what changed, why, and the evidence.

## 1.1.0 — 2026-12-05

New analyses migrated from UNCC's daisy-cmdna-verification (July 2026 manuscript). No
existing setting changed.

- **Step 6, per-sample GC** (`GC_TABLE`): mean (G+C)/(A+C+G+T) over both mates of the
  host-removed reads, Ns excluded. This is the same definition as UNCC's `build_tables.py`
  `gc_per_sample.tsv`, with an extra `n_acgt_bases` column.
- **Step 7, GC noise-floor shuffles** (`GCPOWER_*`): `CTC_1204_PLASMA_1` (low GC) and
  `HBC2_PM_PLASMA_1` (high GC) shuffled with seeds 1–20 (R2 seed = seed + 100, as UNCC's
  `06_power_shuffles.sbatch`), then the same Kraken2/Bracken settings as every other read
  set. The output `gc_shuffles_long.tsv.gz` has UNCC's `power_simple_long.tsv` layout.
  - Unlike UNCC, all 20 seeds must be present; UNCC accepted 15.
  - The two samples were picked for their GC in UNCC's unclipped reads (0.458 / 0.484).
    Check their GC in step 6's table for this pipeline's reads.
- **TCGA reference tables** (`TCGA_*`, `reference/tcga/`): copied from UNCC's
  `daisy_data.zip` and checksummed. `check_config.sh` verifies them. The "S8/S9" names are
  their source's numbering, not tables of this manuscript. Source citation still to confirm.

## 1.0.1 — 2026-12-05

- Added the shuffled-read control as step 5 (`SHUFFLE_READS_DIR`, `LOG_KRAKEN2_SHUF`,
  `LOG_BRACKEN_SHUF`). No setting that affects results changed.
- `scripts/preprocessing/shuffle_reads.py` is UNCC's per-base shuffler
  (daisy-cmdna-verification/pipeline/shuffle_reads.py), plus the JHU script's block-size
  option (`SHUFFLE_KMER`, default 1). With `SHUFFLE_KMER=1` and seeds 1/2 its output is
  byte-identical to UNCC's. JHU's `refresh/scripts/shuffle.py` was not used: it was unseeded
  and wrote reads in the order they finished processing, which would break R1/R2 pairing.
- The shuffled reads are classified by the same Kraken2/Bracken scripts as the real reads
  (`--shuffled`), so the two read sets can't drift apart in settings.

## 1.0.0 — 2026-12-04 (initial)

The settings below combine the JHU original run (2025) with UNCC's reproduction (May 2026),
choosing for each step the option that another lab can reproduce exactly.

- **Raw data:** 40 paired runs from the SRA submission. Read counts are identical to the
  original. Mate 2 is named `*_3.fastq.gz`.
- **Trimmomatic 0.39 with ILLUMINACLIP** (`adapters.fasta:2:30:10`), then
  `SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50`. This is the JHU setting.
  UNCC left out ILLUMINACLIP. That is the prime suspect for UNCC keeping 5–51× more read
  pairs (mostly human), but it is not yet confirmed. **Pending:** runs B/C (no clipping
  with each Hostile version).
- **Hostile 2.0.0 / bowtie2 2.5.4, index `human-t2t-hla`.** Re-running the clipped reads
  with Hostile 1.1.0 (UNCC's version) gave reads_out identical to 2.0.0 for 39/39
  samples, so the version doesn't matter. 2.0.0 matches the original run and doesn't
  need 1.1.0's defopt 6.4.0 workaround.
- **Kraken2 2.1.3 with `k2_standard_20251015`.** This is a public, dated database, and the
  md5s match both the publisher's list and UNCC's copy. The old JHU database
  (`/data/taldere1/software/kraken_databases`, 5,013 genera) has no recorded build and
  can't be reproduced. The 2025 database has 5,469 genera and current NCBI names. With
  the input held constant, it classifies 0.16–0.35 percentage points more reads.
- **Bracken 2.9, 100-mers, threshold 0, genus level.** The run was sequenced 2×150 bp, but
  these are short circulating fragments: wherever a fragment is shorter than the read,
  ILLUMINACLIP cuts off the adapter read-through. So many reads Kraken2 classifies are
  well under 150 bp, and the 100-mer distribution is the better fit. 100 is also Bracken's
  default and what UNCC used (the UNCC tables behind Figs 1–8). The original JHU run used
  150. Decided 2026-12-04.
- **Shuffled control:** per-base (1-mer) shuffle within each read, seed 1 for R1 and
  seed 2 for R2, as in UNCC's `shuffle_reads.py`.
