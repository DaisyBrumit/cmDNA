# Config changelog

Record every change to `pipeline.conf.sh`: what changed, why, and the evidence.

## 1.6.0 — 2026-12-08

- **Synthetic reads (step 8, Fig 6) matched to this pipeline's data:** `SYNTH_GC=0.435` and
  `SYNTH_LENGTH_SCALE=14.4` (new), `SYNTH_NAME=random_gc0435`. Both come from the low-GC sample
  of the step 7 pair, CTC_1204_PLASMA_2_2ND, on this pipeline's host-removed reads (step 6):
  - GC 0.43522, rounded to 3 decimals as UNCC did (their 0.4577 became 0.458);
  - mean read length 135.615 bp, which the length model min(150, max(50, round(150 − E))),
    E ~ Exp(scale), reaches at scale 14.4014; 14.4 gives 135.617 bp.

  UNCC's 0.458 and 10.7 were matched the same way to their unclipped reads (low-GC sample
  0.4577, mean 139.3 bp). On this pipeline's reads, 0.458 matches no plasma library (plasma GC
  is 0.431–0.447).
  - `RandomReadGenerator.java` and `FastqValidator.java` take GC and length scale as optional
    arguments; they were fixed in UNCC's source. Defaults reproduce UNCC's reads byte for byte.
    The base thresholds are computed in exact decimals, so "0.458" gives UNCC's literals 0.271,
    0.542 and 0.771.
  - The step 8 job still regenerates UNCC's pilot with UNCC's settings and checks its SHA-256s
    (`SYNTH_PILOT_*`), which proves the generator build. The full run then uses the new settings.
    The validator checks GC within 0.002 of `SYNTH_GC` and mean length within 1 bp of the model.
  - The comparison with UNCC's synthetic Bracken file runs only when the settings are UNCC's.
  - Step 8 must be rerun (generate, Kraken2, Bracken). Figure 6's labels follow the new GC.

## 1.5.0 — 2026-12-08

- **GC-shuffle pair (step 7, Figs 7-8): `GCPOWER_SAMPLES` is now CTC_1204_PLASMA_2_2ND and
  HBC1_PM_PLASMA_2_2ND** (GC 0.4352 and 0.4468 on this pipeline's host-removed reads;
  `06_tables/gc_per_sample.tsv`). Both are non-host-depleted plasma libraries, so the pair
  doesn't also differ in enrichment. The widest plasma gap (CTC_1204_PLASMA_1 0.4311 vs
  HBC1_PM_PLASMA_2_2ND 0.4468) was considered, but it mixes a depleted and a non-depleted
  library.
  - UNCC's pair (CTC_1204_PLASMA_1, HBC2_PM_PLASMA_1) was chosen for its GC gap on UNCC's
    unclipped reads (0.458 vs 0.484). On this pipeline's reads the gap is 0.431 vs 0.433, too
    small for the GC comparison: the cross-sample test gave 18.9% of genera at p < 0.05,
    vs 45.8% before.
  - The new pair still differs in donor (patient vs healthy) and depth (~0.90M vs ~0.86M read
    pairs).
  - Step 7 must be rerun for both samples.
  - `fig7.py` and `fig8.py` now take the two samples from the long table and order them by
    GC from `gc_per_sample.tsv`. They no longer name the samples in the code.

## 1.4.0 — 2026-12-08

- **`BRACKEN_THRESHOLD` removed**; `run_bracken.sh` no longer passes `-t`, so Bracken uses its
  own default, as the manuscript methods describe (`-l G -r 100`, no `-t`). The user asked for
  this to avoid confusion over which default applies.
  - For the pinned `bracken` 2.9 command that default is **0**. The v2.9 wrapper sets
    `THRESHOLD=0` and its help text says "default: 0". Bracken's README lists "Default = 10";
    that is `est_abundance.py`'s argparse default, which the `bracken` wrapper always overrides
    with its own `-t`. Only Bracken 2.7's wrapper defaulted to 10.
  - Results are unchanged: every earlier run passed `-t 0` explicitly, so no rerun is needed.
    Each Bracken log still records the value used, on its `est_abundance.py ... -t <n>` line.

## 1.3.0 — 2026-12-07

- **Adapter clipping is no longer optional.** `TRIM_ADAPTER_CLIP` is removed: step 1 always
  runs `ILLUMINACLIP:adapters.fasta:2:30:10` before quality trimming, as in the JHU original
  run, the refresh project's trimming (all 40 logs) and the manuscript. `check_config.sh` and
  `make_trim_arrays.sh` refuse to run if `TRIM_STEPS` doesn't start with `ILLUMINACLIP`.
  The switch existed only to compare with UNCC's unclipped reproduction.
- **Step 9, random-DNA Kraken2 database** (`RANDOMDB_*`, manuscript Fig 9), migrated from
  `daisy-cmdna-verification/synthetic_workflow` (`make_random_kraken_db.py` unchanged;
  `build_random_kraken_db.sbatch` and `run_pilot_random_db.sbatch` rewritten as
  `make_random_db.sh` and `--randomdb`). Settings as in the manuscript methods and the
  October 2026 build: 26 taxa, log-normal (σ 1) weights, 26,000 × 1 Mbp, GC 0.5, seed
  20261006, `--no-masking`, default k-mer settings, Bracken 100-mers.
  - **The database used is the October 2026 build itself** (`DB_ROOT/synthetic_kraken_daisy/`,
    the one behind Fig 9), not a rebuild. It was built with the Kraken2 2.1.2 module and
    Bracken from a source folder; it is classified with the pinned Kraken2 2.1.3 / Bracken 2.9
    (same database format). Step 9b checks its recorded `hash.k2d` md5 (`RANDOMDB_HASH_MD5`)
    and taxon split before running.
  - `make_random_db.sh` rebuilds it with the pinned envs for sites without it. Its taxon split
    is checked against `reference/random_db/taxon_manifest.tsv` (reproduced exactly with
    NumPy 1.26.4); a 2.1.3 build's `hash.k2d` may differ from the October md5.
  - UNCC's pilot rerun used Bracken thresholds 10 and 0; this pipeline uses its usual 0.
- Note (2026-12-08, no value changed): `BRACKEN_THRESHOLD=0` is the default of the pinned
  `bracken` 2.9 command (only Bracken 2.7 defaulted to 10), matching the manuscript's
  `-l G -r 100` with no `-t`.
- **Step 10, MetaPhlAn** (`METAPHLAN_*`, manuscript Table 3): MetaPhlAn 4.2.2, database
  `mpa_vJun23_CHOCOPhlAnSGB_202307`, both mates, `--offline`, as recorded in the headers of
  UNCC's profiles. New env `cmdna-metaphlan-4.2.2`. UNCC ran it on their unclipped
  host-removed reads; here it runs on this pipeline's.
- **TCGA tables:** source confirmed as Sepich-Poore et al., Oncogene 2024 (Tables S8/S9),
  manuscript reference 8.

## 1.2.0 — 2026-12-07

- **Step 8, synthetic GC=0.458 reads** (`SYNTH_*`, `JAVA_*`, July 2026 Fig 7), migrated
  from UNCC's `daisy-cmdna-verification/synthetic_workflow`. No existing setting changed.
  - Reads: UNCC's `RandomReadGenerator.java` and `FastqValidator.java`, copied unchanged
    to `scripts/preprocessing/java/`. 10,000,000 pairs, seeds 20260618/20260619, Java 17's
    L64X128MixRandom, per-base GC 0.458, lengths 50–150. New conda env `cmdna-java-17`.
  - Each run first regenerates UNCC's 100,000-pair pilot and stops unless its SHA-256s
    match UNCC's (`SYNTH_PILOT_SHA256_*`). openjdk 17.0.21.1 (conda-forge, macOS) matches.
  - Classification uses the same Kraken2/Bracken scripts and settings as every other read
    set (`--synthetic`). UNCC used the same database (`hash.k2d` md5 `e8336b18…`), Kraken2
    2.1.3 and Bracken 2.9 (`-r 100 -l G`, threshold 0), so the Bracken file should equal
    theirs. The analysis job reports whether it does.
  - Statistics: `synthetic_vs_tcga.py`, a Python port of UNCC's `CancerAnalysis.java`
    (per cancer type: pooled TCGA counts vs synthetic counts over shared genera, Spearman,
    Pearson, OLS, BH q-values). On UNCC's Bracken file it reproduces their
    `per_cancer_statistics_fdr.csv` to within 2e-16 (`scripts/tests/test_synthetic_vs_tcga.py`).
  - Not migrated: UNCC's random-DNA Kraken2 database (`make_random_kraken_db.py`) and its
    pilot reruns, and their report generator (`ReportGenerator.java`).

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
