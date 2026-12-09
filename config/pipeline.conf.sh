#!/bin/bash
# =============================================================================
# cmDNA pipeline: software versions, databases and analysis parameters
# =============================================================================
# Source this (it also sources paths.conf.sh) at the top of every pipeline script:
#     source "$(dirname "$0")/../../config/pipeline.conf.sh"
#
# This file is the single source of truth for WHAT is run. paths.conf.sh says WHERE.
# Change a value here only on purpose, and record why in config/CHANGELOG.md.
# Run config/check_config.sh after any change.
# =============================================================================

CONFIG_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CONFIG_DIR
source "${CONFIG_DIR}/paths.conf.sh"

export PIPELINE_NAME="cmDNA"
export PIPELINE_CONFIG_VERSION="1.6.0"      # bump when any value below changes

# -----------------------------------------------------------------------------
# Samples
# -----------------------------------------------------------------------------
# 40 paired runs (48 SRA runs minus 8 empty). Mate 2 is named *_3.fastq.gz.
export SAMPLE_SHEET="${CONFIG_DIR}/samples.tsv"   # columns: sample  r1  r2
export READ_LENGTH=150                              # sequenced length, 2 x 150 bp (not the Bracken setting)

# -----------------------------------------------------------------------------
# 1. Adapter and quality trimming: Trimmomatic
# -----------------------------------------------------------------------------
export TRIMMOMATIC_VERSION="0.39"
export TRIMMOMATIC_ENV="cmdna-trimmomatic-0.39"
export TRIM_THREADS=6
# Adapters are always clipped (ILLUMINACLIP), as in the JHU original run and the manuscript.
# There is no option to skip it: see CHANGELOG 1.3.0.
export TRIM_ADAPTERS="${CONFIG_DIR}/adapters.fasta"  # copy of /data/taldere1/blood_microbiome_usc/adapters.fasta
export TRIM_ILLUMINACLIP="ILLUMINACLIP:${TRIM_ADAPTERS}:2:30:10"
export TRIM_QUALITY_STEPS="SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50"
export TRIM_STEPS="${TRIM_ILLUMINACLIP} ${TRIM_QUALITY_STEPS}"
export TRIM_EXTRA_ARGS="-validatePairs"

# -----------------------------------------------------------------------------
# 2. Host read removal: Hostile
# -----------------------------------------------------------------------------
# Hostile 2.0.0 and 1.1.0 gave identical reads_out on 39/39 samples (Dec 2026 test),
# so the version does not change results. 2.0.0 is used: it matches the original JHU
# run and doesn't need 1.1.0's defopt workaround.
export HOSTILE_VERSION="2.0.0"
export HOSTILE_ENV="cmdna-hostile-2.0.0"
export HOSTILE_BOWTIE2_VERSION="2.5.4"
export HOSTILE_ALIGNER="bowtie2"
export HOSTILE_INDEX_NAME="human-t2t-hla"
export HOSTILE_THREADS=6
# Hostile reads its index from HOSTILE_CACHE_DIR (set in paths.conf.sh).

# -----------------------------------------------------------------------------
# 3. Taxonomic classification: Kraken2
# -----------------------------------------------------------------------------
# Public, versioned, md5-verifiable database (the one UNCC used). The old JHU database
# (/data/taldere1/software/kraken_databases) has no recorded build date, so it can't be
# rebuilt elsewhere.
export KRAKEN2_VERSION="2.1.3"
export KRAKEN2_ENV="cmdna-kraken2-2.1.3"
export KRAKEN2_DB_NAME="k2_standard_20251015"
export KRAKEN2_DB_URL="https://genome-idx.s3.amazonaws.com/kraken/k2_standard_20251015.tar.gz"
export KRAKEN2_DB_MD5_URL="https://genome-idx.s3.amazonaws.com/kraken/standard_20251015/standard.md5"
export KRAKEN2_DB="${DB_ROOT}/${KRAKEN2_DB_NAME}"
export KRAKEN2_THREADS=24
export KRAKEN2_CONFIDENCE=0          # Kraken2 default, stated explicitly
export KRAKEN2_FLAGS="--paired --memory-mapping --report-zero-counts --use-names --confidence ${KRAKEN2_CONFIDENCE}"

# -----------------------------------------------------------------------------
# 4. Abundance re-estimation: Bracken
# -----------------------------------------------------------------------------
export BRACKEN_VERSION="2.9"
export BRACKEN_ENV="cmdna-bracken-2.9"
# 100-mer distribution: after adapter clipping, many cmDNA reads are shorter than the 150 bp
# sequenced length, so 100 sits closer to the reads Kraken2 actually classifies.
# Also Bracken's default, and what UNCC used (the original JHU run used 150).
export BRACKEN_READ_LEN=100
# Threshold (-t): not set. Bracken runs with its own default. For the pinned `bracken` 2.9 command
# that is 0 (THRESHOLD=0 in the wrapper; its help says "default: 0"). Bracken's README gives 10,
# but that is est_abundance.py's own default, which the `bracken` command always overrides.
# Each Bracken log records the value used (the est_abundance.py line ends in -t <n>).
export BRACKEN_LEVELS="G"            # genus (manuscript tables). Add e.g. "P C O F G S" if needed.

# -----------------------------------------------------------------------------
# 5. Shuffled-read control (per-base / 1-mer shuffle of host-removed reads)
# -----------------------------------------------------------------------------
# scripts/preprocessing/shuffle_reads.py; with these values its output matches UNCC's
# shuffle_reads.py exactly. The shuffled reads then go through the SAME Kraken2 and Bracken
# settings as above (make_kraken_arrays.sh / make_bracken_arrays.sh --shuffled).
export SHUFFLE_KMER=1                # block size in bases; 1 = base order randomised within each read
export SHUFFLE_SEED_R1=1             # same seeds for every sample, as UNCC
export SHUFFLE_SEED_R2=2

# -----------------------------------------------------------------------------
# 6. Per-sample GC content (mean GC of each sample's host-removed reads, both mates;
#    Ns excluded). Shuffling keeps GC, so this also describes the shuffled reads.
# -----------------------------------------------------------------------------
export GC_TABLE="${OUT_ROOT}/06_tables/gc_per_sample.tsv"   # sample  mean_gc  n_reads  n_acgt_bases

# -----------------------------------------------------------------------------
# 7. GC noise-floor shuffles (July 2026 Figs 8-9): two plasma samples shuffled with
#    20 seeds each, then classified with the same Kraken2/Bracken settings as above.
#    The spread across seeds is the artifact-only noise at each genus.
#    Seeds as in UNCC's 06_power_shuffles.sbatch: R1 = seed, R2 = seed + 100.
# -----------------------------------------------------------------------------
# Two non-host-depleted plasma libraries spanning this pipeline's plasma GC range (step 6,
# host-removed reads): CTC_1204_PLASMA_2_2ND 0.4352 (patient) and HBC1_PM_PLASMA_2_2ND 0.4468
# (healthy), 1.2 points apart. Both non-depleted, so enrichment doesn't differ between them.
# UNCC's pair (CTC_1204_PLASMA_1, HBC2_PM_PLASMA_1) was 0.458 vs 0.484 on their unclipped reads
# but is 0.431 vs 0.433 here. Figs 7-8 order the two samples by GC.
export GCPOWER_SAMPLES="CTC_1204_PLASMA_2_2ND HBC1_PM_PLASMA_2_2ND"   # low-GC, high-GC plasma
export GCPOWER_N_SEEDS=20
export GCPOWER_R2_SEED_OFFSET=100

# -----------------------------------------------------------------------------
# 8. Synthetic reads (manuscript Fig 6): 10 million random read pairs with no biological
#    signal, classified with the same Kraken2/Bracken settings, then compared with pooled TCGA
#    genus counts for each cancer type.
#    Generator: UNCC's RandomReadGenerator.java (Java 17, L64X128MixRandom), with the GC target
#    and length scale made arguments (config 1.6.0). Per base p(G)=p(C)=SYNTH_GC/2,
#    p(A)=p(T)=(1-SYNTH_GC)/2; no Ns; length min(150, max(50, round(150 - E))),
#    E ~ Exponential(mean SYNTH_LENGTH_SCALE); quality all 'I'.
#    Both are matched to the low-GC sample of the step 7 pair, CTC_1204_PLASMA_2_2ND, on this
#    pipeline's host-removed reads (06_tables/gc_per_sample.tsv): GC 0.43522 -> 0.435, and
#    mean read length 135.615 bp -> scale 14.4 (model mean 135.617 bp). UNCC used 0.458 and
#    10.7, matched the same way to their unclipped reads (low-GC sample 0.4577, mean 139.3 bp).
#    Before the full run, the job regenerates UNCC's 100,000-pair pilot with UNCC's settings
#    and checks it against these SHA-256s. That proves this Java build is UNCC's generator; the
#    full run then uses SYNTH_GC and SYNTH_LENGTH_SCALE.
# -----------------------------------------------------------------------------
export JAVA_ENV="cmdna-java-17"
export JAVA_MAJOR_VERSION=17
export SYNTH_GC="0.435"                  # GC target (UNCC: 0.458)
export SYNTH_LENGTH_SCALE="14.4"         # read-length scale (UNCC: 10.7)
export SYNTH_NAME="random_gc0435"
export SYNTH_PAIRS=10000000
export SYNTH_SEED_R1=20260618
export SYNTH_SEED_R2=20260619
export SYNTH_PILOT_PAIRS=100000
export SYNTH_PILOT_SHA256_R1="1aa1199602f3ed580c622374d296d2d6950344117db6d7132c901300cd3d89b1"
export SYNTH_PILOT_SHA256_R2="4c2ef20670dad46ce1d8103276d21dfe9572032152422e394f4b9e4e84526ce7"

# -----------------------------------------------------------------------------
# 9. Random-DNA Kraken2 database (manuscript Fig 9): 26 fictional genera A-Z (one species
#    each), represented unequally (log-normal weights, sigma 1) by 26,000 random 1-Mbp
#    sequences (2.6e10 bp, uniform bases, NumPy default_rng seed 20261006). Built with
#    kraken2-build --no-masking and default k-mer/minimizer settings, plus a 100-mer Bracken
#    distribution. The unshuffled host-removed reads are then classified against it with the
#    same Kraken2/Bracken settings as everything else (--randomdb).
#    The database used is the October 2026 build (daisy-cmdna-verification work), already on
#    the cluster under DB_ROOT/synthetic_kraken_daisy/. Classification checks its hash.k2d md5
#    and taxon split before running. make_random_db.sh rebuilds it from scratch (for a new site;
#    it does nothing if the database exists) with make_random_kraken_db.py, unchanged, and stops
#    unless the taxon split equals reference/random_db/taxon_manifest.tsv.
# -----------------------------------------------------------------------------
export RANDOMDB_SEED=20261006
export RANDOMDB_N_TAXA=26
export RANDOMDB_TOTAL_BP=2.6e10
export RANDOMDB_SEQ_LEN=1000000
export RANDOMDB_DISTRIBUTION=lognormal
export RANDOMDB_SIGMA=1.0
export RANDOMDB_GC=0.5
export RANDOMDB_NAME="random_db_2.6e10_lognormal_seed20261006"
export RANDOMDB_DIR="${DB_ROOT%/}/synthetic_kraken_daisy/${RANDOMDB_NAME}"
export RANDOMDB_KRAKEN2_DB="${RANDOMDB_DIR}/kraken_db"
export RANDOMDB_MANIFEST="${CMDNA_ROOT}/reference/random_db/taxon_manifest.tsv"
export RANDOMDB_THREADS=48
# hash.k2d md5 of the October 2026 build (kraken2-build from the Kraken2 2.1.2 module; Bracken
# distribution from a Bracken source folder). Step 9b refuses any database whose recorded md5
# differs. A rebuild with this pipeline's Kraken2 2.1.3 may differ: if so, set this to the new
# md5 deliberately and note it in config/CHANGELOG.md.
export RANDOMDB_HASH_MD5="ca292ea379d612714915bf8d8d3e2539"

# -----------------------------------------------------------------------------
# 10. MetaPhlAn (manuscript Table 3): marker-gene profiles of the host-removed reads, as an
#     independent check on Kraken2. Version, database and flags as in UNCC's profiles
#     (daisy-cmdna-verification/data/metaphlan/*_profile.txt headers).
# -----------------------------------------------------------------------------
export METAPHLAN_VERSION="4.2.2"
export METAPHLAN_ENV="cmdna-metaphlan-4.2.2"
export METAPHLAN_INDEX="mpa_vJun23_CHOCOPhlAnSGB_202307"
export METAPHLAN_DB_DIR="${DB_ROOT%/}/metaphlan_vJun23"
export METAPHLAN_THREADS=12

# -----------------------------------------------------------------------------
# 11. Analysis / figures (Python)
# -----------------------------------------------------------------------------
export ANALYSIS_ENV="cmdna-analysis"

# -----------------------------------------------------------------------------
# Reference data (tracked in this repo; see reference/README.md)
# -----------------------------------------------------------------------------
# TCGA genus counts (KrakenUniq, T2T host filtering) and sample metadata, compared with
# the Daisy reads in the TCGA panels (e.g. TCGA-LUAD). Named as in their source's
# supplement; they are not tables of the cmDNA manuscript.
export TCGA_DIR="${CMDNA_ROOT}/reference/tcga"
export TCGA_COUNTS="${TCGA_DIR}/TableS8_T2T_KrakenUniq_BIO_Fullset.csv"
export TCGA_METADATA="${TCGA_DIR}/TableS9_metadata_KrakenUniq_BIO_Fullset.csv"

# -----------------------------------------------------------------------------
# Output layout (under OUT_ROOT from paths.conf.sh)
# -----------------------------------------------------------------------------
export TRIM_DIR="${OUT_ROOT}/01_trimmed"
export HOSTILE_DIR="${OUT_ROOT}/02_host_removed"
export KRAKEN2_DIR="${OUT_ROOT}/03_kraken2"
export BRACKEN_DIR="${OUT_ROOT}/04_bracken"
export SHUFFLE_DIR="${OUT_ROOT}/05_shuffled"
export SHUFFLE_READS_DIR="${OUT_ROOT}/05_shuffled/reads"
export KRAKEN2_SHUF_DIR="${OUT_ROOT}/05_shuffled/kraken2"
export BRACKEN_SHUF_DIR="${OUT_ROOT}/05_shuffled/bracken"
export TABLE_DIR="${OUT_ROOT}/06_tables"
export GCPOWER_DIR="${OUT_ROOT}/07_gc_shuffles"
export GCPOWER_READS_DIR="${OUT_ROOT}/07_gc_shuffles/reads"
export GCPOWER_SHEET="${OUT_ROOT}/07_gc_shuffles/gc_shuffle_samples.tsv"   # written by make_shuffle_arrays.sh --gcpower
export GCPOWER_LONG_TABLE="${OUT_ROOT}/06_tables/gc_shuffles_long.tsv.gz"  # sample  seed  genus  count
export SYNTH_DIR="${OUT_ROOT}/08_synthetic"
export SYNTH_READS_DIR="${OUT_ROOT}/08_synthetic/reads"
export SYNTH_SHEET="${OUT_ROOT}/08_synthetic/synthetic_samples.tsv"   # written by make_synthetic_reads.sh
export SYNTH_STATS="${OUT_ROOT}/06_tables/synthetic_vs_tcga.tsv"      # per-cancer statistics (Fig 7)
export RANDOMDB_OUT_DIR="${OUT_ROOT}/09_random_db"
export METAPHLAN_DIR="${OUT_ROOT}/10_metaphlan"

export LOG_TRIM="${LOG_ROOT}/01_trim"
export LOG_HOSTILE="${LOG_ROOT}/02_hostile"
export LOG_KRAKEN2="${LOG_ROOT}/03_kraken2"
export LOG_BRACKEN="${LOG_ROOT}/04_bracken"
export LOG_SHUFFLE="${LOG_ROOT}/05_shuffle"
export LOG_KRAKEN2_SHUF="${LOG_ROOT}/05_shuffle/kraken2"
export LOG_BRACKEN_SHUF="${LOG_ROOT}/05_shuffle/bracken"
export LOG_GC="${LOG_ROOT}/06_gc"
export LOG_GCPOWER="${LOG_ROOT}/07_gc_shuffles"
export LOG_SYNTH="${LOG_ROOT}/08_synthetic"
export LOG_RANDOMDB="${LOG_ROOT}/09_random_db"
export LOG_METAPHLAN="${LOG_ROOT}/10_metaphlan"
export LOG_PROVENANCE="${LOG_ROOT}/provenance"

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
# activate a conda env by name
cmdna_activate() {
	source "$(conda info --base)/etc/profile.d/conda.sh" || return 1
	conda activate "$1" || { echo "Error: could not activate conda env $1" >&2; return 1; }
}
# sample sheet row for a 0-based SLURM array index: prints "sample<TAB>r1<TAB>r2"
cmdna_sample_row() { awk -v i="$(( $1 + 2 ))" 'NR==i' "$SAMPLE_SHEET"; }
cmdna_n_samples()  { echo $(( $(grep -c . "$SAMPLE_SHEET") - 1 )); }
