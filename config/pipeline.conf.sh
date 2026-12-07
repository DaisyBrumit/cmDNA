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
export PIPELINE_CONFIG_VERSION="1.1.0"      # bump when any value below changes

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
# DECISION PENDING (runs B/C): the original JHU run clipped adapters, UNCC's run did not.
# 1 = clip adapters (JHU original; standard practice). 0 = no clipping (UNCC reproduction).
export TRIM_ADAPTER_CLIP=1
export TRIM_ADAPTERS="${CONFIG_DIR}/adapters.fasta"  # copy of /data/taldere1/blood_microbiome_usc/adapters.fasta
export TRIM_ILLUMINACLIP="ILLUMINACLIP:${TRIM_ADAPTERS}:2:30:10"
export TRIM_QUALITY_STEPS="SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50"
if [ "$TRIM_ADAPTER_CLIP" = "1" ]; then
	export TRIM_STEPS="${TRIM_ILLUMINACLIP} ${TRIM_QUALITY_STEPS}"
else
	export TRIM_STEPS="${TRIM_QUALITY_STEPS}"
fi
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
export BRACKEN_THRESHOLD=0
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
export GCPOWER_SAMPLES="CTC_1204_PLASMA_1 HBC2_PM_PLASMA_1"   # low-GC, high-GC plasma (manuscript)
export GCPOWER_N_SEEDS=20
export GCPOWER_R2_SEED_OFFSET=100

# -----------------------------------------------------------------------------
# 8. Analysis / figures (Python)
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

export LOG_TRIM="${LOG_ROOT}/01_trim"
export LOG_HOSTILE="${LOG_ROOT}/02_hostile"
export LOG_KRAKEN2="${LOG_ROOT}/03_kraken2"
export LOG_BRACKEN="${LOG_ROOT}/04_bracken"
export LOG_SHUFFLE="${LOG_ROOT}/05_shuffle"
export LOG_KRAKEN2_SHUF="${LOG_ROOT}/05_shuffle/kraken2"
export LOG_BRACKEN_SHUF="${LOG_ROOT}/05_shuffle/bracken"
export LOG_GC="${LOG_ROOT}/06_gc"
export LOG_GCPOWER="${LOG_ROOT}/07_gc_shuffles"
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
