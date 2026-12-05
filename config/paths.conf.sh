#!/bin/bash
# =============================================================================
# cmDNA pipeline: site-specific paths
# =============================================================================
# The only file a new user should need to edit. Replace every __SET_ME__ value.
# config/check_config.sh refuses to pass while any __SET_ME__ is left.
# Paths must be absolute.
# =============================================================================

# This repository on the cluster (folder that contains config/, scripts/, logs/ ...)
export CMDNA_ROOT="/home/dfrybru1/data_taldere1/cmDNA"

# Raw paired FASTQs named as in config/samples.tsv (*_1.fastq.gz / *_3.fastq.gz)
export RAW_FASTQ_DIR="/home/dfrybru1/vast-taldere1/blood_microbiome_usc/sra_submission/"

# Large pipeline outputs (trimmed reads, host-removed reads, Kraken2 output). Needs ~1-2 TB.
export OUT_ROOT="/home/dfrybru1/data_taldere1/cmDNA/data"

# Shared reference databases: the Kraken2 DB goes in ${DB_ROOT}/k2_standard_20251015 (~95 GB)
export DB_ROOT="/home/dfrybru1/scr4_taldere1/databases/"

# Hostile's bowtie2 index cache (human-t2t-hla is downloaded here on first use, ~4 GB)
export HOSTILE_CACHE_DIR="/home/dfrybru1/scr4_taldere1/databases/hostile_2.0.0_index/"

# SLURM job logs and provenance records (default: logs/ in this repo)
export LOG_ROOT="${CMDNA_ROOT}/logs"

# Figures (default: figures/ in this repo)
export FIGURE_DIR="${CMDNA_ROOT}/figures"

# -----------------------------------------------------------------------------
# SLURM
# -----------------------------------------------------------------------------
export SLURM_PARTITION="shared"
export SLURM_ACCOUNT=""              # leave empty if your cluster doesn't need -A
