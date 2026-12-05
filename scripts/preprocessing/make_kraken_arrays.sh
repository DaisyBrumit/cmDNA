#!/bin/bash
#SBATCH --job-name=make_kraken
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_kraken_%j.out
# =============================================================================
# Step 3: taxonomic classification (Kraken2). Submits one array task per sample.
#
#   sbatch make_kraken_arrays.sh        # all samples (log: LOG_KRAKEN2/make_kraken_<jobid>.out)
#   sbatch make_kraken_arrays.sh 3,7    # only rows 3 and 7 (0-based)
#   bash   make_kraken_arrays.sh        # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (KRAKEN2_*)
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz
# Outputs:  KRAKEN2_DIR/<sample>.report.txt and <sample>.output.txt.gz (per-read, gzipped)
# Logs:     LOG_KRAKEN2/
# =============================================================================
# Find this folder. Under sbatch, SLURM runs a copy of this script from its spool
# directory, so take the original path from the job record instead.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -s "$HERE/lib.sh" ] && [ -n "$SLURM_JOB_ID" ]; then
	cmd=$(scontrol show job "$SLURM_JOB_ID" | awk '/Command=/{sub(/.*Command=/,""); print $1; exit}')
	[[ "$cmd" == /* ]] || cmd="${SLURM_SUBMIT_DIR}/${cmd}"
	HERE="$(cd "$(dirname "$cmd")" && pwd)"
	export CMDNA_BATCH=1
fi
source "$HERE/lib.sh" || exit 1
cd "$HERE" || exit 1
cmdna_make_log "$LOG_KRAKEN2" make_kraken

echo "Step 3, classification: Kraken2 $KRAKEN2_VERSION ($KRAKEN2_ENV)"
echo "	Database: $KRAKEN2_DB"
echo "	Flags: $KRAKEN2_FLAGS"
echo "	Inputs: $HOSTILE_DIR"
echo "	Outputs: $KRAKEN2_DIR"
echo "	Logs: $LOG_KRAKEN2"

cmdna_conda || exit 1
cmdna_require_pkg "$KRAKEN2_ENV" kraken2 "$KRAKEN2_VERSION" || exit 1
for f in hash.k2d opts.k2d taxo.k2d; do
	[ -s "${KRAKEN2_DB}/$f" ] || { echo "Error: ${KRAKEN2_DB}/$f not found"; exit 1; }
done
# hash.k2d size identifies the 2025-10-15 Standard build (full md5: config/check_config.sh --md5)
size=$(stat -c %s "${KRAKEN2_DB}/hash.k2d" 2>/dev/null)
[ "$size" = "100957821836" ] || { echo "Error: hash.k2d is $size bytes, expected 100957821836 for $KRAKEN2_DB_NAME"; exit 1; }

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for m in 1 2; do
		f="${HOSTILE_DIR}/${sample}.clean_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing host-removed file(s) missing (has step 2 finished?); nothing submitted"; exit 1; }

mkdir -p "$KRAKEN2_DIR" "$LOG_KRAKEN2"
cmdna_snapshot "$LOG_KRAKEN2" kraken2
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name=cmdna_kraken2 \
	--cpus-per-task="$KRAKEN2_THREADS" --time=24:00:00 \
	--output="${LOG_KRAKEN2}/kraken2_%A_%a.out" run_kraken.sh) || exit 1
echo "Submitted Kraken2 array job $JOB (tasks $ARRAY)"
echo "Beam me up, Scotty!"
