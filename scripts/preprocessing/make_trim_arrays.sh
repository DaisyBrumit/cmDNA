#!/bin/bash
#SBATCH --job-name=make_trim
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_trim_%j.out
# =============================================================================
# Step 1: adapter and quality trimming (Trimmomatic). Submits one array task per sample.
#
#   sbatch make_trim_arrays.sh        # all samples (log: LOG_TRIM/make_trim_<jobid>.out)
#   sbatch make_trim_arrays.sh 3,7    # only rows 3 and 7 (0-based), e.g. to rerun failures
#   bash   make_trim_arrays.sh        # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (TRIM_*)     Inputs:  RAW_FASTQ_DIR/<r1>, <r2>
# Outputs:  TRIM_DIR/<sample>.trimmed_{1P,2P,1U,2U}.fastq.gz     Logs: LOG_TRIM/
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
cmdna_make_log "$LOG_TRIM" make_trim

echo "Step 1, trimming: Trimmomatic $TRIMMOMATIC_VERSION ($TRIMMOMATIC_ENV)"
echo "	Steps: $TRIM_STEPS"
echo "	Inputs: $RAW_FASTQ_DIR"
echo "	Outputs: $TRIM_DIR"
echo "	Logs: $LOG_TRIM"

cmdna_conda || exit 1
cmdna_require_pkg "$TRIMMOMATIC_ENV" trimmomatic "$TRIMMOMATIC_VERSION" || exit 1
[ -s "$TRIM_ADAPTERS" ] || { echo "Error: adapter file $TRIM_ADAPTERS not found"; exit 1; }
[[ "$TRIM_STEPS" == ILLUMINACLIP:* ]] || { echo "Error: TRIM_STEPS must start with ILLUMINACLIP (adapters are always clipped)"; exit 1; }

# every raw FASTQ must be present before anything is submitted
missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for f in "$r1" "$r2"; do
		[ -s "${RAW_FASTQ_DIR}/$f" ] || { echo "	Missing: ${RAW_FASTQ_DIR}/$f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing raw FASTQ(s) missing; nothing submitted"; exit 1; }

mkdir -p "$TRIM_DIR" "$LOG_TRIM"
cmdna_snapshot "$LOG_TRIM" trim
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name=cmdna_trim \
	--cpus-per-task="$TRIM_THREADS" --mem=16G --time=24:00:00 \
	--output="${LOG_TRIM}/trim_%A_%a.out" run_trim.sh) || exit 1
echo "Submitted trimming array job $JOB (tasks $ARRAY)"
echo "Beam me up, Scotty!"
