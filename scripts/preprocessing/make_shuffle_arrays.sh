#!/bin/bash
#SBATCH --job-name=make_shuffle
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_shuffle_%j.out
# =============================================================================
# Step 5: shuffled-read control. Shuffles the bases within every host-removed read
# (scripts/preprocessing/shuffle_reads.py), one array task per sample. Then classify the
# shuffled reads with exactly the same Kraken2 and Bracken settings as the real reads:
#
#   sbatch make_shuffle_arrays.sh               # all samples (log: LOG_SHUFFLE/make_shuffle_<jobid>.out)
#   sbatch make_shuffle_arrays.sh 3,7           # only rows 3 and 7 (0-based)
#   bash   make_shuffle_arrays.sh ...           # same, run directly on the login node
#   then:  sbatch make_kraken_arrays.sh --shuffled
#   then:  sbatch make_bracken_arrays.sh --shuffled
#
# Settings: config/pipeline.conf.sh (SHUFFLE_KMER, SHUFFLE_SEED_R1/R2; python from ANALYSIS_ENV)
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz
# Outputs:  SHUFFLE_READS_DIR/<sample>.shuffled_{1,2}.fastq.gz
# Logs:     LOG_SHUFFLE/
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
cmdna_use_set unshuffled
cmdna_make_log "$LOG_SHUFFLE" make_shuffle

echo "Step 5, shuffled-read control: shuffle_reads.py, ${SHUFFLE_KMER}-base blocks, seeds R1=${SHUFFLE_SEED_R1} R2=${SHUFFLE_SEED_R2}"
echo "	Inputs: $HOSTILE_DIR"
echo "	Outputs: $SHUFFLE_READS_DIR"
echo "	Logs: $LOG_SHUFFLE"

[ -s "${HERE}/shuffle_reads.py" ] || { echo "Error: ${HERE}/shuffle_reads.py not found"; exit 1; }
cmdna_conda || exit 1
cmdna_activate "$ANALYSIS_ENV" || exit 1
echo "	$ANALYSIS_ENV: $(python --version 2>&1)"
conda deactivate

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for m in 1 2; do
		f="${HOSTILE_DIR}/${sample}.clean_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing host-removed file(s) missing (has step 2 finished?); nothing submitted"; exit 1; }

mkdir -p "$SHUFFLE_READS_DIR" "$LOG_SHUFFLE"
cmdna_snapshot "$LOG_SHUFFLE" shuffle
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

# 2 CPUs: R1 and R2 are shuffled at the same time
JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name=cmdna_shuffle \
	--cpus-per-task=2 --mem=4G --time=12:00:00 \
	--output="${LOG_SHUFFLE}/shuffle_%A_%a.out" run_shuffle.sh) || exit 1
echo "Submitted shuffle array job $JOB (tasks $ARRAY)"
echo "Next, once it finishes:  sbatch make_kraken_arrays.sh --shuffled"
echo "Beam me up, Scotty!"
