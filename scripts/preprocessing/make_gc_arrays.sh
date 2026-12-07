#!/bin/bash
#SBATCH --job-name=make_gc
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_gc_%j.out
# =============================================================================
# Step 6: per-sample GC content of the host-removed reads (scripts/preprocessing/gc_content.py),
# one array task per sample, then one job that combines them into GC_TABLE.
# Can start as soon as step 2 has finished.
#
#   sbatch make_gc_arrays.sh            # all samples (log: LOG_GC/make_gc_<jobid>.out)
#   sbatch make_gc_arrays.sh 3,7        # only rows 3 and 7 (0-based); the combine step is skipped
#   bash   make_gc_arrays.sh ...        # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (GC_TABLE; python from ANALYSIS_ENV)
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz
# Outputs:  TABLE_DIR/gc/<sample>.gc.tsv, then GC_TABLE (sample  mean_gc  n_reads  n_acgt_bases)
# Logs:     LOG_GC/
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
cmdna_make_log "$LOG_GC" make_gc

GC_ROWS="${TABLE_DIR}/gc"
echo "Step 6, per-sample GC content: gc_content.py on host-removed reads (both mates)"
echo "	Inputs: $HOSTILE_DIR"
echo "	Outputs: $GC_ROWS/<sample>.gc.tsv -> $GC_TABLE"
echo "	Logs: $LOG_GC"

[ -s "${HERE}/gc_content.py" ] || { echo "Error: ${HERE}/gc_content.py not found"; exit 1; }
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

mkdir -p "$GC_ROWS" "$LOG_GC"
cmdna_snapshot "$LOG_GC" gc
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name=cmdna_gc \
	--cpus-per-task=1 --mem=2G --time=6:00:00 \
	--output="${LOG_GC}/gc_%A_%a.out" run_gc.sh) || exit 1
echo "Submitted GC array job $JOB (tasks $ARRAY)"

if [ -n "$1" ]; then
	echo "Subset run: combine step skipped (rerun with no argument to rebuild $GC_TABLE)"
else
	rows=$(awk -F'\t' -v d="$GC_ROWS" 'NR>1{printf "%s/%s.gc.tsv ", d, $1}' "$SAMPLE_SHEET")
	CJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$JOB" \
		--job-name=cmdna_gc_combine --cpus-per-task=1 --mem=2G --time=15:00 \
		--output="${LOG_GC}/gc_combine_%j.out" \
		--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$ANALYSIS_ENV' && \
python '$(pwd)/gc_content.py' combine '$GC_TABLE' $rows") || exit 1
	echo "Submitted combine job $CJOB (runs after $JOB succeeds) -> $GC_TABLE"
fi
echo "Beam me up, Scotty!"
