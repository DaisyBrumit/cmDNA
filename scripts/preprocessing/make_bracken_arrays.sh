#!/bin/bash
#SBATCH --job-name=make_bracken
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_bracken_%j.out
# =============================================================================
# Step 4: abundance re-estimation (Bracken). Submits one array task per sample, then one
# job per taxonomic level that combines the per-sample files once every task succeeds.
#
#   sbatch make_bracken_arrays.sh                # all samples (log: LOG_BRACKEN/make_bracken_<jobid>.out)
#   sbatch make_bracken_arrays.sh 3,7            # only rows 3 and 7 (0-based); the combine step is skipped
#   sbatch make_bracken_arrays.sh --shuffled     # the shuffled reads (step 5), same settings
#   sbatch make_bracken_arrays.sh --gcpower      # the GC noise-floor shuffles (step 7); also
#                                                # writes GCPOWER_LONG_TABLE (sample seed genus count)
#   bash   make_bracken_arrays.sh ...            # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (BRACKEN_*). Same call as the UNCC pipeline:
#   bracken -d <DB> -i <report> -o <out> -r 100 -l G -t 0
#   (their log: est_abundance.py -k database100mers.kmer_distrib -l G -t 0)
#           unshuffled                                --shuffled
# Inputs:   KRAKEN2_DIR/<sample>.report.txt         KRAKEN2_SHUF_DIR/<sample>.report.txt
# Outputs:  BRACKEN_DIR/<level>/<sample>.bracken    BRACKEN_SHUF_DIR/<level>/<sample>.bracken
#           BRACKEN_DIR/<level>_bracken_combined.tsv  BRACKEN_SHUF_DIR/<level>_bracken_combined.tsv
# Logs:     LOG_BRACKEN/                            LOG_BRACKEN_SHUF/
# =============================================================================
# --shuffled: the step 5 shuffled reads; --gcpower: the step 7 GC noise-floor shuffles
SET=unshuffled
case "$1" in
	--shuffled) SET=shuffled; shift ;;
	--gcpower)  SET=gcpower;  shift ;;
	--*) echo "Error: unknown option $1 (use --shuffled or --gcpower)"; exit 1 ;;
esac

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
cmdna_use_set "$SET"
cmdna_make_log "$LOG_B" "make_bracken${SET_SUFFIX}"

KMER_DISTRIB="${KRAKEN2_DB}/database${BRACKEN_READ_LEN}mers.kmer_distrib"
echo "Step 4, abundance ($CMDNA_SET reads): Bracken $BRACKEN_VERSION ($BRACKEN_ENV)"
echo "	Database: $KMER_DISTRIB"
echo "	Levels / read length / threshold: $BRACKEN_LEVELS / $BRACKEN_READ_LEN / $BRACKEN_THRESHOLD"
echo "	Inputs: $KRAKEN2_OUT_DIR"
echo "	Outputs: $BRACKEN_OUT_DIR"
echo "	Logs: $LOG_B"

cmdna_conda || exit 1
cmdna_require_pkg "$BRACKEN_ENV" bracken "$BRACKEN_VERSION" || exit 1
[ -s "$KMER_DISTRIB" ] || { echo "Error: $KMER_DISTRIB not found"; exit 1; }

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	f="${KRAKEN2_OUT_DIR}/${sample}.report.txt"
	[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing Kraken2 report(s) missing (has step 3 finished?); nothing submitted"; exit 1; }

mkdir -p "$BRACKEN_OUT_DIR" "$LOG_B"
cmdna_snapshot "$LOG_B" "bracken${SET_SUFFIX}"
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name="cmdna_bracken${SET_SUFFIX}" \
	--cpus-per-task=1 --mem=4G --time=1:00:00 \
	--output="${LOG_B}/bracken_%A_%a.out" run_bracken.sh) || exit 1
echo "Submitted Bracken array job $JOB ($CMDNA_SET reads, tasks $ARRAY)"

# combine per-sample files into one table per level (only for a full run)
if [ -n "$1" ]; then
	echo "Subset run: combine step skipped (rerun with no argument, or combine by hand)"
else
	for L in $BRACKEN_LEVELS; do
		out="${BRACKEN_OUT_DIR}/${L}_bracken_combined.tsv"
		CJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$JOB" \
			--job-name="cmdna_bracken_combine_${L}${SET_SUFFIX}" --cpus-per-task=1 --mem=4G --time=30:00 \
			--output="${LOG_B}/bracken_combine_${L}_%j.out" \
			--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$BRACKEN_ENV' && \
combine_bracken_outputs.py --files '${BRACKEN_OUT_DIR}/${L}'/*.bracken -o '$out' && \
echo \"Combined \$(ls '${BRACKEN_OUT_DIR}/${L}'/*.bracken | wc -l) samples into $out\"") || exit 1
		echo "Submitted combine job $CJOB for level $L (runs after $JOB succeeds) -> $out"
	done
	# step 7: one long table of every (sample, seed, genus) count, for the GC noise-floor figures
	if [ "$CMDNA_SET" = "gcpower" ]; then
		LJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$JOB" \
			--job-name="cmdna_gc_shuffle_table" --cpus-per-task=1 --mem=8G --time=30:00 \
			--output="${LOG_B}/gc_shuffle_table_%j.out" \
			--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$ANALYSIS_ENV' && \
python '$(pwd)/build_gc_shuffle_table.py' --sheet '$SAMPLE_SHEET' --bracken-dir '${BRACKEN_OUT_DIR}/G' \
--n-seeds '$GCPOWER_N_SEEDS' --out '$GCPOWER_LONG_TABLE'") || exit 1
		echo "Submitted long-table job $LJOB (runs after $JOB succeeds) -> $GCPOWER_LONG_TABLE"
	fi
fi
echo "Beam me up, Scotty!"
