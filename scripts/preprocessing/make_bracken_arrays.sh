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
#   sbatch make_bracken_arrays.sh --randomdb     # unshuffled reads vs the random-DNA database (step 9)
#   sbatch make_bracken_arrays.sh --synthetic    # the synthetic reads (step 8, GC SYNTH_GC); also writes
#                                                # SYNTH_STATS (per-cancer comparison with TCGA, Fig 7)
#   bash   make_bracken_arrays.sh ...            # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (BRACKEN_*). Same call as the UNCC pipeline, without -t:
#   bracken -d <DB> -i <report> -o <out> -r 100 -l G
#   (Bracken 2.9's default threshold is 0, as UNCC's logs show: est_abundance.py ... -l G -t 0)
#           unshuffled                                --shuffled
# Inputs:   KRAKEN2_DIR/<sample>.report.txt         KRAKEN2_SHUF_DIR/<sample>.report.txt
# Outputs:  BRACKEN_DIR/<level>/<sample>.bracken    BRACKEN_SHUF_DIR/<level>/<sample>.bracken
#           BRACKEN_DIR/<level>_bracken_combined.tsv  BRACKEN_SHUF_DIR/<level>_bracken_combined.tsv
# Logs:     LOG_BRACKEN/                            LOG_BRACKEN_SHUF/
# =============================================================================
# --shuffled: the step 5 shuffled reads; --gcpower: the step 7 GC noise-floor shuffles;
# --synthetic: the step 8 synthetic reads; --randomdb: step 9, unshuffled reads vs the random-DNA database
SET=unshuffled
case "$1" in
	--shuffled) SET=shuffled; shift ;;
	--gcpower)  SET=gcpower;  shift ;;
	--synthetic) SET=synthetic; shift ;;
	--randomdb)  SET=randomdb;  shift ;;
	--*) echo "Error: unknown option $1 (use --shuffled, --gcpower, --synthetic or --randomdb)"; exit 1 ;;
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
echo "	Levels / read length: $BRACKEN_LEVELS / $BRACKEN_READ_LEN  (threshold: Bracken default, 0 for bracken 2.9)"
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
		[ "$L" = G ] && GJOB="$CJOB"
	done
	# step 7: one long table of every (sample, seed, genus) count, for the GC noise-floor figures
	# (read from the genus combined table, so it runs after the combine job)
	if [ "$CMDNA_SET" = "gcpower" ]; then
		[ -n "$GJOB" ] || { echo "Error: BRACKEN_LEVELS has no G, so there is no genus combined table for the long table"; exit 1; }
		LJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$GJOB" \
			--job-name="cmdna_gc_shuffle_table" --cpus-per-task=1 --mem=8G --time=30:00 \
			--output="${LOG_B}/gc_shuffle_table_%j.out" \
			--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$ANALYSIS_ENV' && \
python '$(pwd)/build_gc_shuffle_table.py' --sheet '$SAMPLE_SHEET' --combined '${BRACKEN_OUT_DIR}/G_bracken_combined.tsv' \
--n-seeds '$GCPOWER_N_SEEDS' --out '$GCPOWER_LONG_TABLE'") || exit 1
		echo "Submitted long-table job $LJOB (runs after combine job $GJOB succeeds) -> $GCPOWER_LONG_TABLE"
	fi
	# step 8: synthetic profile vs pooled TCGA genus counts, per cancer type (Fig 7)
	if [ "$CMDNA_SET" = "synthetic" ]; then
		# UNCC's Bracken file is only comparable when the reads are UNCC's (GC 0.458, scale 10.7)
		COMPARE=""
		[ "$SYNTH_GC" = "0.458" ] && [ "$SYNTH_LENGTH_SCALE" = "10.7" ] && \
			COMPARE=" --compare-bracken '${CMDNA_ROOT}/scripts/tests/data/uncc_synthetic/random_gc0458.genus.bracken'"
		SJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$JOB" \
			--job-name="cmdna_synthetic_vs_tcga" --cpus-per-task=1 --mem=8G --time=30:00 \
			--output="${LOG_B}/synthetic_vs_tcga_%j.out" \
			--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$ANALYSIS_ENV' && \
python '$(pwd)/synthetic_vs_tcga.py' --bracken '${BRACKEN_OUT_DIR}/G/${SYNTH_NAME}.bracken' \
--tcga-counts '$TCGA_COUNTS' --tcga-metadata '$TCGA_METADATA' --out-dir '$(dirname "$SYNTH_STATS")'$COMPARE") || exit 1
		echo "Submitted TCGA comparison job $SJOB (runs after $JOB succeeds) -> $SYNTH_STATS"
	fi
fi
echo "Beam me up, Scotty!"
