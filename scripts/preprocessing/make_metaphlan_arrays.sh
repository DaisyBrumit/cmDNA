#!/bin/bash
#SBATCH --job-name=make_metaphlan
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_metaphlan_%j.out
# =============================================================================
# Step 10: MetaPhlAn marker-gene profiles of the host-removed reads (manuscript Table 3).
# Submits one array task per sample, then one job that merges the profiles. Can start as
# soon as step 2 has finished. If the MetaPhlAn database isn't installed yet, one install job
# downloads it first (~20 GB) and the array waits for it.
#
#   sbatch make_metaphlan_arrays.sh        # all samples (log: LOG_METAPHLAN/make_metaphlan_<jobid>.out)
#   sbatch make_metaphlan_arrays.sh 3,7    # only rows 3 and 7 (0-based); the merge step is skipped
#   bash   make_metaphlan_arrays.sh ...    # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (METAPHLAN_*); flags as UNCC's profiles:
#   metaphlan R1,R2 --input_type fastq --db_dir DB --index mpa_vJun23_CHOCOPhlAnSGB_202307
#             --offline --nproc 12 --mapout <sample>.bowtie2.bz2 -o <sample>_profile.txt
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz
# Outputs:  METAPHLAN_DIR/<sample>_profile.txt, <sample>.bowtie2.bz2, then
#           METAPHLAN_DIR/metaphlan_merged.tsv (merge_metaphlan_tables.py)
# Logs:     LOG_METAPHLAN/
# =============================================================================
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
cmdna_make_log "$LOG_METAPHLAN" make_metaphlan

echo "Step 10, marker-gene profiles: MetaPhlAn $METAPHLAN_VERSION ($METAPHLAN_ENV), index $METAPHLAN_INDEX"
echo "	Database: $METAPHLAN_DB_DIR"
echo "	Inputs: $HOSTILE_DIR"
echo "	Outputs: $METAPHLAN_DIR"
echo "	Logs: $LOG_METAPHLAN"

cmdna_conda || exit 1
cmdna_require_pkg "$METAPHLAN_ENV" metaphlan "$METAPHLAN_VERSION" || exit 1

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for m in 1 2; do
		f="${HOSTILE_DIR}/${sample}.clean_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing host-removed file(s) missing (has step 2 finished?); nothing submitted"; exit 1; }

mkdir -p "$METAPHLAN_DIR" "$LOG_METAPHLAN" "$METAPHLAN_DB_DIR"
cmdna_snapshot "$LOG_METAPHLAN" metaphlan
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

DEP=()
if [ ! -s "${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.pkl" ]; then
	FJOB=$(sbatch --parsable "${COMMON[@]}" --job-name=cmdna_metaphlan_install \
		--cpus-per-task=4 --mem=16G --time=12:00:00 \
		--output="${LOG_METAPHLAN}/metaphlan_db_install_%j.out" \
		--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$METAPHLAN_ENV' && \
metaphlan --install --index '$METAPHLAN_INDEX' --db_dir '$METAPHLAN_DB_DIR' --nproc 4 && \
test -s '${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.pkl' && ls -la '$METAPHLAN_DB_DIR' && \
md5sum '${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}'.* > '${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.md5' && \
cat '${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.md5'") || exit 1
	echo "Database not installed: submitted install job $FJOB"
	DEP=(--dependency=afterok:"$FJOB")
fi

JOB=$(sbatch --parsable "${COMMON[@]}" "${DEP[@]}" --array="$ARRAY" --job-name=cmdna_metaphlan \
	--cpus-per-task="$METAPHLAN_THREADS" --mem=48G --time=24:00:00 \
	--output="${LOG_METAPHLAN}/metaphlan_%A_%a.out" run_metaphlan.sh) || exit 1
echo "Submitted MetaPhlAn array job $JOB (tasks $ARRAY)${DEP:+, after the database install}"

if [ -n "$1" ]; then
	echo "Subset run: merge step skipped (rerun with no argument to rebuild the merged table)"
else
	MJOB=$(sbatch --parsable "${COMMON[@]}" --dependency=afterok:"$JOB" \
		--job-name=cmdna_metaphlan_merge --cpus-per-task=1 --mem=4G --time=30:00 \
		--output="${LOG_METAPHLAN}/metaphlan_merge_%j.out" \
		--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$METAPHLAN_ENV' && \
merge_metaphlan_tables.py '${METAPHLAN_DIR}'/*_profile.txt > '${METAPHLAN_DIR}/metaphlan_merged.tsv' && \
echo \"Merged \$(ls '${METAPHLAN_DIR}'/*_profile.txt | wc -l) profiles into ${METAPHLAN_DIR}/metaphlan_merged.tsv\"") || exit 1
	echo "Submitted merge job $MJOB (runs after $JOB succeeds) -> ${METAPHLAN_DIR}/metaphlan_merged.tsv"
fi
echo "Beam me up, Scotty!"
