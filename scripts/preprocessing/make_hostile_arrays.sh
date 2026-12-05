#!/bin/bash
#SBATCH --job-name=make_hostile
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_hostile_%j.out
# =============================================================================
# Step 2: host read removal (Hostile). Submits one array task per sample.
#
#   sbatch make_hostile_arrays.sh        # all samples (log: LOG_HOSTILE/make_hostile_<jobid>.out)
#   sbatch make_hostile_arrays.sh 3,7    # only rows 3 and 7 (0-based)
#   bash   make_hostile_arrays.sh        # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (HOSTILE_*)
# Inputs:   TRIM_DIR/<sample>.trimmed_{1P,2P}.fastq.gz
# Outputs:  HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz and <sample>.hostile.json
# Logs:     LOG_HOSTILE/
#
# If the index isn't in HOSTILE_CACHE_DIR yet, one fetch job downloads it first and the
# array waits for it. Otherwise 40 tasks would race to download the same files.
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
cmdna_make_log "$LOG_HOSTILE" make_hostile

echo "Step 2, host removal: Hostile $HOSTILE_VERSION ($HOSTILE_ENV), index $HOSTILE_INDEX_NAME, aligner $HOSTILE_ALIGNER"
echo "	Inputs: $TRIM_DIR"
echo "	Outputs: $HOSTILE_DIR"
echo "	Index cache: $HOSTILE_CACHE_DIR"
echo "	Logs: $LOG_HOSTILE"

cmdna_conda || exit 1
cmdna_require_pkg "$HOSTILE_ENV" hostile "$HOSTILE_VERSION" || exit 1
cmdna_require_pkg "$HOSTILE_ENV" bowtie2 "$HOSTILE_BOWTIE2_VERSION" || exit 1

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for m in 1P 2P; do
		f="${TRIM_DIR}/${sample}.trimmed_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing trimmed file(s) missing (has step 1 finished?); nothing submitted"; exit 1; }

mkdir -p "$HOSTILE_DIR" "$LOG_HOSTILE" "$HOSTILE_CACHE_DIR"
cmdna_snapshot "$LOG_HOSTILE" hostile
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

DEP=()
nbt=$(( $(ls "${HOSTILE_CACHE_DIR%/}/${HOSTILE_INDEX_NAME}".*.bt2 2>/dev/null | wc -l) ))
if [ "$nbt" -lt 6 ]; then
	FJOB=$(sbatch --parsable "${COMMON[@]}" --job-name=cmdna_hostile_fetch \
		--cpus-per-task=1 --mem=4G --time=4:00:00 \
		--output="${LOG_HOSTILE}/hostile_index_fetch_%j.out" \
		--wrap="source '$(pwd)/lib.sh' && cmdna_conda && cmdna_activate '$HOSTILE_ENV' && \
hostile index fetch --name '$HOSTILE_INDEX_NAME' --bowtie2 && \
n=\$(ls '${HOSTILE_CACHE_DIR%/}/${HOSTILE_INDEX_NAME}'.*.bt2 | wc -l) && echo \"\$n .bt2 files\" && [ \$n -ge 6 ] && \
md5sum '${HOSTILE_CACHE_DIR%/}/${HOSTILE_INDEX_NAME}'.*.bt2") || exit 1
	echo "Index not cached ($nbt/6 files): submitted fetch job $FJOB"
	DEP=(--dependency=afterok:"$FJOB")
fi

JOB=$(sbatch --parsable "${COMMON[@]}" "${DEP[@]}" --array="$ARRAY" --job-name=cmdna_hostile \
	--cpus-per-task="$HOSTILE_THREADS" --mem=24G --time=12:00:00 \
	--output="${LOG_HOSTILE}/hostile_%A_%a.out" run_hostile.sh) || exit 1
echo "Submitted Hostile array job $JOB (tasks $ARRAY)${DEP:+, after the index fetch}"
echo "Beam me up, Scotty!"
