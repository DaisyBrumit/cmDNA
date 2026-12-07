#!/bin/bash
#SBATCH --job-name=make_shuffle
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_shuffle_%j.out
# =============================================================================
# Shuffled-read controls (scripts/preprocessing/shuffle_reads.py), one array task per
# shuffled sample. Both start from the host-removed reads (step 2).
#
# Step 5, shuffled control: every sample shuffled once (seeds SHUFFLE_SEED_R1/R2)
#   sbatch make_shuffle_arrays.sh               # all samples (log: LOG_SHUFFLE/make_shuffle_<jobid>.out)
#   sbatch make_shuffle_arrays.sh 3,7           # only rows 3 and 7 (0-based)
#   then:  sbatch make_kraken_arrays.sh --shuffled  ->  sbatch make_bracken_arrays.sh --shuffled
#
# Step 7, GC noise floor: GCPOWER_SAMPLES each shuffled with seeds 1..GCPOWER_N_SEEDS
# (R1 = seed, R2 = seed + GCPOWER_R2_SEED_OFFSET), rows named <sample>_seedNN
#   sbatch make_shuffle_arrays.sh --gcpower     # writes GCPOWER_SHEET, then submits
#   then:  sbatch make_kraken_arrays.sh --gcpower   ->  sbatch make_bracken_arrays.sh --gcpower
#
#   bash   make_shuffle_arrays.sh ...           # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (SHUFFLE_*, GCPOWER_*; python from ANALYSIS_ENV)
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz
# Outputs:  step 5: SHUFFLE_READS_DIR/<sample>.shuffled_{1,2}.fastq.gz
#           step 7: GCPOWER_READS_DIR/<sample>_seedNN.shuffled_{1,2}.fastq.gz
# Logs:     LOG_SHUFFLE/ (step 5), LOG_GCPOWER/ (step 7)
# =============================================================================
SET=shuffled
case "$1" in
	--gcpower)  SET=gcpower; shift ;;
	--shuffled) shift ;;
	--*) echo "Error: unknown option $1 (use --gcpower, or nothing for step 5)"; exit 1 ;;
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
if [ "$SET" = "gcpower" ]; then LOGDIR="$LOG_GCPOWER"; NAME=make_shuffle_gc; else LOGDIR="$LOG_SHUFFLE"; NAME=make_shuffle; fi
cmdna_make_log "$LOGDIR" "$NAME"

if [ "$SET" = "gcpower" ]; then
	echo "Step 7, GC noise-floor shuffles: ${GCPOWER_SAMPLES} x ${GCPOWER_N_SEEDS} seeds (R1 = seed, R2 = seed + ${GCPOWER_R2_SEED_OFFSET}), ${SHUFFLE_KMER}-base blocks"
else
	echo "Step 5, shuffled-read control: shuffle_reads.py, ${SHUFFLE_KMER}-base blocks, seeds R1=${SHUFFLE_SEED_R1} R2=${SHUFFLE_SEED_R2}"
fi
echo "	Inputs: $HOSTILE_DIR"
echo "	Outputs: $CLASSIFY_IN_DIR"
echo "	Logs: $LOGDIR"

[ -s "${HERE}/shuffle_reads.py" ] || { echo "Error: ${HERE}/shuffle_reads.py not found"; exit 1; }
cmdna_conda || exit 1
cmdna_activate "$ANALYSIS_ENV" || exit 1
echo "	$ANALYSIS_ENV: $(python --version 2>&1)"
conda deactivate

# source samples whose host-removed reads are needed
if [ "$SET" = "gcpower" ]; then
	SOURCES=($GCPOWER_SAMPLES)
	for s in "${SOURCES[@]}"; do
		awk -F'\t' -v s="$s" 'NR>1 && $1==s{f=1} END{exit !f}' "$CMDNA_MAIN_SHEET" \
			|| { echo "Error: GCPOWER_SAMPLES entry '$s' is not in $CMDNA_MAIN_SHEET"; exit 1; }
	done
else
	mapfile -t SOURCES < <(awk -F'\t' 'NR>1{print $1}' "$CMDNA_MAIN_SHEET")
fi
missing=0
for s in "${SOURCES[@]}"; do
	for m in 1 2; do
		f="${HOSTILE_DIR}/${s}.clean_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done
[ "$missing" -eq 0 ] || { echo "Error: $missing host-removed file(s) missing (has step 2 finished?); nothing submitted"; exit 1; }

mkdir -p "$CLASSIFY_IN_DIR" "$LOGDIR"

# step 7: sample sheet of replicates; columns reuse the sheet layout as
#   sample=<source>_seedNN   r1=<source sample>   r2=<seed>
if [ "$SET" = "gcpower" ]; then
	mkdir -p "$(dirname "$GCPOWER_SHEET")"
	{
		printf "sample\tsource\tseed\n"
		for s in "${SOURCES[@]}"; do
			for ((k = 1; k <= GCPOWER_N_SEEDS; k++)); do
				printf "%s_seed%02d\t%s\t%d\n" "$s" "$k" "$s" "$k"
			done
		done
	} > "$GCPOWER_SHEET"
	echo "	Replicate sheet: $GCPOWER_SHEET ($(cmdna_n_samples) rows)"
fi

cmdna_snapshot "$LOGDIR" "shuffle${SET_SUFFIX}"
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

# 2 CPUs: R1 and R2 are shuffled at the same time
JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name="cmdna_shuffle${SET_SUFFIX}" \
	--cpus-per-task=2 --mem=4G --time=12:00:00 \
	--output="${LOGDIR}/shuffle_%A_%a.out" run_shuffle.sh) || exit 1
echo "Submitted shuffle array job $JOB ($SET, tasks $ARRAY)"
if [ "$SET" = "gcpower" ]; then
	echo "Next, once it finishes:  sbatch make_kraken_arrays.sh --gcpower"
else
	echo "Next, once it finishes:  sbatch make_kraken_arrays.sh --shuffled"
fi
echo "Beam me up, Scotty!"
