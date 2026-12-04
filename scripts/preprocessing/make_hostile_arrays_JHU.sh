#!/bin/bash
#SBATCH --partition=shared
#SBATCH --time=30:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --job-name=make_hostile_jhu
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/hostile/JHU/make_hostile_arrays_JHU_%j.out

# Builds the list of trimmed read pairs and submits run_hostile_JHU.sh as an array job
# (one task per pair) using the original JHU Hostile environment ("hostile", Hostile 2.0.0),
# with the same hostile command as the original run_hostile.sh.
#
# Usage: bash make_hostile_arrays_JHU.sh [INPUT_DIR]
#   INPUT_DIR defaults to refresh/trimmed_samples (JHU trimming, with ILLUMINACLIP).
#   Pass a different trimmed folder (e.g. one made without ILLUMINACLIP) to run that set instead.

REFRESH_DIR="/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh"
INPUT_DIR="${1:-${REFRESH_DIR}/trimmed_samples}"
OUTPUT_DIR="${REFRESH_DIR}/hostile/JHU"
LOG_DIR="${REFRESH_DIR}/logs/hostile/JHU"
SAMPLES="${REFRESH_DIR}/samples.txt"
PAIR_LIST="${OUTPUT_DIR}/hostile_pairs.txt"
HOSTILE_ENV="hostile"
INDEX="human-t2t-hla"

cd "${REFRESH_DIR}/scripts" || exit 1
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

echo "Running Hostile (original JHU env '${HOSTILE_ENV}') with the following:"
echo "	Inputs: $INPUT_DIR"
echo "	Sample list: $SAMPLES"
echo "	Outputs: $OUTPUT_DIR"
echo "	Logs: $LOG_DIR"

# Check the original index is still cached, so 40 tasks don't all try to download it at once.
# Hostile 2.0.0 uses $HOSTILE_CACHE_DIR if set, otherwise ~/.local/share/hostile.
CACHE="${HOSTILE_CACHE_DIR:-$HOME/.local/share/hostile}"
n_idx=$(ls "${CACHE}/${INDEX}".*.bt2 2>/dev/null | wc -l)
if [ "$n_idx" -lt 6 ]; then
	echo "Error: Hostile index ${INDEX} not found in ${CACHE} (${n_idx}/6 .bt2 files)"
	echo "	The original run logged 'Found cached standard index human-t2t-hla'; locate that cache"
	echo "	and set HOSTILE_CACHE_DIR, or run 'hostile fetch' once in env ${HOSTILE_ENV} before submitting"
	exit 1
fi
echo "	Index cache: ${CACHE} (${n_idx} .bt2 files)"

# build list of trimmed R1 files for the samples in samples.txt, checking both mates exist
> "$PAIR_LIST"
missing=0
while IFS= read -r f || [ -n "$f" ]; do
	f="${f%$'\r'}"
	[[ "$f" == *_1.fastq.gz ]] || continue
	base="${f%_1.fastq.gz}"
	fq_1="${INPUT_DIR}/${base}.trimmed_1P"
	fq_2="${INPUT_DIR}/${base}.trimmed_2P"
	if [ ! -s "$fq_1" ] || [ ! -s "$fq_2" ]; then
		echo "	Missing: $fq_1 and/or $fq_2"
		missing=$((missing+1))
		continue
	fi
	echo "$fq_1" >> "$PAIR_LIST"
done < "$SAMPLES"

if [ "$missing" -gt 0 ]; then
	echo "Error: $missing trimmed pair(s) not found in $INPUT_DIR; nothing submitted"
	exit 1
fi

N=$(wc -l < "$PAIR_LIST")
if [ "$N" -eq 0 ]; then
	echo "Error: no trimmed pairs found"
	exit 1
fi

# run hostile script
sbatch --array=0-$(($N-1)) --output="${LOG_DIR}/hostile_jhu_%A_%a.out" \
	run_hostile_JHU.sh "$PAIR_LIST" "$OUTPUT_DIR" "$LOG_DIR"

echo "Number of array tasks: ${N}"
echo "Beam me up, Scotty!"
