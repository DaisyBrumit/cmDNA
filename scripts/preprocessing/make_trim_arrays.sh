#!/bin/bash
#SBATCH --partition=shared
#SBATCH --time=30:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --job-name=make_trim
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/trim/make_trim_arrays_%j.out

# Builds the list of paired raw fastq files to trim (only those named in
# samples.txt) and submits run_trim.sh as an array job, one task per pair.
# Usage: bash make_trim_arrays.sh   (or sbatch make_trim_arrays.sh)

REFRESH_DIR="/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh"
INPUT_DIR="/home/dfrybru1/vast-taldere1/blood_microbiome_usc/sra_submission"
SAMPLES="${REFRESH_DIR}/samples.txt"
OUTPUT_DIR="${REFRESH_DIR}/trimmed_samples"
LOG_DIR="${REFRESH_DIR}/logs/trim"
PAIR_LIST="${OUTPUT_DIR}/trim_pairs.txt"

cd "${REFRESH_DIR}/scripts" || exit 1

# create output dirs if they don't exist
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

echo "Running Trimmomatic with the following:"
echo "	Inputs: $INPUT_DIR"
echo "	Sample list: $SAMPLES"
echo "	Outputs: $OUTPUT_DIR"
echo "	Logs: $LOG_DIR"

if [ ! -f "$SAMPLES" ]; then
	echo "Error: sample list $SAMPLES not found"
	exit 1
fi

# build list of R1 files (one per pair) from samples.txt, checking both mates exist
> "$PAIR_LIST"
missing=0
while IFS= read -r f || [ -n "$f" ]; do
	f="${f%$'\r'}"                       # tolerate Windows line endings
	[[ "$f" == *_1.fastq.gz ]] || continue
	base="${f%_1.fastq.gz}"
	fq_1="${INPUT_DIR}/${f}"
	fq_2="${INPUT_DIR}/${base}_3.fastq.gz"
	if [ ! -f "$fq_1" ] || [ ! -f "$fq_2" ]; then
		echo "	Missing: $fq_1 and/or $fq_2"
		missing=$((missing+1))
		continue
	fi
	echo "$fq_1" >> "$PAIR_LIST"
done < "$SAMPLES"

if [ "$missing" -gt 0 ]; then
	echo "Error: $missing pair(s) from samples.txt not found in $INPUT_DIR; nothing submitted"
	exit 1
fi

# count number of pairs for array use
N=$(wc -l < "$PAIR_LIST")
if [ "$N" -eq 0 ]; then
	echo "Error: no *_1.fastq.gz files from $SAMPLES"
	exit 1
fi

# run trim script
sbatch --array=0-$(($N-1)) --output="${LOG_DIR}/trim_%A_%a.out" run_trim.sh "$PAIR_LIST" "$OUTPUT_DIR" "$LOG_DIR"

echo "Number of array tasks: ${N}"
echo "Beam me up, Scotty!"
