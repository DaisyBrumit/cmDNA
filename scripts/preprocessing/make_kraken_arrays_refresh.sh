#!/bin/bash
#SBATCH --partition=shared
#SBATCH --time=30:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --job-name=make_k_refresh
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/kraken2/make_kraken_arrays_refresh_%j.out

# Runs Kraken2 on one set of refreshed host-removed reads with one Kraken2 setup, so every
# combination can be compared:
#
#   HOST_SET   JHU   = refresh/hostile/JHU   (Hostile 2.0.0, original JHU env)
#              uncc  = refresh/hostile/uncc  (Hostile 1.1.0, UNCC-matched env)
#   KRAKEN     JHU   = original setup: module kraken2/2.1.2 + /data/taldere1/software/kraken_databases
#              UNCC  = conda env kraken2.2.1.3 + k2_standard_20251015 (verified identical to UNCC's)
#
# Usage:  bash make_kraken_arrays_refresh.sh <HOST_SET> <KRAKEN>
# e.g.    bash make_kraken_arrays_refresh.sh JHU JHU     # should reproduce the original kraken2 reports
#         bash make_kraken_arrays_refresh.sh uncc UNCC   # should reproduce UNCC's reports
#
# Outputs: refresh/kraken2/hostile_<HOST_SET>/kraken_<KRAKEN>/
# Logs:    refresh/logs/kraken2/hostile_<HOST_SET>/kraken_<KRAKEN>/

HOST_SET="$1"
KRAKEN="$2"
REFRESH_DIR="/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh"
SAMPLES="${REFRESH_DIR}/samples.txt"

case "$HOST_SET" in
	JHU)  INPUT_DIR="${REFRESH_DIR}/hostile/JHU" ;;
	uncc) INPUT_DIR="${REFRESH_DIR}/hostile/uncc" ;;
	*) echo "Error: HOST_SET must be JHU or uncc (got '$HOST_SET')"
	   echo "Usage: bash make_kraken_arrays_refresh.sh <JHU|uncc> <JHU|UNCC>"; exit 1 ;;
esac
case "$KRAKEN" in
	JHU)  DB="/data/taldere1/software/kraken_databases" ;;
	UNCC) DB="/home/dfrybru1/scr4_taldere1/databases/k2_standard_20251015" ;;
	*) echo "Error: KRAKEN must be JHU or UNCC (got '$KRAKEN')"
	   echo "Usage: bash make_kraken_arrays_refresh.sh <JHU|uncc> <JHU|UNCC>"; exit 1 ;;
esac

OUTPUT_DIR="${REFRESH_DIR}/kraken2/hostile_${HOST_SET}/kraken_${KRAKEN}"
LOG_DIR="${REFRESH_DIR}/logs/kraken2/hostile_${HOST_SET}/kraken_${KRAKEN}"
PAIR_LIST="${OUTPUT_DIR}/kraken_pairs.txt"

cd "${REFRESH_DIR}/scripts" || exit 1
mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

echo "Running Kraken2 with the following:"
echo "	Host-removed set: $HOST_SET ($INPUT_DIR)"
echo "	Kraken2 setup: $KRAKEN (DB $DB)"
echo "	Sample list: $SAMPLES"
echo "	Outputs: $OUTPUT_DIR"
echo "	Logs: $LOG_DIR"

for f in hash.k2d opts.k2d taxo.k2d; do
	[ -s "${DB}/${f}" ] || { echo "Error: ${DB}/${f} not found"; exit 1; }
done
if [ "$KRAKEN" == "UNCC" ] && [ ! -f "${DB}/.verified" ]; then
	echo "Error: ${DB} has no .verified marker; rerun setup_uncc_matched_tools.sh"
	exit 1
fi

# build list of host-removed R1 files for the samples in samples.txt, checking both mates exist
> "$PAIR_LIST"
missing=0
while IFS= read -r f || [ -n "$f" ]; do
	f="${f%$'\r'}"
	[[ "$f" == *_1.fastq.gz ]] || continue
	base="${f%_1.fastq.gz}"
	fq_1="${INPUT_DIR}/${base}.clean_1.fastq.gz"
	fq_2="${INPUT_DIR}/${base}.clean_2.fastq.gz"
	if [ ! -s "$fq_1" ] || [ ! -s "$fq_2" ]; then
		echo "	Missing: $fq_1 and/or $fq_2"
		missing=$((missing+1))
		continue
	fi
	echo "$fq_1" >> "$PAIR_LIST"
done < "$SAMPLES"

if [ "$missing" -gt 0 ]; then
	echo "Error: $missing host-removed pair(s) not found in $INPUT_DIR; nothing submitted"
	exit 1
fi

N=$(wc -l < "$PAIR_LIST")
if [ "$N" -eq 0 ]; then
	echo "Error: no host-removed pairs found"
	exit 1
fi

# run kraken script
sbatch --array=0-$(($N-1)) --job-name="k2_${HOST_SET}_${KRAKEN}" \
	--output="${LOG_DIR}/kraken_%A_%a.out" \
	run_kraken_refresh.sh "$PAIR_LIST" "$OUTPUT_DIR" "$KRAKEN" "$DB"

echo "Number of array tasks: ${N}"
echo "Beam me up, Scotty!"
