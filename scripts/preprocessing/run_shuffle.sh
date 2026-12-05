#!/bin/bash -l
# Step 5 array task: shuffle the bases within each read of one sample's host-removed reads.
# Submitted by make_shuffle_arrays.sh only.
: "${CMDNA_CONFIG:?run_shuffle.sh is submitted by make_shuffle_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$ANALYSIS_ENV" || exit 1
SHUFFLER="${CMDNA_ROOT}/scripts/preprocessing/shuffle_reads.py"
echo "$(python --version 2>&1) ($(command -v python))"
echo "Shuffler: $SHUFFLER (md5 $(md5sum "$SHUFFLER" | cut -d' ' -f1))"
echo "Blocks: ${SHUFFLE_KMER} base(s); seeds R1=${SHUFFLE_SEED_R1} R2=${SHUFFLE_SEED_R2}"

mkdir -p "$SHUFFLE_READS_DIR"
declare -A SEED=([1]="$SHUFFLE_SEED_R1" [2]="$SHUFFLE_SEED_R2")
declare -A PID
for m in 1 2; do
	in="${HOSTILE_DIR}/${sample}.clean_${m}.fastq.gz"
	out="${SHUFFLE_READS_DIR}/${sample}.shuffled_${m}.fastq.gz"
	echo "R${m}: $in -> $out"
	python "$SHUFFLER" "$in" "${out}.tmp.gz" --seed "${SEED[$m]}" --kmer "$SHUFFLE_KMER" \
		2> "${SHUFFLE_READS_DIR}/.${sample}_${m}.msg" &
	PID[$m]=$!
done

status=0
for m in 1 2; do
	wait "${PID[$m]}" || { echo "Error: shuffle of R${m} failed"; status=1; }
	cat "${SHUFFLE_READS_DIR}/.${sample}_${m}.msg"
done
n1=$(awk '{print $2}' "${SHUFFLE_READS_DIR}/.${sample}_1.msg" 2>/dev/null)
n2=$(awk '{print $2}' "${SHUFFLE_READS_DIR}/.${sample}_2.msg" 2>/dev/null)
rm -f "${SHUFFLE_READS_DIR}/.${sample}"_[12].msg
# mates must still pair one to one
if [ "$status" -eq 0 ] && { [ -z "$n1" ] || [ "$n1" != "$n2" ]; }; then
	echo "Error: R1 has ${n1:-?} reads but R2 has ${n2:-?}"; status=1
fi
if [ "$status" -ne 0 ]; then
	rm -f "${SHUFFLE_READS_DIR}/${sample}".shuffled_[12].fastq.gz.tmp.gz
	exit 1
fi
# only publish complete files, so a failed task never leaves a half-written output behind
for m in 1 2; do
	mv -f "${SHUFFLE_READS_DIR}/${sample}.shuffled_${m}.fastq.gz.tmp.gz" "${SHUFFLE_READS_DIR}/${sample}.shuffled_${m}.fastq.gz"
done
echo "$n1 read pairs shuffled"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
