#!/bin/bash -l
# Array task for steps 5 and 7: shuffle the bases within each read of one sample's
# host-removed reads. Submitted by make_shuffle_arrays.sh only.
#   step 5 (CMDNA_SET=shuffled): row = sample; seeds SHUFFLE_SEED_R1 / SHUFFLE_SEED_R2
#   step 7 (CMDNA_SET=gcpower):  row = <source>_seedNN, <source>, <seed>;
#                                seeds <seed> / <seed> + GCPOWER_R2_SEED_OFFSET
: "${CMDNA_CONFIG:?run_shuffle.sh is submitted by make_shuffle_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$ANALYSIS_ENV" || exit 1
SHUFFLER="${CMDNA_ROOT}/scripts/preprocessing/shuffle_reads.py"
echo "$(python --version 2>&1) ($(command -v python))"
echo "Shuffler: $SHUFFLER (md5 $(md5sum "$SHUFFLER" | cut -d' ' -f1))"
if [ "$CMDNA_SET" = "gcpower" ]; then
	src="$r1"; seed1="$r2"; seed2=$(( r2 + GCPOWER_R2_SEED_OFFSET ))
	[[ "$r2" =~ ^[0-9]+$ ]] || { echo "Error: bad seed '$r2' in $SAMPLE_SHEET"; exit 1; }
elif [ "$CMDNA_SET" = "shuffled" ]; then
	src="$sample"; seed1="$SHUFFLE_SEED_R1"; seed2="$SHUFFLE_SEED_R2"
else
	echo "Error: run_shuffle.sh needs CMDNA_SET=shuffled or gcpower (got '$CMDNA_SET')"; exit 1
fi
OUTDIR="$CLASSIFY_IN_DIR"
echo "Read set: $CMDNA_SET; source sample: $src"
echo "Blocks: ${SHUFFLE_KMER} base(s); seeds R1=${seed1} R2=${seed2}"

mkdir -p "$OUTDIR"
declare -A SEED=([1]="$seed1" [2]="$seed2")
declare -A PID
for m in 1 2; do
	in="${HOSTILE_DIR}/${src}.clean_${m}.fastq.gz"
	out="${OUTDIR}/${sample}.shuffled_${m}.fastq.gz"
	echo "R${m}: $in -> $out"
	python "$SHUFFLER" "$in" "${out}.tmp.gz" --seed "${SEED[$m]}" --kmer "$SHUFFLE_KMER" \
		2> "${OUTDIR}/.${sample}_${m}.msg" &
	PID[$m]=$!
done

status=0
for m in 1 2; do
	wait "${PID[$m]}" || { echo "Error: shuffle of R${m} failed"; status=1; }
	cat "${OUTDIR}/.${sample}_${m}.msg"
done
n1=$(awk '{print $2}' "${OUTDIR}/.${sample}_1.msg" 2>/dev/null)
n2=$(awk '{print $2}' "${OUTDIR}/.${sample}_2.msg" 2>/dev/null)
rm -f "${OUTDIR}/.${sample}"_[12].msg
# mates must still pair one to one
if [ "$status" -eq 0 ] && { [ -z "$n1" ] || [ "$n1" != "$n2" ]; }; then
	echo "Error: R1 has ${n1:-?} reads but R2 has ${n2:-?}"; status=1
fi
if [ "$status" -ne 0 ]; then
	rm -f "${OUTDIR}/${sample}".shuffled_[12].fastq.gz.tmp.gz
	exit 1
fi
# only publish complete files, so a failed task never leaves a half-written output behind
for m in 1 2; do
	mv -f "${OUTDIR}/${sample}.shuffled_${m}.fastq.gz.tmp.gz" "${OUTDIR}/${sample}.shuffled_${m}.fastq.gz"
done
echo "$n1 read pairs shuffled"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
