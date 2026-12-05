#!/bin/bash -l
# Step 1 array task: Trimmomatic on one sample. Submitted by make_trim_arrays.sh only.
: "${CMDNA_CONFIG:?run_trim.sh is submitted by make_trim_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$TRIMMOMATIC_ENV" || exit 1
echo "Trimmomatic $(trimmomatic -version 2>&1 | tail -1)  ($(command -v trimmomatic))"

fq_1="${RAW_FASTQ_DIR}/${r1}"
fq_2="${RAW_FASTQ_DIR}/${r2}"
echo "R1: $fq_1"
echo "R2: $fq_2"
echo "Steps: $TRIM_STEPS"
mkdir -p "$TRIM_DIR" "$LOG_TRIM"

# -baseout ending in .fastq.gz gives gzipped <sample>.trimmed_{1P,2P,1U,2U}.fastq.gz
trimmomatic PE \
	-threads "${SLURM_CPUS_PER_TASK:-$TRIM_THREADS}" \
	-summary "${LOG_TRIM}/${sample}.summary.log" \
	$TRIM_EXTRA_ARGS \
	"$fq_1" "$fq_2" \
	-baseout "${TRIM_DIR}/${sample}.trimmed.fastq.gz" \
	$TRIM_STEPS
status=$?

for m in 1P 2P; do
	[ -s "${TRIM_DIR}/${sample}.trimmed_${m}.fastq.gz" ] || { echo "Error: no ${m} output"; status=1; }
done
if [ $status -ne 0 ]; then
	echo "Error: Trimmomatic failed for $sample (status $status)"; exit 1
fi
grep -E "Input Read Pairs|Both Surviving Reads" "${LOG_TRIM}/${sample}.summary.log"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
