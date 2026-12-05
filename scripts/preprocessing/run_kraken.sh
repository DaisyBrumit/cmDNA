#!/bin/bash -l
# Step 3 array task: Kraken2 on one sample (paired). Submitted by make_kraken_arrays.sh only.
# Runs on host-removed or shuffled reads (CMDNA_SET), with identical settings.
: "${CMDNA_CONFIG:?run_kraken.sh is submitted by make_kraken_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

export LC_ALL=C   # silences kraken2's perl locale warnings
module purge 2>/dev/null
cmdna_conda && cmdna_activate "$KRAKEN2_ENV" || exit 1
echo "$(kraken2 --version 2>&1 | grep -m1 -i version)  ($(command -v kraken2))"
echo "Database: $KRAKEN2_DB"
echo "Read set: $CMDNA_SET"

fq_1="${CLASSIFY_IN_DIR}/${sample}.${CLASSIFY_IN_TAG}_1.fastq.gz"
fq_2="${CLASSIFY_IN_DIR}/${sample}.${CLASSIFY_IN_TAG}_2.fastq.gz"
echo "R1: $fq_1"
echo "R2: $fq_2"
mkdir -p "$KRAKEN2_OUT_DIR"

# KRAKEN2_FLAGS: --paired --memory-mapping --report-zero-counts --use-names --confidence 0
kraken2 --db "$KRAKEN2_DB" \
	--threads "${SLURM_CPUS_PER_TASK:-$KRAKEN2_THREADS}" \
	$KRAKEN2_FLAGS \
	--output "${KRAKEN2_OUT_DIR}/${sample}.output.txt" \
	--report "${KRAKEN2_OUT_DIR}/${sample}.report.txt" \
	"$fq_1" "$fq_2"
status=$?
[ $status -eq 0 ] && [ -s "${KRAKEN2_OUT_DIR}/${sample}.report.txt" ] || { echo "Error: kraken2 failed for $sample (status $status)"; exit 1; }

# the per-read output is large; keep it, compressed
gzip -f "${KRAKEN2_OUT_DIR}/${sample}.output.txt"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
