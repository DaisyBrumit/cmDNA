#!/bin/bash -l
# Step 2 array task: Hostile on one sample. Submitted by make_hostile_arrays.sh only.
: "${CMDNA_CONFIG:?run_hostile.sh is submitted by make_hostile_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$HOSTILE_ENV" || exit 1
export HOSTILE_CACHE_DIR
echo "Hostile $(conda list '^hostile$' | awk '$1=="hostile"{print $2}'); $(bowtie2 --version 2>/dev/null | head -1)"
echo "Index: $HOSTILE_INDEX_NAME in $HOSTILE_CACHE_DIR"

fq_1="${TRIM_DIR}/${sample}.trimmed_1P.fastq.gz"
fq_2="${TRIM_DIR}/${sample}.trimmed_2P.fastq.gz"
echo "R1: $fq_1"
echo "R2: $fq_2"
mkdir -p "$HOSTILE_DIR"

# JSON stats (reads_in / reads_out / reads_removed) go to stdout; keep them next to the reads
hostile clean --fastq1 "$fq_1" --fastq2 "$fq_2" \
	--aligner "$HOSTILE_ALIGNER" --index "$HOSTILE_INDEX_NAME" \
	--threads "${SLURM_CPUS_PER_TASK:-$HOSTILE_THREADS}" \
	--output "$HOSTILE_DIR" --force \
	> "${HOSTILE_DIR}/${sample}.hostile.json"
status=$?
cat "${HOSTILE_DIR}/${sample}.hostile.json"
[ $status -eq 0 ] || { echo "Error: hostile exited with status $status"; exit $status; }

# Hostile names outputs <input stem>.clean_N.fastq.gz; rename to <sample>.clean_N.fastq.gz
for m in 1 2; do
	src="${HOSTILE_DIR}/${sample}.trimmed_${m}P.clean_${m}.fastq.gz"
	dst="${HOSTILE_DIR}/${sample}.clean_${m}.fastq.gz"
	[ -s "$src" ] && mv -f "$src" "$dst"
	[ -s "$dst" ] || { echo "Error: missing $dst"; exit 1; }
done
ls -la "${HOSTILE_DIR}/${sample}".clean_*.fastq.gz
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
