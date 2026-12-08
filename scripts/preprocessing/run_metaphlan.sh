#!/bin/bash -l
# Step 10 array task: MetaPhlAn on one sample's host-removed reads (both mates, as UNCC ran it).
# Submitted by make_metaphlan_arrays.sh only.
: "${CMDNA_CONFIG:?run_metaphlan.sh is submitted by make_metaphlan_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$METAPHLAN_ENV" || exit 1
echo "$(metaphlan --version 2>&1 | head -1)  ($(command -v metaphlan)); $(bowtie2 --version 2>&1 | head -1)"
echo "Database: $METAPHLAN_DB_DIR  index $METAPHLAN_INDEX"

fq_1="${HOSTILE_DIR}/${sample}.clean_1.fastq.gz"
fq_2="${HOSTILE_DIR}/${sample}.clean_2.fastq.gz"
echo "R1: $fq_1"
echo "R2: $fq_2"
prof="${METAPHLAN_DIR}/${sample}_profile.txt"
map="${METAPHLAN_DIR}/${sample}.bowtie2.bz2"
mkdir -p "$METAPHLAN_DIR"
rm -f "$map" "${prof}.tmp"   # MetaPhlAn refuses to overwrite an existing --mapout file

metaphlan "${fq_1},${fq_2}" --input_type fastq \
	--db_dir "$METAPHLAN_DB_DIR" --index "$METAPHLAN_INDEX" --offline \
	--nproc "${SLURM_CPUS_PER_TASK:-$METAPHLAN_THREADS}" \
	--mapout "$map" -o "${prof}.tmp"
status=$?
[ $status -eq 0 ] && [ -s "${prof}.tmp" ] || { rm -f "${prof}.tmp"; echo "Error: metaphlan failed for $sample (status $status)"; exit 1; }
mv -f "${prof}.tmp" "$prof"
grep -m1 'reads processed' "$prof"
echo "Genera detected: $(grep -c '|g__[^|]*	' "$prof")"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
