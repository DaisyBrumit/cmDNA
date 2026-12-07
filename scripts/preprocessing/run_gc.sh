#!/bin/bash -l
# Step 6 array task: mean GC content of one sample's host-removed reads (both mates).
# Submitted by make_gc_arrays.sh only.
: "${CMDNA_CONFIG:?run_gc.sh is submitted by make_gc_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$ANALYSIS_ENV" || exit 1
GCPY="${CMDNA_ROOT}/scripts/preprocessing/gc_content.py"
echo "$(python --version 2>&1) ($(command -v python)); gc_content.py md5 $(md5sum "$GCPY" | cut -d' ' -f1)"

fq_1="${HOSTILE_DIR}/${sample}.clean_1.fastq.gz"
fq_2="${HOSTILE_DIR}/${sample}.clean_2.fastq.gz"
out="${TABLE_DIR}/gc/${sample}.gc.tsv"
echo "R1: $fq_1"
echo "R2: $fq_2"
mkdir -p "$(dirname "$out")"

python "$GCPY" sample "$sample" "$fq_1" "$fq_2" "${out}.tmp" || { rm -f "${out}.tmp"; echo "Error: GC count failed for $sample"; exit 1; }
mv -f "${out}.tmp" "$out"
cat "$out"
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
