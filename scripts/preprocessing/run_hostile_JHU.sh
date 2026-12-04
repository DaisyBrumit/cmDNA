#!/bin/bash -l
#SBATCH --job-name=hostile_jhu
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/hostile/JHU/hostile_jhu_%A_%a.out
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=6
#SBATCH --time=12:00:00

# Host read removal with the original JHU Hostile environment ("hostile", Hostile 2.0.0) and
# the original command from run_hostile.sh (default aligner/index = bowtie2 / human-t2t-hla).
# Submit through make_hostile_arrays_JHU.sh, not directly.

PAIR_LIST=$1   # one trimmed R1 (*.trimmed_1P) path per line
OUTPUT_DIR=$2
LOG_DIR=${3:-/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/hostile/JHU}
HOSTILE_ENV="hostile"
EXPECTED_VERSION="2.0.0"

if [ -z "$PAIR_LIST" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$SLURM_ARRAY_JOB_ID" ]; then
	echo "Error: run_hostile_JHU.sh must be submitted as an array job by make_hostile_arrays_JHU.sh"
	echo "	(run: bash make_hostile_arrays_JHU.sh), not with 'sbatch run_hostile_JHU.sh' directly"
	exit 1
fi

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$HOSTILE_ENV" || { echo "Error: could not activate $HOSTILE_ENV"; exit 1; }

# confirm this is still the original Hostile version (the env could have been updated since)
got=$(python -c "import importlib.metadata as m; print(m.version('hostile'))" 2>/dev/null)
echo "Hostile ${got}; $(bowtie2 --version 2>/dev/null | head -1)"
if [ "$got" != "$EXPECTED_VERSION" ]; then
	echo "Error: env ${HOSTILE_ENV} has hostile ${got}, expected ${EXPECTED_VERSION}"
	exit 1
fi

# pick this task's pair (array index 0 = line 1)
fq_1=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$PAIR_LIST")
if [ -z "$fq_1" ]; then
	echo "Error: no entry for task ${SLURM_ARRAY_TASK_ID} in ${PAIR_LIST}"
	exit 1
fi
base=$(basename "$fq_1" .trimmed_1P)
fq_2="$(dirname "$fq_1")/${base}.trimmed_2P"

echo "First file: ${fq_1}"
echo "Second file: ${fq_2}"
echo "Output: ${OUTPUT_DIR}"

# same command as the original run_hostile.sh
# --force overwrites existing output files; --output specifies directory
# JSON report (reads_in / reads_out / reads_removed) goes to stdout; save it next to the reads
hostile clean --fastq1 "$fq_1" --fastq2 "$fq_2" --force --output "$OUTPUT_DIR" \
	> "${OUTPUT_DIR}/${base}.hostile.json"
status=$?
cat "${OUTPUT_DIR}/${base}.hostile.json"
if [ $status -ne 0 ]; then
	echo "Error: hostile exited with status $status"
	exit $status
fi

# Hostile names outputs <input>.clean_{1,2}.fastq.gz; rename to <sample>.clean_{1,2}.fastq.gz
# so these line up file for file with hostile/uncc
shopt -s nullglob
for m in 1 2; do
	for f in "${OUTPUT_DIR}/${base}.trimmed_${m}P.clean_${m}.fastq.gz" "${OUTPUT_DIR}/${base}".*clean_${m}.fastq.gz; do
		[ -s "$f" ] && mv -f "$f" "${OUTPUT_DIR}/${base}.clean_${m}.fastq.gz" && break
	done
done
ls -la "${OUTPUT_DIR}/${base}".clean_*.fastq.gz

echo "Beam me up, Scotty!"
