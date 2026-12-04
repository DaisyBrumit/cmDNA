#!/bin/bash
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=6
#SBATCH --time=24:00:00
#SBATCH --job-name=trim
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/trim/trim_%A_%a.out

module purge
module load trimmomatic

PAIR_LIST=$1   # one R1 path per line, built by make_trim_arrays.sh from samples.txt
OUTPUT_DIR=$2
LOG_DIR=${3:-/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/trim}

if [ -z "$PAIR_LIST" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$SLURM_ARRAY_JOB_ID" ]; then
	echo "Error: run_trim.sh must be submitted as an array job by make_trim_arrays.sh"
	echo "	(run: bash make_trim_arrays.sh), not with 'sbatch run_trim.sh' directly"
	exit 1
fi

mkdir -p "$OUTPUT_DIR" "$LOG_DIR"

echo "Running Trimmomatic script with input from:"
echo "	Pair list: ${PAIR_LIST}"
echo "	Output directory: ${OUTPUT_DIR}"
echo "	Log directory: ${LOG_DIR}"

# pick this task's R1 file (array index 0 = line 1)
fq_1=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$PAIR_LIST") # my first paired file
if [ -z "$fq_1" ]; then
	echo "Error: no entry for task ${SLURM_ARRAY_TASK_ID} in ${PAIR_LIST}"
	exit 1
fi

# get basename and second pair file
INPUT_DIR=$(dirname "$fq_1")
base=$(basename "$fq_1" _1.fastq.gz)
fq_2="${INPUT_DIR}/${base}_3.fastq.gz" # my second paired file

echo "Current files:"
echo "	File 1: ${fq_1}"
echo "	File 2: ${fq_2}"

java -jar /data/apps/extern/trimmomatic/0.39/trimmomatic-0.39.jar PE \
	-threads 6 \
	-trimlog "${LOG_DIR}/${base}.trimlog" \
	-summary "${LOG_DIR}/${base}.summary.log" \
	-validatePairs \
	"$fq_1" "$fq_2" \
	-baseout "${OUTPUT_DIR}/${base}.trimmed" \
	ILLUMINACLIP:/data/taldere1/blood_microbiome_usc/adapters.fasta:2:30:10 \
	SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50

echo "Beam me up, Scotty!"
