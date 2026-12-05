#!/bin/bash -l
#SBATCH --job-name=run_kraken_refresh
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=24
#SBATCH --time=24:00:00
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/kraken2/kraken_%A_%a.out
# THIS SCRIPT IS RUN THROUGH make_kraken_arrays_refresh.sh AND WILL NOT BE CALLED DIRECTLY
#
# Same kraken2 options as the original run_kraken.sh (paired mode):
#   --memory-mapping --report-zero-counts --use-names --threads 24
# These options do not change classification; only the Kraken2 version and database
# differ between the JHU and UNCC setups.

START_TIME=$(date +%s)

PAIR_LIST="$1"   # one host-removed R1 (*.clean_1.fastq.gz) path per line
OUTPUT_DIR="$2"
KRAKEN="$3"      # JHU or UNCC
DB="$4"
THREADS=24

if [ -z "$PAIR_LIST" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$DB" ] || [ -z "$SLURM_ARRAY_JOB_ID" ]; then
	echo "Error: run_kraken_refresh.sh must be submitted as an array job by make_kraken_arrays_refresh.sh"
	echo "	(run: bash make_kraken_arrays_refresh.sh <JHU|uncc> <JHU|UNCC>), not with sbatch directly"
	exit 1
fi

# load the requested Kraken2
export LC_ALL=C   # silences kraken2's perl locale warnings
if [ "$KRAKEN" == "JHU" ]; then
	module load kraken2/2.1.2          # as in the original run_kraken.sh
elif [ "$KRAKEN" == "UNCC" ]; then
	module purge
	source "$(conda info --base)/etc/profile.d/conda.sh"
	conda activate kraken2.2.1.3 || { echo "Error: could not activate kraken2.2.1.3"; exit 1; }
else
	echo "Error: unknown Kraken2 setup '$KRAKEN'"; exit 1
fi
echo "Kraken2 setup: $KRAKEN"
echo "	$(kraken2 --version 2>&1 | grep -m1 -i version)"
echo "	Binary: $(command -v kraken2)"
echo "	Database: $DB"

# pick this task's pair (array index 0 = line 1)
fq_1=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$PAIR_LIST")
if [ -z "$fq_1" ]; then
	echo "Error: no entry for task ${SLURM_ARRAY_TASK_ID} in ${PAIR_LIST}"
	exit 1
fi
base=$(basename "$fq_1" .clean_1.fastq.gz)
fq_2="$(dirname "$fq_1")/${base}.clean_2.fastq.gz"

echo "Array task ID: $SLURM_ARRAY_TASK_ID"
echo "Input file 1: $fq_1"
echo "Input file 2: $fq_2"
echo "Sample basename: $base"
echo "Output directory: $OUTPUT_DIR"

mkdir -p "$OUTPUT_DIR"

echo "Starting kraken2 paired-end analysis..."
kraken2 --db "$DB" \
	--memory-mapping \
	--report-zero-counts \
	--use-names \
	--threads "$THREADS" \
	--output "${OUTPUT_DIR}/${base}.output.txt" \
	--report "${OUTPUT_DIR}/${base}.report.txt" \
	--paired \
	"$fq_1" "$fq_2"
status=$?
if [ $status -ne 0 ]; then
	echo "Error: kraken2 exited with status $status"
	exit $status
fi
echo "Kraken2 analysis completed for sample: $base"

END_TIME=$(date +%s)
WALL_TIME=$((END_TIME - START_TIME))
echo "Wall time: $((WALL_TIME / 3600))h $(((WALL_TIME % 3600) / 60))m $((WALL_TIME % 60))s (${WALL_TIME} seconds total)"
echo "Beam me up, Scotty!"
