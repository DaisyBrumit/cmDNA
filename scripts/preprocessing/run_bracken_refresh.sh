#!/bin/bash -l
#SBATCH --job-name=run_bracken_refresh
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=1:00:00
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/bracken/bracken_%A_%a.out
# THIS SCRIPT IS RUN THROUGH make_bracken_arrays_refresh.sh AND WILL NOT BE CALLED DIRECTLY
#
# Same Bracken call as the UNCC pipeline:
#   bracken -d <DB> -i <report> -o genus/<sample>.bracken -l G   (logged there as -r 100 -t 0)
# The -r and -t values are passed explicitly here so they can't drift with Bracken's defaults.

REPORT_LIST="$1"
OUTPUT_DIR="$2"
DB="$3"
READ_LEN="${4:-100}"
THRESHOLD="${5:-0}"
LEVEL="${6:-G}"
BRACKEN_ENV="${7:-bracken.2.9}"

if [ -z "$REPORT_LIST" ] || [ -z "$OUTPUT_DIR" ] || [ -z "$DB" ] || [ -z "$SLURM_ARRAY_JOB_ID" ]; then
	echo "Error: run_bracken_refresh.sh must be submitted as an array job by make_bracken_arrays_refresh.sh"
	echo "	(run: bash make_bracken_arrays_refresh.sh <JHU|uncc> <JHU|UNCC>), not with sbatch directly"
	exit 1
fi

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate "$BRACKEN_ENV" || { echo "Error: could not activate $BRACKEN_ENV"; exit 1; }
echo "Bracken env: $BRACKEN_ENV ($(conda list '^bracken$' | awk '$1=="bracken"{print "bracken "$2}'))"

# pick this task's report (array index 0 = line 1)
report=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" "$REPORT_LIST")
if [ -z "$report" ]; then
	echo "Error: no entry for task ${SLURM_ARRAY_TASK_ID} in ${REPORT_LIST}"
	exit 1
fi
base=$(basename "$report" .report.txt)

echo "Array task ID: $SLURM_ARRAY_TASK_ID"
echo "Kraken2 report: $report"
echo "Sample basename: $base"
echo "Database: $DB (database${READ_LEN}mers.kmer_distrib)"
echo "Level / read length / threshold: $LEVEL / $READ_LEN / $THRESHOLD"

mkdir -p "${OUTPUT_DIR}/genus"

# -w keeps Bracken's kraken-style report out of the Kraken2 folder (it doesn't affect the
# .bracken file, which is what UNCC's tables were built from)
bracken -d "$DB" -i "$report" \
	-o "${OUTPUT_DIR}/genus/${base}.bracken" \
	-w "${OUTPUT_DIR}/genus/${base}.bracken_report.txt" \
	-r "$READ_LEN" -l "$LEVEL" -t "$THRESHOLD"
status=$?
if [ $status -ne 0 ] || [ ! -s "${OUTPUT_DIR}/genus/${base}.bracken" ]; then
	echo "Error: bracken failed for $base (status $status)"
	exit 1
fi
echo "Bracken completed for sample: $base"
echo "Beam me up, Scotty!"
