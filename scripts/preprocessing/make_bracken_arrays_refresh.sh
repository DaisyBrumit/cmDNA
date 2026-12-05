#!/bin/bash
#SBATCH --partition=shared
#SBATCH --time=1:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --job-name=make_b_refresh
#SBATCH --output=/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh/logs/bracken/make_bracken_arrays_refresh_%j.out

# Runs Bracken on the Kraken2 reports made by make_kraken_arrays_refresh.sh, with the same
# Bracken settings as the UNCC pipeline (pipeline/02_kraken_bracken.sbatch; command taken from
# their logs/pipe/02_kraken_*.err):
#
#   Bracken 2.9:  bracken -d <DB> -i <report> -o genus/<sample>.bracken -l G   (-r 100 -t 0)
#   which runs:   est_abundance.py -k <DB>/database100mers.kmer_distrib -l G -t 0
#
# Genus level only (UNCC ran genus only). When all tasks finish, a follow-up job combines
# the per-sample files into one genus table with Bracken's combine_bracken_outputs.py.
#
# Usage:  bash make_bracken_arrays_refresh.sh [HOST_SET] [KRAKEN]
#         HOST_SET = JHU | uncc  (default uncc);  KRAKEN = JHU | UNCC  (default UNCC)
# e.g.    bash make_bracken_arrays_refresh.sh uncc UNCC
#
# Inputs:  refresh/kraken2/hostile_<HOST_SET>/kraken_<KRAKEN>/<sample>.report.txt
# Outputs: refresh/bracken/hostile_<HOST_SET>/kraken_<KRAKEN>/genus/<sample>.bracken
# Logs:    refresh/logs/bracken/hostile_<HOST_SET>/kraken_<KRAKEN>/

HOST_SET="${1:-uncc}"
KRAKEN="${2:-UNCC}"
REFRESH_DIR="/home/dfrybru1/data_taldere1/blood_microbiome_usc/dfrybrum/refresh"
SAMPLES="${REFRESH_DIR}/samples.txt"
BRACKEN_ENV="bracken.2.9"
BRACKEN_VERSION="2.9"
READ_LEN=100        # UNCC: database100mers.kmer_distrib
THRESHOLD=0         # UNCC: -t 0
LEVEL=G             # UNCC: genus only

case "$HOST_SET" in JHU|uncc) ;; *) echo "Error: HOST_SET must be JHU or uncc (got '$HOST_SET')"; exit 1 ;; esac
case "$KRAKEN" in
	JHU)  DB="/data/taldere1/software/kraken_databases" ;;
	UNCC) DB="/home/dfrybru1/scr4_taldere1/databases/k2_standard_20251015" ;;
	*) echo "Error: KRAKEN must be JHU or UNCC (got '$KRAKEN')"; exit 1 ;;
esac

INPUT_DIR="${REFRESH_DIR}/kraken2/hostile_${HOST_SET}/kraken_${KRAKEN}"
OUTPUT_DIR="${REFRESH_DIR}/bracken/hostile_${HOST_SET}/kraken_${KRAKEN}"
LOG_DIR="${REFRESH_DIR}/logs/bracken/hostile_${HOST_SET}/kraken_${KRAKEN}"
REPORT_LIST="${OUTPUT_DIR}/bracken_reports.txt"
KMER_DISTRIB="${DB}/database${READ_LEN}mers.kmer_distrib"

cd "${REFRESH_DIR}/scripts" || exit 1
mkdir -p "$OUTPUT_DIR/genus" "$LOG_DIR"

echo "Running Bracken (UNCC settings) with the following:"
echo "	Kraken2 reports: $INPUT_DIR"
echo "	Database: $DB"
echo "	kmer_distrib: $KMER_DISTRIB"
echo "	Level / read length / threshold: $LEVEL / $READ_LEN / $THRESHOLD"
echo "	Outputs: $OUTPUT_DIR"
echo "	Logs: $LOG_DIR"

if [ ! -s "$KMER_DISTRIB" ]; then
	echo "Error: $KMER_DISTRIB not found (UNCC used the ${READ_LEN}mers file)"
	exit 1
fi

# Bracken 2.9 in its own env, created once here (not in the array tasks, which would race).
# Kept separate from kraken2.2.1.3 so installing Bracken can't change that env's Kraken2.
source "$(conda info --base)/etc/profile.d/conda.sh"
if ! conda env list | awk '{print $1}' | grep -qx "$BRACKEN_ENV"; then
	echo "Creating conda env $BRACKEN_ENV (bracken=${BRACKEN_VERSION})"
	SOLVER=conda; command -v mamba >/dev/null 2>&1 && SOLVER=mamba
	$SOLVER create -y -n "$BRACKEN_ENV" -c conda-forge -c bioconda --strict-channel-priority \
		"bracken=${BRACKEN_VERSION}" || { echo "Error: could not create $BRACKEN_ENV"; exit 1; }
fi
got=$(conda list -n "$BRACKEN_ENV" '^bracken$' | awk '$1=="bracken"{print $2}')
if [ "$got" != "$BRACKEN_VERSION" ]; then
	echo "Error: $BRACKEN_ENV has bracken '$got', expected $BRACKEN_VERSION"
	exit 1
fi
echo "	Bracken env: $BRACKEN_ENV (bracken $got)"
conda list -n "$BRACKEN_ENV" --explicit > "${LOG_DIR}/${BRACKEN_ENV}.explicit.txt"

# build list of Kraken2 reports for the samples in samples.txt
> "$REPORT_LIST"
missing=0
while IFS= read -r f || [ -n "$f" ]; do
	f="${f%$'\r'}"
	[[ "$f" == *_1.fastq.gz ]] || continue
	base="${f%_1.fastq.gz}"
	rep="${INPUT_DIR}/${base}.report.txt"
	if [ ! -s "$rep" ]; then
		echo "	Missing: $rep"
		missing=$((missing+1))
		continue
	fi
	echo "$rep" >> "$REPORT_LIST"
done < "$SAMPLES"

if [ "$missing" -gt 0 ]; then
	echo "Error: $missing Kraken2 report(s) not found in $INPUT_DIR; nothing submitted"
	echo "	(check the Kraken2 array has finished for all 40 samples)"
	exit 1
fi
N=$(wc -l < "$REPORT_LIST")

# run bracken script
JOB=$(sbatch --parsable --array=0-$(($N-1)) --job-name="br_${HOST_SET}_${KRAKEN}" \
	--output="${LOG_DIR}/bracken_%A_%a.out" \
	run_bracken_refresh.sh "$REPORT_LIST" "$OUTPUT_DIR" "$DB" "$READ_LEN" "$THRESHOLD" "$LEVEL" "$BRACKEN_ENV")
echo "Submitted Bracken array job $JOB with $N tasks"

# combine per-sample genus files once every task has succeeded
COMBINED="${OUTPUT_DIR}/genus_bracken_combined.tsv"
CJOB=$(sbatch --parsable --dependency=afterok:${JOB} --partition=shared --time=30:00 \
	--cpus-per-task=1 --job-name="brc_${HOST_SET}_${KRAKEN}" \
	--output="${LOG_DIR}/bracken_combine_%j.out" \
	--wrap="source \$(conda info --base)/etc/profile.d/conda.sh && conda activate ${BRACKEN_ENV} && \
combine_bracken_outputs.py --files ${OUTPUT_DIR}/genus/*.bracken -o ${COMBINED} && \
echo \"Combined \$(ls ${OUTPUT_DIR}/genus/*.bracken | wc -l) samples into ${COMBINED}\"")
echo "Submitted combine job $CJOB (runs after $JOB succeeds) -> $COMBINED"

echo "Beam me up, Scotty!"
