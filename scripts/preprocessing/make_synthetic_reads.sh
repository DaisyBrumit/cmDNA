#!/bin/bash
#SBATCH --job-name=make_synthetic
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_synthetic_%j.out
# =============================================================================
# Step 8: synthetic reads at SYNTH_GC (manuscript Fig 6). Submits one job that generates
# SYNTH_PAIRS random read pairs with UNCC's Java generator (java/org/daisy/), after first
# regenerating UNCC's 100,000-pair pilot and checking its SHA-256s. Needs no other step.
#
#   sbatch make_synthetic_reads.sh      # log: LOG_SYNTH/make_synthetic_<jobid>.out
#   bash   make_synthetic_reads.sh      # same, run directly on the login node
#   then:  sbatch make_kraken_arrays.sh --synthetic  ->  sbatch make_bracken_arrays.sh --synthetic
#          (the Bracken step also writes SYNTH_STATS, the per-cancer comparison with TCGA)
#
# Settings: config/pipeline.conf.sh (SYNTH_*, JAVA_*)
# Outputs:  SYNTH_READS_DIR/<SYNTH_NAME>.synthetic_{1,2}.fastq.gz (+ .sha256, validation log)
#           SYNTH_SHEET (one row, so Kraken2/Bracken treat it like any other sample)
# Logs:     LOG_SYNTH/
# =============================================================================
# Find this folder. Under sbatch, SLURM runs a copy of this script from its spool
# directory, so take the original path from the job record instead.
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -s "$HERE/lib.sh" ] && [ -n "$SLURM_JOB_ID" ]; then
	cmd=$(scontrol show job "$SLURM_JOB_ID" | awk '/Command=/{sub(/.*Command=/,""); print $1; exit}')
	[[ "$cmd" == /* ]] || cmd="${SLURM_SUBMIT_DIR}/${cmd}"
	HERE="$(cd "$(dirname "$cmd")" && pwd)"
	export CMDNA_BATCH=1
fi
source "$HERE/lib.sh" || exit 1
cd "$HERE" || exit 1
cmdna_use_set synthetic
cmdna_make_log "$LOG_SYNTH" make_synthetic

echo "Step 8, synthetic reads: $SYNTH_NAME, $SYNTH_PAIRS pairs, seeds R1=$SYNTH_SEED_R1 R2=$SYNTH_SEED_R2, GC $SYNTH_GC, length scale $SYNTH_LENGTH_SCALE"
echo "	Generator: ${HERE}/java/org/daisy/RandomReadGenerator.java ($JAVA_ENV)"
echo "	Outputs: $SYNTH_READS_DIR"
echo "	Logs: $LOG_SYNTH"

for f in RandomReadGenerator FastqValidator; do
	[ -s "${HERE}/java/org/daisy/${f}.java" ] || { echo "Error: ${HERE}/java/org/daisy/${f}.java not found"; exit 1; }
done
cmdna_conda || exit 1
cmdna_activate "$JAVA_ENV" || exit 1
jv=$("$JAVA_HOME/bin/java" -version 2>&1 | awk -F'"' '/version/{print $2; exit}')
[ "${jv%%.*}" = "$JAVA_MAJOR_VERSION" ] || { echo "Error: $JAVA_ENV has Java '${jv:-none}', config requires $JAVA_MAJOR_VERSION"; exit 1; }
echo "	$JAVA_ENV: Java $jv"
conda deactivate

mkdir -p "$SYNTH_READS_DIR" "$LOG_SYNTH"
# one-row sample sheet, so make_kraken_arrays.sh / make_bracken_arrays.sh --synthetic
# run on these reads exactly as on any sample
printf 'sample\tr1\tr2\n%s\t%s\t%s\n' "$SYNTH_NAME" \
	"${SYNTH_NAME}.synthetic_1.fastq.gz" "${SYNTH_NAME}.synthetic_2.fastq.gz" > "$SYNTH_SHEET"
echo "	Sample sheet: $SYNTH_SHEET"

cmdna_snapshot "$LOG_SYNTH" synthetic
mapfile -t COMMON < <(cmdna_sbatch_common)
JOB=$(sbatch --parsable "${COMMON[@]}" --array=0 --job-name=cmdna_synthetic \
	--cpus-per-task=2 --mem=8G --time=4:00:00 \
	--output="${LOG_SYNTH}/synthetic_%A_%a.out" run_synthetic_reads.sh) || exit 1
echo "Submitted synthetic-read job $JOB"
echo "Beam me up, Scotty!"
