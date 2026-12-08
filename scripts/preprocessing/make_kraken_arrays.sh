#!/bin/bash
#SBATCH --job-name=make_kraken
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_kraken_%j.out
# =============================================================================
# Step 3: taxonomic classification (Kraken2). Submits one array task per sample.
#
#   sbatch make_kraken_arrays.sh                 # all samples (log: LOG_KRAKEN2/make_kraken_<jobid>.out)
#   sbatch make_kraken_arrays.sh 3,7             # only rows 3 and 7 (0-based)
#   sbatch make_kraken_arrays.sh --shuffled      # the shuffled reads (step 5), same settings
#   sbatch make_kraken_arrays.sh --shuffled 3,7
#   sbatch make_kraken_arrays.sh --gcpower       # the GC noise-floor shuffles (step 7)
#   sbatch make_kraken_arrays.sh --synthetic     # the synthetic GC=0.458 reads (step 8)
#   sbatch make_kraken_arrays.sh --randomdb      # unshuffled reads vs the random-DNA database (step 9)
#   bash   make_kraken_arrays.sh ...             # same, run directly on the login node
#
# Settings: config/pipeline.conf.sh (KRAKEN2_*), identical for both read sets
#                 unshuffled                                  --shuffled
# Inputs:   HOSTILE_DIR/<sample>.clean_{1,2}.fastq.gz     SHUFFLE_READS_DIR/<sample>.shuffled_{1,2}.fastq.gz
# Outputs:  KRAKEN2_DIR/<sample>.report.txt               KRAKEN2_SHUF_DIR/<sample>.report.txt
#           (+ <sample>.output.txt.gz, per-read, gzipped)
# Logs:     LOG_KRAKEN2/                                  LOG_KRAKEN2_SHUF/
# --gcpower: GCPOWER_READS_DIR -> GCPOWER_DIR/kraken2, rows <sample>_seedNN, logs LOG_GCPOWER/kraken2/
# --synthetic: SYNTH_READS_DIR -> SYNTH_DIR/kraken2, one row SYNTH_NAME, logs LOG_SYNTH/kraken2/
# =============================================================================
# --shuffled: the step 5 shuffled reads; --gcpower: the step 7 GC noise-floor shuffles;
# --synthetic: the step 8 synthetic GC=0.458 reads; --randomdb: step 9, unshuffled reads vs the random-DNA database
SET=unshuffled
case "$1" in
	--shuffled) SET=shuffled; shift ;;
	--gcpower)  SET=gcpower;  shift ;;
	--synthetic) SET=synthetic; shift ;;
	--randomdb)  SET=randomdb;  shift ;;
	--*) echo "Error: unknown option $1 (use --shuffled, --gcpower, --synthetic or --randomdb)"; exit 1 ;;
esac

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
cmdna_use_set "$SET"
cmdna_make_log "$LOG_K" "make_kraken${SET_SUFFIX}"

echo "Step 3, classification ($CMDNA_SET reads): Kraken2 $KRAKEN2_VERSION ($KRAKEN2_ENV)"
echo "	Database: $KRAKEN2_DB"
echo "	Flags: $KRAKEN2_FLAGS"
echo "	Inputs: $CLASSIFY_IN_DIR"
echo "	Outputs: $KRAKEN2_OUT_DIR"
echo "	Logs: $LOG_K"

cmdna_conda || exit 1
cmdna_require_pkg "$KRAKEN2_ENV" kraken2 "$KRAKEN2_VERSION" || exit 1
for f in hash.k2d opts.k2d taxo.k2d; do
	[ -s "${KRAKEN2_DB}/$f" ] || { echo "Error: ${KRAKEN2_DB}/$f not found"; exit 1; }
done
if [ "$CMDNA_SET" = "randomdb" ]; then
	# The October 2026 build (or a make_random_db.sh rebuild): both record hash.k2d's md5 when
	# finished. Check that md5, the Bracken distribution and the taxon split before classifying.
	# (Full rehash of the 46 GB hash.k2d: config/check_config.sh --md5.)
	[ -s "${KRAKEN2_DB}/hash.k2d.md5" ] || { echo "Error: ${KRAKEN2_DB}/hash.k2d.md5 not found (unfinished build?)"; exit 1; }
	got=$(awk '{print $1; exit}' "${KRAKEN2_DB}/hash.k2d.md5")
	[ "$got" = "$RANDOMDB_HASH_MD5" ] || { echo "Error: random-DNA database hash.k2d md5 is $got, config expects $RANDOMDB_HASH_MD5"; exit 1; }
	[ -s "${KRAKEN2_DB}/database${BRACKEN_READ_LEN}mers.kmer_distrib" ] || { echo "Error: ${KRAKEN2_DB}/database${BRACKEN_READ_LEN}mers.kmer_distrib not found"; exit 1; }
	cmp -s "${RANDOMDB_DIR}/taxon_manifest.tsv" "$RANDOMDB_MANIFEST" \
		|| { echo "Error: ${RANDOMDB_DIR}/taxon_manifest.tsv missing or differs from $RANDOMDB_MANIFEST"; exit 1; }
	echo "	Random-DNA database: hash.k2d md5 $got (as expected); taxon split matches reference/random_db"
	mkdir -p "$TABLE_DIR" && cp "$RANDOMDB_MANIFEST" "$TABLE_DIR/random_db_taxa.tsv"   # bp per genus, Fig 9C
else
	# hash.k2d size identifies the 2025-10-15 Standard build (full md5: config/check_config.sh --md5)
	size=$(stat -c %s "${KRAKEN2_DB}/hash.k2d" 2>/dev/null)
	[ "$size" = "100957821836" ] || { echo "Error: hash.k2d is $size bytes, expected 100957821836 for $KRAKEN2_DB_NAME"; exit 1; }
fi

missing=0
while IFS=$'\t' read -r sample r1 r2; do
	[ "$sample" = "sample" ] && continue
	for m in 1 2; do
		f="${CLASSIFY_IN_DIR}/${sample}.${CLASSIFY_IN_TAG}_${m}.fastq.gz"
		[ -s "$f" ] || { echo "	Missing: $f"; missing=$((missing+1)); }
	done
done < "$SAMPLE_SHEET"
[ "$missing" -eq 0 ] || { echo "Error: $missing input file(s) ($CMDNA_SET reads; has the previous step finished?); nothing submitted"; exit 1; }

mkdir -p "$KRAKEN2_OUT_DIR" "$LOG_K"
cmdna_snapshot "$LOG_K" "kraken2${SET_SUFFIX}"
ARRAY=$(cmdna_array_spec "$1")
mapfile -t COMMON < <(cmdna_sbatch_common)

JOB=$(sbatch --parsable "${COMMON[@]}" --array="$ARRAY" --job-name="cmdna_kraken2${SET_SUFFIX}" \
	--cpus-per-task="$KRAKEN2_THREADS" --time=24:00:00 \
	--output="${LOG_K}/kraken2_%A_%a.out" run_kraken.sh) || exit 1
echo "Submitted Kraken2 array job $JOB ($CMDNA_SET reads, tasks $ARRAY)"
echo "Beam me up, Scotty!"
