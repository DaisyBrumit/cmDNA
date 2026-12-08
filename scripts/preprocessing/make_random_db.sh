#!/bin/bash
#SBATCH --job-name=make_random_db
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=30:00
#SBATCH --output=make_random_db_%j.out
# =============================================================================
# Step 9a: build the random-DNA Kraken2 + Bracken database (manuscript Fig 9). Submits one
# job (run_random_db.sh) that writes the random library with make_random_kraken_db.py,
# checks its taxon split against reference/random_db/taxon_manifest.tsv, builds the Kraken2
# database and the 100-mer Bracken distribution, and removes the ~26 GB library afterwards.
# Needs no other step. Then classify the host-removed reads against it:
#
#   sbatch make_random_db.sh                     # log: LOG_RANDOMDB/make_random_db_<jobid>.out
#   then:  sbatch make_kraken_arrays.sh --randomdb  ->  sbatch make_bracken_arrays.sh --randomdb
#
# Settings: config/pipeline.conf.sh (RANDOMDB_*)
# Outputs:  RANDOMDB_KRAKEN2_DB/ (hash.k2d, opts.k2d, taxo.k2d, database100mers.kmer_distrib,
#           inspect.txt, hash.k2d.md5), RANDOMDB_DIR/{taxon_manifest.tsv,params.json,
#           random_library.fna.sha256}, and TABLE_DIR/random_db_taxa.tsv (bp per taxon, Fig 9C)
# Disk:     peak ~100 GB under RANDOMDB_DIR (library + Kraken's copy + hash); ~46 GB after.
# Logs:     LOG_RANDOMDB/
# =============================================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -s "$HERE/lib.sh" ] && [ -n "$SLURM_JOB_ID" ]; then
	cmd=$(scontrol show job "$SLURM_JOB_ID" | awk '/Command=/{sub(/.*Command=/,""); print $1; exit}')
	[[ "$cmd" == /* ]] || cmd="${SLURM_SUBMIT_DIR}/${cmd}"
	HERE="$(cd "$(dirname "$cmd")" && pwd)"
	export CMDNA_BATCH=1
fi
source "$HERE/lib.sh" || exit 1
cd "$HERE" || exit 1
cmdna_use_set randomdb
cmdna_make_log "$LOG_RANDOMDB" make_random_db

echo "Step 9a, random-DNA database: $RANDOMDB_N_TAXA taxa, $RANDOMDB_TOTAL_BP bp in $RANDOMDB_SEQ_LEN-bp sequences,"
echo "	$RANDOMDB_DISTRIBUTION weights (sigma $RANDOMDB_SIGMA), GC $RANDOMDB_GC, seed $RANDOMDB_SEED"
echo "	Database: $RANDOMDB_KRAKEN2_DB"
echo "	Expected taxon split: $RANDOMDB_MANIFEST"
echo "	Logs: $LOG_RANDOMDB"

if [ -s "${RANDOMDB_KRAKEN2_DB}/hash.k2d.md5" ]; then
	echo "Already built (${RANDOMDB_KRAKEN2_DB}/hash.k2d.md5 exists); nothing submitted."
	echo "To rebuild, remove $RANDOMDB_DIR first."
	exit 0
fi
[ -s "$RANDOMDB_MANIFEST" ] || { echo "Error: $RANDOMDB_MANIFEST not found"; exit 1; }
[ -s "${HERE}/make_random_kraken_db.py" ] || { echo "Error: ${HERE}/make_random_kraken_db.py not found"; exit 1; }
cmdna_conda || exit 1
cmdna_require_pkg "$KRAKEN2_ENV" kraken2 "$KRAKEN2_VERSION" || exit 1
cmdna_require_pkg "$BRACKEN_ENV" bracken "$BRACKEN_VERSION" || exit 1
cmdna_activate "$ANALYSIS_ENV" && python -c "import numpy" || { echo "Error: $ANALYSIS_ENV has no numpy"; exit 1; }
echo "	$ANALYSIS_ENV: numpy $(python -c 'import numpy; print(numpy.__version__)')"
conda deactivate

mkdir -p "$RANDOMDB_DIR" "$LOG_RANDOMDB"
cmdna_snapshot "$LOG_RANDOMDB" random_db
mapfile -t COMMON < <(cmdna_sbatch_common)
JOB=$(sbatch --parsable "${COMMON[@]}" --job-name=cmdna_random_db \
	--cpus-per-task="$RANDOMDB_THREADS" --mem=128G --time=72:00:00 \
	--output="${LOG_RANDOMDB}/random_db_%j.out" run_random_db.sh) || exit 1
echo "Submitted random-database build job $JOB"
echo "Beam me up, Scotty!"
