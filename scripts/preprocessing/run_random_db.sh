#!/bin/bash -l
# Step 9a job: build the random-DNA Kraken2 + Bracken database. Submitted by make_random_db.sh only.
#  1. random library + taxonomy (make_random_kraken_db.py, cmdna-analysis); stop unless the
#     taxon split equals RANDOMDB_MANIFEST (the October 2026 build)
#  2. kraken2-build --add-to-library --no-masking, then --build (pinned Kraken2 env)
#  3. bracken-build -k 35 -l 100 (pinned Bracken env, told to use the pinned Kraken2)
#  4. kraken2-inspect, clean up, and write hash.k2d.md5 last (marks the build as finished)
: "${CMDNA_CONFIG:?run_random_db.sh is submitted by make_random_db.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
echo "Random-DNA database build  (job ${SLURM_JOB_ID}, host $(hostname))"
echo "Config: $CMDNA_CONFIG  (version $PIPELINE_CONFIG_VERSION)"
THREADS="${SLURM_CPUS_PER_TASK:-$RANDOMDB_THREADS}"
OUT="$RANDOMDB_DIR"; DB="$RANDOMDB_KRAKEN2_DB"
GEN="${CMDNA_ROOT}/scripts/preprocessing/make_random_kraken_db.py"
export TMPDIR="${OUT}/tmp_${SLURM_JOB_ID}"; mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT
df -h "$OUT" | tail -1
step() { echo; echo "[$(date '+%F %T')] $*"; }
die()  { echo "Error: $*"; exit 1; }

# 1. library
cmdna_conda && cmdna_activate "$ANALYSIS_ENV" || exit 1
step "1. random library  (make_random_kraken_db.py sha256 $(sha256sum "$GEN" | cut -d' ' -f1); numpy $(python -c 'import numpy; print(numpy.__version__)'))"
python "$GEN" --outdir "$OUT" --n-taxa "$RANDOMDB_N_TAXA" --total-bp "$RANDOMDB_TOTAL_BP" \
	--seq-len "$RANDOMDB_SEQ_LEN" --distribution "$RANDOMDB_DISTRIBUTION" --sigma "$RANDOMDB_SIGMA" \
	--gc "$RANDOMDB_GC" --seed "$RANDOMDB_SEED" --threads "$THREADS" --bracken-read-len "$BRACKEN_READ_LEN" \
	|| die "library generation failed"
conda deactivate
rm -f "$OUT/build_db.sh"   # the generator's own build script; this job builds instead
if ! cmp -s "$OUT/taxon_manifest.tsv" "$RANDOMDB_MANIFEST"; then
	diff "$RANDOMDB_MANIFEST" "$OUT/taxon_manifest.tsv"
	rm -f "$OUT/random_library.fna"
	die "taxon split differs from $RANDOMDB_MANIFEST; nothing built"
fi
echo "Taxon split matches the October 2026 build ($(awk 'NR>1{n+=$5} END{print n}' "$OUT/taxon_manifest.tsv") sequences)"
(cd "$OUT" && sha256sum random_library.fna > random_library.fna.sha256) && cat "$OUT/random_library.fna.sha256"

# 2. Kraken2 database
cmdna_activate "$KRAKEN2_ENV" || exit 1
K2BIN="$(dirname "$(command -v kraken2)")"
step "2. kraken2-build  ($(kraken2 --version | head -1), $K2BIN)"
mkdir -p "$DB" && cp -r "$OUT/taxonomy" "$DB/" || die "could not set up $DB"
# random DNA has no low-complexity regions worth masking
kraken2-build --add-to-library "$OUT/random_library.fna" --db "$DB" --no-masking || die "add-to-library failed"
kraken2-build --build --db "$DB" --threads "$THREADS" || die "kraken2-build --build failed"
conda deactivate

# 3. Bracken distribution (bracken-build runs kraken2 over the library, so it needs it still)
cmdna_activate "$BRACKEN_ENV" || exit 1
step "3. bracken-build -k 35 -l $BRACKEN_READ_LEN  (bracken $(conda list '^bracken$' | awk '$1=="bracken"{print $2}'), kraken2 from $K2BIN)"
bracken-build -d "$DB" -t "$THREADS" -k 35 -l "$BRACKEN_READ_LEN" -x "$K2BIN/" || die "bracken-build failed"
[ -s "$DB/database${BRACKEN_READ_LEN}mers.kmer_distrib" ] || die "database${BRACKEN_READ_LEN}mers.kmer_distrib was not made"
conda deactivate

# 4. inspect, clean up, finish
cmdna_activate "$KRAKEN2_ENV" || exit 1
step "4. inspect and clean up"
kraken2-inspect --db "$DB" --skip-counts > "$DB/inspect.txt" || echo "Warning: kraken2-inspect failed"
kraken2-build --clean --db "$DB"                     # removes $DB/library and $DB/taxonomy
rm -f "$DB/database.kraken" "$DB/database${BRACKEN_READ_LEN}mers.kraken" "$OUT/random_library.fna"
conda deactivate
mkdir -p "$TABLE_DIR" && cp "$OUT/taxon_manifest.tsv" "$TABLE_DIR/random_db_taxa.tsv"
md5=$(md5sum "$DB/hash.k2d" | cut -d' ' -f1)
echo "$md5  hash.k2d" > "$DB/hash.k2d.md5"
echo "hash.k2d md5 $md5"
if [ "$md5" = "$RANDOMDB_HASH_MD5" ]; then
	echo "Identical to the October 2026 build."
else
	echo "Differs from the October 2026 build ($RANDOMDB_HASH_MD5, built with Kraken2 2.1.2); expected if"
	echo "kraken2-build 2.1.2 and 2.1.3 lay out the hash differently. The library is the same."
	echo "Step 9b will refuse it until RANDOMDB_HASH_MD5 in config/pipeline.conf.sh is set to $md5."
fi
ls -la "$DB"; du -sh "$OUT"
echo "Done in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
