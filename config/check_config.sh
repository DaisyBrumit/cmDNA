#!/bin/bash
# =============================================================================
# Checks that this machine matches config/: paths set, inputs present, conda envs
# at the pinned versions, databases in place. Run it before every pipeline run.
#
#   bash config/check_config.sh          # fast checks (a few seconds)
#   bash config/check_config.sh --md5    # also md5 the databases (hash.k2d is ~100 GB: run via sbatch)
#
# Writes a provenance snapshot to ${LOG_PROVENANCE}/config_check_<date>.txt.
# Exit status 0 = all required checks passed.
# =============================================================================

DO_MD5=0
[ "$1" = "--md5" ] && DO_MD5=1

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/pipeline.conf.sh"

fail=0; warn=0
ok()   { echo "  OK    $*"; }
bad()  { echo "  FAIL  $*"; fail=$((fail+1)); }
note() { echo "  WARN  $*"; warn=$((warn+1)); }

echo "cmDNA config check  $(date '+%F %T')  host $(hostname)"
echo "config version ${PIPELINE_CONFIG_VERSION}  (${CONFIG_DIR})"

# ---------------------------------------------------------------- paths
echo; echo "Paths (paths.conf.sh)"
for v in CMDNA_ROOT RAW_FASTQ_DIR OUT_ROOT DB_ROOT HOSTILE_CACHE_DIR LOG_ROOT; do
	val="${!v}"
	if [[ -z "$val" || "$val" == *__SET_ME__* ]]; then bad "$v is not set"; continue; fi
	[[ "$val" == /* ]] || { bad "$v is not an absolute path: $val"; continue; }
	case "$v" in
		RAW_FASTQ_DIR|CMDNA_ROOT) [ -d "$val" ] && ok "$v = $val" || bad "$v does not exist: $val" ;;
		*) mkdir -p "$val" 2>/dev/null && [ -w "$val" ] && ok "$v = $val" || bad "$v is not writable: $val" ;;
	esac
done

# ---------------------------------------------------------------- samples
echo; echo "Samples ($SAMPLE_SHEET)"
n=$(cmdna_n_samples)
[ "$n" -eq 40 ] && ok "$n samples" || note "$n samples (expected 40)"
if [ -d "$RAW_FASTQ_DIR" ]; then
	miss=0
	while IFS=$'\t' read -r s r1 r2; do
		[ "$s" = "sample" ] && continue
		for f in "$r1" "$r2"; do [ -s "${RAW_FASTQ_DIR}/$f" ] || { miss=$((miss+1)); echo "        missing ${RAW_FASTQ_DIR}/$f"; }; done
	done < "$SAMPLE_SHEET"
	[ "$miss" -eq 0 ] && ok "all $((n*2)) FASTQs present in RAW_FASTQ_DIR" || bad "$miss FASTQ(s) missing"
fi

# ---------------------------------------------------------------- trimming inputs
echo; echo "Trimming"
echo "        steps: $TRIM_STEPS"
[ -s "$TRIM_ADAPTERS" ] && ok "adapters: $TRIM_ADAPTERS (md5 $(md5sum "$TRIM_ADAPTERS" 2>/dev/null | cut -d' ' -f1))" \
	|| bad "adapter file missing: $TRIM_ADAPTERS (copy /data/taldere1/blood_microbiome_usc/adapters.fasta here)"
[[ "$TRIM_STEPS" == ILLUMINACLIP:* ]] && ok "adapter clipping on (ILLUMINACLIP)" || bad "TRIM_STEPS does not start with ILLUMINACLIP"

# ---------------------------------------------------------------- conda envs
echo; echo "Software (conda envs)"
if ! command -v conda >/dev/null 2>&1; then
	module load anaconda3 2>/dev/null || module load anaconda 2>/dev/null || true
fi
if ! command -v conda >/dev/null 2>&1; then
	bad "conda not found"
else
	have_env() { conda env list | awk '{print $1}' | grep -qx "$1"; }
	pkg_ver()  { conda list -n "$1" "^$2\$" 2>/dev/null | awk -v p="$2" '$1==p{print $2}'; }
	check_pkg() {   # check_pkg <env> <package> <expected version>
		local got; got=$(pkg_ver "$1" "$2")
		if [ "$got" = "$3" ]; then ok "$1: $2 $got"; else bad "$1: $2 is '${got:-absent}', expected $3"; fi
	}
	for e in "$TRIMMOMATIC_ENV" "$HOSTILE_ENV" "$KRAKEN2_ENV" "$BRACKEN_ENV" "$ANALYSIS_ENV" "$JAVA_ENV" "$METAPHLAN_ENV"; do
		have_env "$e" || bad "env $e not found (create it from config/envs/; see README)"
	done
	have_env "$TRIMMOMATIC_ENV" && check_pkg "$TRIMMOMATIC_ENV" trimmomatic "$TRIMMOMATIC_VERSION"
	have_env "$HOSTILE_ENV"     && { check_pkg "$HOSTILE_ENV" hostile "$HOSTILE_VERSION"; check_pkg "$HOSTILE_ENV" bowtie2 "$HOSTILE_BOWTIE2_VERSION"; }
	have_env "$KRAKEN2_ENV"     && check_pkg "$KRAKEN2_ENV" kraken2 "$KRAKEN2_VERSION"
	have_env "$BRACKEN_ENV"     && check_pkg "$BRACKEN_ENV" bracken "$BRACKEN_VERSION"
	if have_env "$ANALYSIS_ENV"; then
		ok "$ANALYSIS_ENV: python $(pkg_ver "$ANALYSIS_ENV" python), numpy $(pkg_ver "$ANALYSIS_ENV" numpy), pandas $(pkg_ver "$ANALYSIS_ENV" pandas), scipy $(pkg_ver "$ANALYSIS_ENV" scipy), matplotlib $(pkg_ver "$ANALYSIS_ENV" matplotlib)"
	fi
	have_env "$METAPHLAN_ENV" && check_pkg "$METAPHLAN_ENV" metaphlan "$METAPHLAN_VERSION"
	if have_env "$JAVA_ENV"; then
		jv=$(pkg_ver "$JAVA_ENV" openjdk)
		[ "${jv%%.*}" = "$JAVA_MAJOR_VERSION" ] && ok "$JAVA_ENV: openjdk $jv" || bad "$JAVA_ENV: openjdk is '${jv:-absent}', expected $JAVA_MAJOR_VERSION.x"
	fi
	# every env should have a lockfile in config/envs/locks so it can be rebuilt exactly
	for e in "$TRIMMOMATIC_ENV" "$HOSTILE_ENV" "$KRAKEN2_ENV" "$BRACKEN_ENV" "$ANALYSIS_ENV" "$JAVA_ENV" "$METAPHLAN_ENV"; do
		lock="${CONFIG_DIR}/envs/locks/${e#cmdna-}.linux-64.explicit.txt"
		[ -s "$lock" ] || note "no lockfile for $e yet: ${lock#${CONFIG_DIR}/}"
	done
fi

# ---------------------------------------------------------------- databases
echo; echo "Databases"
MANIFEST="${CONFIG_DIR}/databases.md5.tsv"
for f in hash.k2d opts.k2d taxo.k2d "database${BRACKEN_READ_LEN}mers.kmer_distrib"; do
	[ -s "${KRAKEN2_DB}/$f" ] && ok "Kraken2: $f" || bad "Kraken2: ${KRAKEN2_DB}/$f missing"
done
[ -s "${METAPHLAN_DB_DIR}/${METAPHLAN_INDEX}.pkl" ] && ok "MetaPhlAn database: $METAPHLAN_INDEX" \
	|| note "MetaPhlAn database not installed yet; make_metaphlan_arrays.sh installs it"
if [ -s "${RANDOMDB_KRAKEN2_DB}/hash.k2d.md5" ]; then
	got=$(awk '{print $1; exit}' "${RANDOMDB_KRAKEN2_DB}/hash.k2d.md5")
	[ "$got" = "$RANDOMDB_HASH_MD5" ] && ok "Random-DNA database: recorded hash.k2d md5 $got" \
		|| bad "Random-DNA database: recorded hash.k2d md5 $got, config expects $RANDOMDB_HASH_MD5"
	if [ "$DO_MD5" = 1 ]; then
		got=$(md5sum "${RANDOMDB_KRAKEN2_DB}/hash.k2d" | cut -d' ' -f1)
		[ "$got" = "$RANDOMDB_HASH_MD5" ] && ok "Random-DNA database: hash.k2d md5 recomputed, matches" || bad "Random-DNA database: hash.k2d md5 recomputed as $got"
	fi
else
	note "Random-DNA database not found at $RANDOMDB_KRAKEN2_DB (step 9a: make_random_db.sh builds it)"
fi
[ -s "$RANDOMDB_MANIFEST" ] && ok "Random-DNA taxon split: ${RANDOMDB_MANIFEST#${CMDNA_ROOT}/}" || bad "missing $RANDOMDB_MANIFEST"
nbt=$(ls "${HOSTILE_CACHE_DIR}/${HOSTILE_INDEX_NAME}".*.bt2 2>/dev/null | wc -l)
[ "$nbt" -ge 6 ] && ok "Hostile index: $nbt ${HOSTILE_INDEX_NAME} .bt2 files" \
	|| note "Hostile index not in HOSTILE_CACHE_DIR yet ($nbt/6 files); Hostile downloads it on first run"

if [ "$DO_MD5" = 1 ]; then
	echo; echo "Database md5s ($MANIFEST)"
	while IFS=$'\t' read -r db file md5 req; do
		[[ "$db" == \#* || "$db" == database ]] && continue
		dir="$KRAKEN2_DB"; [ "$db" = hostile ] && dir="$HOSTILE_CACHE_DIR"
		if [ ! -f "$dir/$file" ]; then
			[ "$req" = yes ] && bad "$db $file missing" || note "$db $file missing"
			continue
		fi
		got=$(md5sum "$dir/$file" | cut -d' ' -f1)
		if [ "$got" = "$md5" ]; then ok "$db $file"
		elif [ "$req" = yes ]; then bad "$db $file md5 $got, expected $md5"
		else note "$db $file md5 $got, expected $md5"; fi
	done < "$MANIFEST"
else
	echo "        (md5s not checked; run with --md5 once per new database copy)"
fi

# ---------------------------------------------------------------- reference data
echo; echo "Reference data (reference/)"
if [ -s "${TCGA_DIR}/SHA256SUMS" ]; then
	if (cd "$TCGA_DIR" && { command -v sha256sum >/dev/null && sha256sum -c --quiet SHA256SUMS || shasum -a 256 -c --quiet SHA256SUMS; } >/dev/null 2>&1); then
		ok "TCGA tables match reference/tcga/SHA256SUMS"
	else
		bad "TCGA tables missing or changed (cd $TCGA_DIR && sha256sum -c SHA256SUMS)"
	fi
else
	bad "reference/tcga/SHA256SUMS not found"
fi

# ---------------------------------------------------------------- summary + provenance
echo
echo "Result: $fail failure(s), $warn warning(s)"
if mkdir -p "$LOG_PROVENANCE" 2>/dev/null && [ -w "$LOG_PROVENANCE" ]; then
	snap="${LOG_PROVENANCE}/config_check_$(date +%Y%m%d_%H%M%S).txt"
	{
		echo "# cmDNA config snapshot $(date '+%F %T') on $(hostname); $fail failure(s), $warn warning(s)"
		env | grep -E '^(PIPELINE_|TRIM|HOSTILE|KRAKEN2|BRACKEN|SHUFFLE|GCPOWER|GC_TABLE|SYNTH|JAVA_|RANDOMDB|METAPHLAN|TCGA_|READ_LENGTH|SAMPLE_SHEET|RAW_FASTQ_DIR|OUT_ROOT|DB_ROOT|LOG_ROOT|CMDNA_ROOT)' | sort
	} > "$snap"
	echo "Snapshot: $snap"
fi
[ "$fail" -eq 0 ]
