#!/bin/bash
# =============================================================================
# Shared helpers for the preprocessing scripts. Sourced by every make_* and run_* script.
# Loads config/pipeline.conf.sh (which loads config/paths.conf.sh).
#
#   make_* scripts (run with bash on a login node) find the config next to this repo.
#   run_*  scripts (SLURM array tasks) get its path in CMDNA_CONFIG, exported by make_*.
# =============================================================================

if [ -z "$CMDNA_CONFIG" ]; then
	_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
	CMDNA_CONFIG="$(cd "${_here}/../../config" 2>/dev/null && pwd)/pipeline.conf.sh"
fi
if [ ! -s "$CMDNA_CONFIG" ]; then
	echo "Error: config not found ($CMDNA_CONFIG)" >&2
	exit 1
fi
export CMDNA_CONFIG
source "$CMDNA_CONFIG"

# Which reads Kraken2 and Bracken run on. make_kraken/make_bracken_arrays.sh --shuffled set
# CMDNA_SET=shuffled (and pass it to their array tasks), so both read sets go through the
# same scripts and settings and differ only in these folders.
cmdna_use_set() {
	export CMDNA_SET="${1:-unshuffled}"
	case "$CMDNA_SET" in
		unshuffled)
			CLASSIFY_IN_DIR="$HOSTILE_DIR"; CLASSIFY_IN_TAG="clean"
			KRAKEN2_OUT_DIR="$KRAKEN2_DIR"; BRACKEN_OUT_DIR="$BRACKEN_DIR"
			LOG_K="$LOG_KRAKEN2"; LOG_B="$LOG_BRACKEN"; SET_SUFFIX="" ;;
		shuffled)
			CLASSIFY_IN_DIR="$SHUFFLE_READS_DIR"; CLASSIFY_IN_TAG="shuffled"
			KRAKEN2_OUT_DIR="$KRAKEN2_SHUF_DIR"; BRACKEN_OUT_DIR="$BRACKEN_SHUF_DIR"
			LOG_K="$LOG_KRAKEN2_SHUF"; LOG_B="$LOG_BRACKEN_SHUF"; SET_SUFFIX="_shuf" ;;
		*) echo "Error: unknown read set '$CMDNA_SET' (unshuffled or shuffled)" >&2; exit 1 ;;
	esac
}
cmdna_use_set "$CMDNA_SET"

# load conda's shell functions (once)
cmdna_conda() {
	command -v conda >/dev/null 2>&1 || module load anaconda3 2>/dev/null || module load anaconda 2>/dev/null
	command -v conda >/dev/null 2>&1 || { echo "Error: conda not found" >&2; return 1; }
	source "$(conda info --base)/etc/profile.d/conda.sh"
}

# cmdna_require_pkg <env> <package> <version>: fail unless env has exactly that version
cmdna_require_pkg() {
	local got
	got=$(conda list -n "$1" "^$2\$" 2>/dev/null | awk -v p="$2" '$1==p{print $2}')
	if [ "$got" != "$3" ]; then
		echo "Error: conda env $1 has $2 '${got:-not installed}', config requires $3" >&2
		echo "       (build it from config/envs/; see config/README.md)" >&2
		return 1
	fi
	echo "	$1: $2 $got"
}

# cmdna_array_spec [spec]: SLURM --array value; default = every sample in samples.tsv.
# Pass e.g. "3,7,12" to rerun only those tasks (0-based rows of samples.tsv).
cmdna_array_spec() { echo "${1:-0-$(( $(cmdna_n_samples) - 1 ))}"; }

# options shared by every sbatch call
cmdna_sbatch_common() {
	local a=(--partition="$SLURM_PARTITION" --nodes=1 --export=ALL,CMDNA_CONFIG="$CMDNA_CONFIG",CMDNA_SET="$CMDNA_SET")
	[ -n "$SLURM_ACCOUNT" ] && a+=(--account="$SLURM_ACCOUNT")
	printf '%s\n' "${a[@]}"
}

# run_* scripts: refuse to run outside a make_*-submitted array task; set sample, r1, r2
cmdna_task_sample() {
	if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
		echo "Error: $(basename "$0") is an array task; submit it with its make_*.sh script" >&2
		exit 1
	fi
	IFS=$'\t' read -r sample r1 r2 <<< "$(cmdna_sample_row "$SLURM_ARRAY_TASK_ID")"
	if [ -z "$sample" ]; then
		echo "Error: no row for task $SLURM_ARRAY_TASK_ID in $SAMPLE_SHEET" >&2
		exit 1
	fi
	echo "Sample: $sample  (task $SLURM_ARRAY_TASK_ID, job ${SLURM_ARRAY_JOB_ID}, host $(hostname))"
	echo "Config: $CMDNA_CONFIG  (version $PIPELINE_CONFIG_VERSION)"
}

# record the effective settings for a stage: cmdna_snapshot <log dir> <stage>
cmdna_snapshot() {
	mkdir -p "$1"
	{
		echo "# $2 submitted $(date '+%F %T') by $(whoami) on $(hostname)"
		echo "# repo commit: $(git -C "$CMDNA_ROOT" rev-parse --short HEAD 2>/dev/null || echo unknown)$(git -C "$CMDNA_ROOT" diff --quiet 2>/dev/null || echo ' (uncommitted changes)')"
		echo "CMDNA_SET=$CMDNA_SET"
		env | grep -E '^(PIPELINE_|TRIM|HOSTILE|KRAKEN2|BRACKEN|SHUFFLE|SAMPLE_SHEET|RAW_FASTQ_DIR|OUT_ROOT|DB_ROOT)' | sort
	} > "$1/$2_settings_$(date +%Y%m%d_%H%M%S).txt"
}

# make_* scripts submitted with sbatch: move this job's log from the submit folder
# (#SBATCH --output can't read the config) into the step's log folder.
#   cmdna_make_log <log dir> <name>
cmdna_make_log() {
	[ -n "$CMDNA_BATCH" ] || return 0
	local orig new="$1/$2_${SLURM_JOB_ID}.out"
	orig=$(scontrol show job "$SLURM_JOB_ID" 2>/dev/null | awk '/StdOut=/{sub(/.*StdOut=/,""); print $1; exit}')
	mkdir -p "$1"
	[ -f "$orig" ] && cat "$orig" > "$new"
	exec >> "$new" 2>&1
	[ -f "$orig" ] && [ "$orig" != "$new" ] && rm -f "$orig"
	echo "(log moved here from ${orig:-the submit folder})"
}

cmdna_elapsed() { local s=$(( $(date +%s) - $1 )); echo "$((s/3600))h $(((s%3600)/60))m $((s%60))s"; }
