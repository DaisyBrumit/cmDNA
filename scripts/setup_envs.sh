#!/bin/bash
# =============================================================================
# Creates and checks the conda environments the cmDNA pipeline uses, one per tool,
# from config/envs/. Run it on a login node after cloning the repo, and again whenever
# config/envs/ changes. Safe to re-run: existing environments are left alone.
#
#   bash scripts/setup_envs.sh                     # create any missing envs, then check all
#   bash scripts/setup_envs.sh kraken2 bracken analysis   # only these (name or prefix; java for step 8)
#   bash scripts/setup_envs.sh --check             # check only, create nothing
#   bash scripts/setup_envs.sh --lock              # also write lockfiles for envs without one
#
# For each env it builds from config/envs/locks/<env>.linux-64.explicit.txt if that exists
# (exactly the same packages as before), otherwise from config/envs/<env>.yml.
# The check compares each env with the versions pinned in config/pipeline.conf.sh and
# with its lockfile. Exit status 0 = every selected env is present and correct.
#
# After --lock, commit the new files in config/envs/locks/ so others get the same packages.
# =============================================================================

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/../config/pipeline.conf.sh" || exit 1
ENV_DIR="${CONFIG_DIR}/envs"
LOCK_DIR="${ENV_DIR}/locks"

DO_CREATE=1; DO_LOCK=0; WANT=()
for a in "$@"; do
	case "$a" in
		--check) DO_CREATE=0 ;;
		--lock)  DO_LOCK=1 ;;
		-h|--help) sed -n '2,19p' "$0"; exit 0 ;;
		-*) echo "Unknown option $a (see --help)"; exit 1 ;;
		*) WANT+=("$a") ;;
	esac
done

# env name -> spec file stem (config/envs/<stem>.yml, locks/<stem>.linux-64.explicit.txt)
ALL_ENVS=("$TRIMMOMATIC_ENV" "$HOSTILE_ENV" "$KRAKEN2_ENV" "$BRACKEN_ENV" "$ANALYSIS_ENV" "$JAVA_ENV" "$METAPHLAN_ENV")
stem() { echo "${1#cmdna-}"; }

# pinned package versions each env must have ("package=version"; python: major.minor)
pins() {
	case "$1" in
		"$TRIMMOMATIC_ENV") echo "trimmomatic=$TRIMMOMATIC_VERSION" ;;
		"$HOSTILE_ENV")     echo "hostile=$HOSTILE_VERSION bowtie2=$HOSTILE_BOWTIE2_VERSION" ;;
		"$KRAKEN2_ENV")     echo "kraken2=$KRAKEN2_VERSION" ;;
		"$BRACKEN_ENV")     echo "bracken=$BRACKEN_VERSION" ;;
		"$JAVA_ENV")        echo "openjdk=$JAVA_MAJOR_VERSION" ;;
		"$METAPHLAN_ENV")   echo "metaphlan=$METAPHLAN_VERSION" ;;
		"$ANALYSIS_ENV")    echo "python=$(awk -F= '/- python=/{print $2}' "${ENV_DIR}/analysis.yml") numpy= pandas= scipy= matplotlib=" ;;
	esac
}

# select envs
SELECTED=()
if [ ${#WANT[@]} -eq 0 ]; then
	SELECTED=("${ALL_ENVS[@]}")
else
	for w in "${WANT[@]}"; do
		hit=""
		for e in "${ALL_ENVS[@]}"; do [[ "$e" == "$w" || "$(stem "$e")" == "$w"* ]] && hit="$e"; done
		[ -n "$hit" ] || { echo "No pipeline env matches '$w' (envs: ${ALL_ENVS[*]})"; exit 1; }
		SELECTED+=("$hit")
	done
fi

# conda
command -v conda >/dev/null 2>&1 || module load anaconda3 2>/dev/null || module load anaconda 2>/dev/null
command -v conda >/dev/null 2>&1 || { echo "Error: conda not found"; exit 1; }
source "$(conda info --base)/etc/profile.d/conda.sh"
SOLVER=conda; command -v mamba >/dev/null 2>&1 && SOLVER=mamba
PLATFORM=$(conda info --json 2>/dev/null | python3 -c 'import json,sys; print(json.load(sys.stdin).get("platform",""))' 2>/dev/null)
have_env() { conda env list | awk '{print $1}' | grep -qx "$1"; }
pkg_ver()  { conda list -n "$1" "^$2\$" 2>/dev/null | awk -v p="$2" '$1==p{print $2}'; }
# package URLs only, sorted, so two explicit lists can be compared
explicit_set() { grep -E '^https?://' "$1" | sed 's/#.*//' | sort; }

echo "cmDNA conda environments  ($(date '+%F %T'), $(hostname), platform ${PLATFORM:-unknown}, solver $SOLVER)"
echo "config version ${PIPELINE_CONFIG_VERSION}"

# ---------------------------------------------------------------- create
if [ "$DO_CREATE" = 1 ]; then
	echo; echo "Creating missing environments"
	for e in "${SELECTED[@]}"; do
		s=$(stem "$e"); yml="${ENV_DIR}/${s}.yml"; lock="${LOCK_DIR}/${s}.linux-64.explicit.txt"
		if have_env "$e"; then echo "  exists    $e"; continue; fi
		if [ -s "$lock" ] && [ "$PLATFORM" = "linux-64" ]; then
			echo "  creating  $e from lockfile ${lock#${CONFIG_DIR}/}"
			conda create -y -n "$e" --file "$lock" || { echo "  FAILED to create $e"; continue; }
		else
			[ -s "$lock" ] && echo "  note: lockfile is linux-64 but this machine is ${PLATFORM:-unknown}; using the yml"
			[ -s "$yml" ] || { echo "  FAILED: no spec for $e (${yml#${CONFIG_DIR}/})"; continue; }
			echo "  creating  $e from ${yml#${CONFIG_DIR}/}"
			$SOLVER env create -f "$yml" || { echo "  FAILED to create $e"; continue; }
		fi
	done
fi

# ---------------------------------------------------------------- check
echo; echo "Checking environments against config/pipeline.conf.sh"
fail=0; nolock=()
for e in "${SELECTED[@]}"; do
	s=$(stem "$e"); lock="${LOCK_DIR}/${s}.linux-64.explicit.txt"
	if ! have_env "$e"; then echo "  FAIL  $e: not installed"; fail=$((fail+1)); continue; fi
	line=""; bad=0
	for p in $(pins "$e"); do
		pkg="${p%%=*}"; want="${p#*=}"; got=$(pkg_ver "$e" "$pkg")
		if [ -z "$got" ]; then bad=1; line+=" $pkg=MISSING"
		elif [ -n "$want" ] && [ "$got" != "$want" ] && [[ "$got" != "$want".* ]]; then bad=1; line+=" $pkg=$got(want $want)"
		else line+=" $pkg $got"; fi
	done
	if [ -s "$lock" ]; then
		if diff -q <(explicit_set "$lock") <(conda list -n "$e" --explicit | explicit_set /dev/stdin) >/dev/null; then
			line+="; matches lockfile"
		else
			line+="; DIFFERS from lockfile"; bad=1
		fi
	else
		line+="; no lockfile yet"; nolock+=("$e")
	fi
	if [ "$bad" = 1 ]; then echo "  FAIL  $e:$line"; fail=$((fail+1)); else echo "  OK    $e:$line"; fi
done

# ---------------------------------------------------------------- lock
if [ "$DO_LOCK" = 1 ] && [ ${#nolock[@]} -gt 0 ]; then
	echo; echo "Writing lockfiles"
	mkdir -p "$LOCK_DIR"
	for e in "${nolock[@]}"; do
		out="${LOCK_DIR}/$(stem "$e").linux-64.explicit.txt"
		if [ "$PLATFORM" != "linux-64" ]; then echo "  skipped $e: lockfiles are for linux-64 (this is ${PLATFORM:-unknown})"; continue; fi
		conda list -n "$e" --explicit > "$out" && echo "  wrote ${out#${CMDNA_ROOT}/}"
	done
	echo "  Commit them:  git add config/envs/locks && git commit -m 'Add conda lockfiles' && git push"
elif [ ${#nolock[@]} -gt 0 ]; then
	echo; echo "No lockfile yet for: ${nolock[*]}"
	echo "  Run again with --lock to write them (then commit config/envs/locks/)."
fi

echo
if [ "$fail" -eq 0 ]; then
	echo "All ${#SELECTED[@]} environment(s) OK."
else
	echo "$fail environment(s) need attention (see FAIL lines)."
	echo "  A wrong version or a lockfile mismatch usually means the env was built differently;"
	echo "  remove it (conda env remove -n <env>) and run this script again."
fi
[ "$fail" -eq 0 ]
