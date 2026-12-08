#!/bin/bash -l
# Step 4 array task: Bracken on one sample's Kraken2 report, at each level in BRACKEN_LEVELS.
# Submitted by make_bracken_arrays.sh only.
: "${CMDNA_CONFIG:?run_bracken.sh is submitted by make_bracken_arrays.sh, not directly}"
source "$(dirname "$CMDNA_CONFIG")/../scripts/preprocessing/lib.sh"
START=$(date +%s)
cmdna_task_sample

cmdna_conda && cmdna_activate "$BRACKEN_ENV" || exit 1
echo "bracken $(conda list '^bracken$' | awk '$1=="bracken"{print $2}')  ($(command -v bracken))"

report="${KRAKEN2_OUT_DIR}/${sample}.report.txt"
echo "Read set: $CMDNA_SET"
echo "Kraken2 report: $report"
echo "Read length: $BRACKEN_READ_LEN  (database${BRACKEN_READ_LEN}mers.kmer_distrib); threshold: Bracken default"

for L in $BRACKEN_LEVELS; do
	mkdir -p "${BRACKEN_OUT_DIR}/${L}"
	# -r is passed explicitly; -t is left to Bracken's default (0 for `bracken` 2.9, see the config).
	# -w keeps Bracken's kraken-style report out of the Kraken2 folder (it doesn't change the .bracken file).
	bracken -d "$KRAKEN2_DB" -i "$report" \
		-o "${BRACKEN_OUT_DIR}/${L}/${sample}.bracken" \
		-w "${BRACKEN_OUT_DIR}/${L}/${sample}.bracken_report.txt" \
		-r "$BRACKEN_READ_LEN" -l "$L"
	status=$?
	if [ $status -ne 0 ] || [ ! -s "${BRACKEN_OUT_DIR}/${L}/${sample}.bracken" ]; then
		echo "Error: bracken failed for $sample at level $L (status $status)"; exit 1
	fi
	echo "Level $L: $(( $(wc -l < "${BRACKEN_OUT_DIR}/${L}/${sample}.bracken") - 1 )) taxa"
done
echo "Done: $sample in $(cmdna_elapsed "$START")"
echo "Beam me up, Scotty!"
