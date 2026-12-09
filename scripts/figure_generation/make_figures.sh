#!/bin/bash
#SBATCH --job-name=make_figures
#SBATCH --partition=shared
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=1:00:00
#SBATCH --output=make_figures_%j.out
# =============================================================================
# Figure generation: run UNCC's figure scripts (migrated from daisy-cmdna-verification) on the
# pipeline outputs. Every Bracken input is the run's G_bracken_combined.tsv, written by
# Bracken's combine_bracken_outputs.py; nothing re-combines per-sample files. See README.md.
#
#   bash   make_figures.sh                  # inputs + all figures (a few minutes)
#   sbatch make_figures.sh                  # same, as a job; log: logs/figures/
#   bash   make_figures.sh --inputs-only    # just OUT_ROOT/figure_inputs/
#   bash   make_figures.sh --figures-only   # reuse existing figure_inputs/
#
# Needs: steps 4, 5 (Bracken), 7 (gc_shuffles_long), 8 (synthetic Bracken + synthetic_vs_tcga),
#        9b (random-DB Bracken), 10 (MetaPhlAn profiles, for Tables 2-3);
#        reference/{tcga,random_db,kraken2,sample_categories.txt,table2_categories.tsv}.
# Inputs:  OUT_ROOT/figure_inputs/  genus_kmers.tsv, fig_7C_table.tsv,
#          per_cancer_statistics_fdr.csv, TCGA S8/S9 (links, for fig3.py)
# Figures: FIGURE_DIR/figN.png  (script figN.py = manuscript Figure N; README.md has the map)
# Tables:  FIGURE_DIR/table{1,2,3}.tsv + table2_assignments.tsv  (tables.py)
# =============================================================================
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ ! -s "$HERE/../preprocessing/lib.sh" ] && [ -n "$SLURM_JOB_ID" ]; then
	cmd=$(scontrol show job "$SLURM_JOB_ID" | awk '/Command=/{sub(/.*Command=/,""); print $1; exit}')
	[[ "$cmd" == /* ]] || cmd="${SLURM_SUBMIT_DIR}/${cmd}"
	HERE="$(cd "$(dirname "$cmd")" && pwd)"
	export CMDNA_BATCH=1
fi
source "$HERE/../preprocessing/lib.sh" || exit 1
LOG_FIGURES="${LOG_ROOT}/figures"
cmdna_make_log "$LOG_FIGURES" make_figures
START=$(date +%s)

DO_INPUTS=1; DO_FIGS=1
case "$1" in
	--inputs-only)  DO_FIGS=0 ;;
	--figures-only) DO_INPUTS=0 ;;
	"") ;;
	*) echo "Usage: make_figures.sh [--inputs-only | --figures-only]"; exit 1 ;;
esac

FIG_IN="${OUT_ROOT}/figure_inputs"
INSPECT="${CMDNA_ROOT}/reference/kraken2/k2_standard_20251015.inspect.txt"
UNS_COMBINED="${BRACKEN_DIR}/G_bracken_combined.tsv"            # step 4
SHUF_COMBINED="${BRACKEN_SHUF_DIR}/G_bracken_combined.tsv"      # step 5
SYNTH_COMBINED="${SYNTH_DIR}/bracken/G_bracken_combined.tsv"    # step 8
RDB_COMBINED="${RANDOMDB_OUT_DIR}/bracken/G_bracken_combined.tsv"  # step 9b
export OUT_ROOT FIGURE_DIR          # read by paths.py, synth_data.py and fig8.py
export DAISY_DATA="$FIG_IN" DAISY_OUT="$FIGURE_DIR" SYNTH_OUT="$FIGURE_DIR"
export DAISY_UNS="$UNS_COMBINED" DAISY_SHUF="$SHUF_COMBINED"   # read by paths.py
export SYNTH_BRACKEN="$RDB_COMBINED"                           # read by synth_data.py
export MPLBACKEND=Agg

echo "Figure generation  (config version $PIPELINE_CONFIG_VERSION, host $(hostname))"
echo "	Inputs:  $FIG_IN"
echo "	Figures: $FIGURE_DIR"
cmdna_conda && cmdna_activate "$ANALYSIS_ENV" || exit 1
echo "	$ANALYSIS_ENV: python $(python -c 'import sys; print(sys.version.split()[0])'), $(python -c 'import numpy, pandas, scipy, matplotlib as m; print(f"numpy {numpy.__version__}, pandas {pandas.__version__}, scipy {scipy.__version__}, matplotlib {m.__version__}")')"
mkdir -p "$FIG_IN" "$FIGURE_DIR" "$LOG_FIGURES"
cmdna_snapshot "$LOG_FIGURES" figures
fail=0
run() { echo; echo "[$(date '+%T')] $*"; "$@" || { echo "  FAILED: $*"; fail=$((fail+1)); }; }
need() { [ -e "$1" ] || { echo "Error: missing $1 ($2)"; exit 1; }; }

if [ "$DO_INPUTS" = 1 ]; then
	echo; echo "== Building figure inputs"
	need "$UNS_COMBINED"         "step 4"
	need "$SHUF_COMBINED"        "step 5, make_bracken_arrays.sh --shuffled"
	need "$INSPECT"              "copy of k2_standard_20251015/inspect.txt"
	need "$SYNTH_STATS"          "step 8, make_bracken_arrays.sh --synthetic"
	(cd "${CMDNA_ROOT}/reference/tcga" && sha256sum -c --quiet SHA256SUMS) || { echo "Error: TCGA tables differ from SHA256SUMS"; exit 1; }
	(cd "${CMDNA_ROOT}/reference/kraken2" && sha256sum -c --quiet SHA256SUMS) || { echo "Error: inspect.txt differs from reference/kraken2/SHA256SUMS"; exit 1; }

	run python "$HERE/build_outlier_table.py" --unshuffled "$UNS_COMBINED" \
		--shuffled "$SHUF_COMBINED" --output "$FIG_IN/fig_7C_table.tsv"

	# genus rows of kraken2-inspect: clade minimizers (column 2), as in UNCC's genus_kmers.tsv
	awk -F'\t' 'BEGIN{OFS="\t"; print "genus","kmer_count_standard_db"}
	            $4=="G"{n=$6; sub(/^ +/,"",n); print n,$2}' "$INSPECT" > "$FIG_IN/genus_kmers.tsv"
	echo "wrote $FIG_IN/genus_kmers.tsv ($(($(wc -l < "$FIG_IN/genus_kmers.tsv") - 1)) genera)"

	# fig6.py reads the per-cancer statistics as CSV; synthetic_vs_tcga.py writes TSV (values copied as text)
	python -c 'import csv,sys; csv.writer(open(sys.argv[2],"w",newline=""),lineterminator="\n").writerows(csv.reader(open(sys.argv[1]),delimiter="\t"))' \
		"$SYNTH_STATS" "$FIG_IN/per_cancer_statistics_fdr.csv" && echo "wrote $FIG_IN/per_cancer_statistics_fdr.csv"

	# fig3.py looks for the TCGA tables in --data
	for f in TableS8_T2T_KrakenUniq_BIO_Fullset.csv TableS9_metadata_KrakenUniq_BIO_Fullset.csv; do
		ln -sf "${TCGA_DIR}/$f" "$FIG_IN/$f"
	done
	(cd "$FIG_IN" && sha256sum fig_7C_table.tsv genus_kmers.tsv per_cancer_statistics_fdr.csv > SHA256SUMS) \
		&& cat "$FIG_IN/SHA256SUMS"
fi

if [ "$DO_FIGS" = 1 ]; then
	echo; echo "== Figures (script -> manuscript figure)"
	for f in "$UNS_COMBINED" "$SHUF_COMBINED" "$SYNTH_COMBINED" "$RDB_COMBINED" "$GCPOWER_LONG_TABLE" "$GC_TABLE"; do
		need "$f" "a Bracken combined table or the step 7 long table"
	done
	cd "$HERE" || exit 1
	run python fig1.py                                                     # Figure 1
	run python fig2.py                                                     # Figure 2
	run python fig3.py --data "$FIG_IN" --shuffled "$SHUF_COMBINED" --output "$FIGURE_DIR/fig3.png" \
		--summary "$FIGURE_DIR/fig3_summary.tsv"                           # Figure 3
	run python fig4.py                                                     # Figure 4
	run python fig5.py                                                     # Figure 5 (Table 2 genera)
	run python fig6.py --statistics "$FIG_IN/per_cancer_statistics_fdr.csv" --bracken "$SYNTH_COMBINED" \
		--table-s8 "${TCGA_DIR}/TableS8_T2T_KrakenUniq_BIO_Fullset.csv" \
		--table-s9 "${TCGA_DIR}/TableS9_metadata_KrakenUniq_BIO_Fullset.csv" \
		--output "$FIGURE_DIR/fig6.png" --summary "$FIGURE_DIR/fig6_summary.tsv"   # Figure 6
	run python fig7.py --input "$GCPOWER_LONG_TABLE" --gc-table "$GC_TABLE" --output "$FIGURE_DIR/fig7.png" \
		--summary "$FIGURE_DIR/fig7_summary.tsv"                           # Figure 7
	run python fig8.py --input "$GCPOWER_LONG_TABLE" --gc-table "$GC_TABLE" --outdir "$FIGURE_DIR"   # Figure 8
	run python fig9.py                                                     # Figure 9
	need "$METAPHLAN_DIR" "step 10, MetaPhlAn profiles"
	run python tables.py --mpa "$METAPHLAN_DIR" --outdir "$FIGURE_DIR"     # Tables 1-3
fi

echo; echo "$fail step(s) failed. Done in $(cmdna_elapsed "$START")"
ls -la "$FIGURE_DIR"
[ "$fail" -eq 0 ] && echo "Beam me up, Scotty!"
[ "$fail" -eq 0 ]
