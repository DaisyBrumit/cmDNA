# Figure generation

UNCC's figure scripts, migrated from `daisy-cmdna-verification/` (July 2026). The analyses are
untouched. The only changes are paths, and reading every Bracken input from the run's
`G_bracken_combined.tsv`, the table Bracken's own `combine_bracken_outputs.py` writes in each
pipeline run. Per-sample Bracken files are never re-combined. Run everything with:

```bash
cd scripts/figure_generation
bash make_figures.sh        # or: sbatch make_figures.sh   (log: logs/figures/)
```

`make_figures.sh` builds the few remaining inputs in `OUT_ROOT/figure_inputs/`, then writes
every figure to `FIGURE_DIR` (both set in `config/paths.conf.sh`). Use
`--inputs-only` or `--figures-only` to run one half.

**Before running:** steps 4, 5, 7, 8 (including `make_bracken_arrays.sh --synthetic`) and 9b
must be finished.

## Script → manuscript figure

Scripts are numbered by the figure they make in the NatureComms reference figures
(`documents/NatureComms_Reference_figures.docx`): `figN.py` writes `figN.png`. UNCC's July
draft numbered every data figure one higher; their names are in the last column.

| Script | Manuscript | Inputs | UNCC's name |
|---|---|---|---|
| `fig1.py` | Figure 1, unshuffled reads | `04_bracken/G_bracken_combined.tsv`, sample categories, TCGA S8/S9 | fig2.py |
| `fig2.py` | Figure 2, shuffled reads | `05_shuffled/bracken/G_bracken_combined.tsv`, sample categories, TCGA S8/S9 | fig3.py |
| `fig3.py` | Figure 3, shuffled vs TCGA cohorts | `05_shuffled/bracken/G_bracken_combined.tsv`, TCGA S8/S9 | fig4.py |
| `fig4.py` | Figure 4, genus k-mers vs counts | both combined tables above, `genus_kmers.tsv`, TCGA S8 | fig5.py |
| `fig5.py` | Figure 5 (and the Table 2 genera) | `fig_7C_table.tsv` (from both combined tables) | fig6.py |
| `fig6.py` | Figure 6, synthetic reads vs TCGA | `08_synthetic/bracken/G_bracken_combined.tsv`, per-cancer statistics, TCGA S8/S9 | fig7.py |
| `fig7.py` | Figure 7, GC-shuffle spread | `06_tables/gc_shuffles_long.tsv.gz` (from `07_gc_shuffles/bracken/G_bracken_combined.tsv`) | fig8.py |
| `fig8.py` | Figure 8, GC-shuffle p-values | same | fig9.py |
| `fig9.py` | Figure 9 A–C, random-DNA database | `09_random_db/bracken/G_bracken_combined.tsv`, sample categories, `reference/random_db/taxon_manifest.tsv` | fig2_synth.py (A–B) + fig5_synth.py (C) |

Figure 10 (study design) is artwork.

## Tables 1–3 (`tables.py`)

`tables.py` writes `table1.tsv`, `table2.tsv` and `table3.tsv` to `FIGURE_DIR`, plus
`table2_assignments.tsv` (each outlier genus with its category and mean reads/sample).
`make_figures.sh` runs it after the figures.

| Table | Inputs | Method |
|---|---|---|
| Table 1 | both combined tables, sample categories, TCGA S8/S9 | Pearson r of each group's pooled counts (Homo dropped) with pooled TCGA-LUAD, on log10(count + 1) over the 282 shared genera. Same as `fig1.py` panel C. |
| Table 2 | `fig_7C_table.tsv`, unshuffled table, MetaPhlAn profiles, `reference/table2_categories.tsv` | The outliers, in UNCC's filter order: Homo → contaminant list → control-enriched list → < 100 mean reads/sample → candidate. Mean reads per sample over all libraries. "Corroborated" = non-zero in at least one MetaPhlAn profile. |
| Table 3 | MetaPhlAn profiles (`METAPHLAN_DIR/*_profile.txt`), unshuffled table | Every genus-level MetaPhlAn row that is non-zero in at least one sample, with non-zero sample counts under MetaPhlAn and Kraken2/Bracken. |

**Table 2 categories.** The contaminant and control-enriched lists are author judgement. They
are kept in `reference/table2_categories.tsv`, copied from UNCC's July 2026 Table 2. Host, low
abundance and candidate are assigned by rule. Any genus that ends up a candidate without being
listed as one is printed as `REVIEW:` in the log, so new outliers get an author decision. Edit
the file to recategorize.

**Check.** Run on UNCC's count tables, outlier table and MetaPhlAn profiles, `tables.py`
reproduces UNCC's Tables 1–3 exactly: all 18 Table 1 values, every Table 2 category, count and
corroboration, and all 13 Table 3 rows.

## What changed from UNCC's copies

| File | Change |
|---|---|
| `fig1.py`, `fig2.py`, `fig4.py` | The count-table loader is now a one-line call to `bracken_combined.load()`, which reads a Bracken combined table. Input labels in `paths.require()` were renamed. |
| `fig3.py` | New `--shuffled` argument (the step 5 combined table) replaces reading `counts_genus_shuffled.tsv` from `--data`. |
| `fig6.py` | `--bracken` takes the step 8 combined table, read with `bracken_combined.frame()`. |
| `synth_data.py` | Default paths. Sample names drop the `.bracken` suffix that `combine_bracken_outputs.py` adds, via `bracken_combined.sample_name()`. |
| `paths.py` | Default paths: `UNS` and `SHUF` are the step 4 and 5 combined tables, other inputs come from `OUT_ROOT/figure_inputs/`, sample categories and TCGA tables from `reference/`, and outputs go to `FIGURE_DIR`. Env overrides: `DAISY_UNS`, `DAISY_SHUF`, `DAISY_DATA`, `DAISY_OUT`, `DAISY_META`, `DAISY_TCGA`. |
| `fig8.py` | The two Windows default paths (`C:\daisyTestCodex_June15\...`) now point to `gc_shuffles_long.tsv.gz` and `FIGURE_DIR`; `import os` added for that. |
| Titles, legends, values (2026-12-08) | Matched to `documents/NatureComms_Reference_figures.docx`, with every label computed from the data. Statistics are unchanged (all summary TSVs byte-identical). `fig1.py` colors the 8 most abundant genera (it had UNCC's fixed list). `fig5.py` counts the outliers in its title (it had "23"). `fig6.py` has panel letters, a legend counting significant and non-significant cohorts, the reference's panel B title and axis labels, and no suptitle. `fig7.py` uses the reference panel titles, with each sample's GC read from `06_tables/gc_per_sample.tsv` (new `--gc-table`; it had "45.8%" and "48.4%"), plus y = x legends, the top genus labelled, and `log10(rel·c̄+1)` axis labels. `fig8.py` has three-line comparison titles, a "uniform null" legend, an n / p<0.05 / p<0.01 box and a line at p = 0.05. `fig9.py` replaces `fig9ab.py` and `fig9c.py` with one figure, panels A–C, as in the reference. |
| Script names | Renamed to the manuscript figure numbers (table above). Output files follow (`fig1.png` … `fig9.png`). The p-value figure's title now says "Fig. 8", not "Fig. 9". |
| `bracken_combined.py` (new) | Reads `G_bracken_combined.tsv`, using the `*_num` columns (Bracken's `new_est_reads`). It strips `_num` and `.bracken` from sample names, refuses duplicate genera or samples, and returns genera and samples in sorted order. |
| `build_count_tables.py` | Removed. The combined tables replace the count tables it built. |

The step 7 long table (`scripts/preprocessing/build_gc_shuffle_table.py`) is also built from
the step 7 combined table now. Its job runs after the combine job.

**Equivalence checks (2026-12-08).**
1. **Path-only migration.** On UNCC's packaged inputs, the path-only migration wrote
   byte-identical PNGs and summary TSVs to UNCC's copies (14 outputs).
2. **After the switch to combined tables, on UNCC's data.** UNCC's count tables were written
   out in Bracken's combined layout and run through the changed scripts. Figures 1–6 (`fig1.py`
   to `fig6.py`, with summaries) are byte-identical to UNCC's scripts.
3. **After the switch, on this pipeline's data.** All 16 outputs are byte-identical to the run
   from per-sample inputs, and so are `fig_7C_table.tsv` and the GC long table.

## Inputs built by `make_figures.sh`

- **`genus_kmers.tsv`** holds the genus rows (rank `G`) of
  `reference/kraken2/k2_standard_20251015.inspect.txt`, column 2 (clade minimizers). Built
  this way, it is byte-identical to UNCC's `genus_kmers.tsv`.
- **`fig_7C_table.tsv`** comes from `build_outlier_table.py`, run on the step 4 and 5 combined
  tables. UNCC shipped this table without a script, so the method was recovered from their
  table. From UNCC's counts, the script reproduces it with the same 3,048 genera, the same 23
  outliers, identical counts, and every other value within 5 × 10⁻¹³ relative. The method:
  1. keep genera with counts above zero in both tables;
  2. OLS of log10(unshuffled + 1) on log10(shuffled + 1);
  3. z = residual / SD(ddof 1), two-sided normal p;
  4. Benjamini–Hochberg;
  5. a genus is an outlier if q ≤ 0.05 and its residual is positive.

  Only the row order differs from UNCC's table, which could not be recovered. In `fig5.py`,
  row order only decides whether a label sits above or below its point.
- **`per_cancer_statistics_fdr.csv`** is `06_tables/synthetic_vs_tcga.tsv` rewritten as CSV,
  with values copied as text, because `fig6.py` reads CSV.
- **TCGA S8/S9** are linked into `figure_inputs/`, because `fig3.py` looks for them there.

## Values written into figures

Every number and sample label on the figures is computed from the inputs. The exceptions:
- None for the synthetic reads: Figure 6's "random GC=…" labels take the GC target from the
  synthetic sample's name (`SYNTH_NAME`, e.g. `random_gc0435` -> 0.435); `--synthetic-gc`
  overrides it.
- None for the GC-shuffle samples: `fig7.py` and `fig8.py` take the two samples from the long
  table (`GCPOWER_SAMPLES`, step 7) and call the lower-GC one "low" using `gc_per_sample.tsv`.
- `fig6.py` stops unless exactly 282 genera are shared with TCGA. That holds with the same
  database and Bracken `-t 0`.
