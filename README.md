# cmDNA

A reproducible pipeline for the USC circulating microbial DNA (cmDNA) study. It takes
40 paired-end blood samples from raw reads through trimming, host read removal,
taxonomic classification and abundance estimation, then builds the count tables and figures.

```
raw FASTQ → Trimmomatic 0.39 → Hostile 2.0.0 → Kraken2 2.1.3 → Bracken 2.9 → count tables → figures
                                             └→ per-base shuffled control ─┘
```

| Folder | Contents |
|---|---|
| `config/` | Software versions, databases, parameters, sample sheet, paths. **Start here:** [`config/README.md`](config/README.md) |
| `scripts/preprocessing/` | SLURM scripts for trimming, host removal, Kraken2 and Bracken |
| `scripts/figure_generation/` | Count tables and manuscript figures |
| `scripts/tests/` | Checks on outputs and tables |
| `figures/` | Rendered figures |
| `documents/` | Methods text, reports, notes |
| `data/` | Small derived tables (not tracked by git by default) |
| `logs/` | SLURM logs and provenance snapshots (not tracked by git) |

## Quick start

1. Fill in `config/paths.conf.sh`.
2. Follow setup steps 2–5 in `config/README.md` (adapters, conda environments, databases).
3. Run `bash config/check_config.sh`. It must pass before any pipeline run.
4. Run the preprocessing steps in order from `scripts/preprocessing/`, each once the
   previous step's array has finished. Each script checks its inputs and environment, then
   submits its own SLURM array. Submit it with `sbatch` (or run it with `bash` on a login node).

| Step | Command | Output (under `OUT_ROOT`) |
|---|---|---|
| 1. Trimming | `sbatch make_trim_arrays.sh` | `01_trimmed/<sample>.trimmed_{1P,2P,1U,2U}.fastq.gz` |
| 2. Host removal | `sbatch make_hostile_arrays.sh` | `02_host_removed/<sample>.clean_{1,2}.fastq.gz`, `.hostile.json` |
| 3. Kraken2 | `sbatch make_kraken_arrays.sh` | `03_kraken2/<sample>.report.txt`, `.output.txt.gz` |
| 4. Bracken | `sbatch make_bracken_arrays.sh` | `04_bracken/G/<sample>.bracken`, `04_bracken/G_bracken_combined.tsv` |
| 5. Shuffled control | `sbatch make_shuffle_arrays.sh` | `05_shuffled/reads/<sample>.shuffled_{1,2}.fastq.gz` |
| 5b. Kraken2, shuffled | `sbatch make_kraken_arrays.sh --shuffled` | `05_shuffled/kraken2/<sample>.report.txt` |
| 5c. Bracken, shuffled | `sbatch make_bracken_arrays.sh --shuffled` | `05_shuffled/bracken/G/<sample>.bracken`, `05_shuffled/bracken/G_bracken_combined.tsv` |

Step 5 can start as soon as step 2 has finished. It shuffles the order of bases within each
host-removed read (`shuffle_reads.py`: seeded, keeps read order and R1/R2 pairing). Steps
5b/5c run the same Kraken2/Bracken scripts and settings as steps 3/4 on the shuffled reads.
`python scripts/tests/test_shuffle_reads.py` checks the shuffler.

Every script reads its settings from `config/` and takes an optional list of sample rows to
rerun (0-based rows of `config/samples.tsv`), e.g. `sbatch make_kraken_arrays.sh 3,7`.
A submitted script's own log starts in the folder you submitted from, then moves to the
step's log folder (e.g. `logs/03_kraken2/make_kraken_<jobid>.out`) once the config is loaded.
Logs go to `logs/01_trim` … `logs/05_shuffle`, with a settings snapshot for every submission.
