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
