# cmDNA

A reproducible pipeline for the USC circulating microbial DNA (cmDNA) study. It takes
40 paired-end blood samples from raw reads through trimming, host read removal,
taxonomic classification and abundance estimation, plus two shuffled-read controls, GC
content, a synthetic-read GC control, a random-DNA reference database and MetaPhlAn.
Figures are made by `scripts/figure_generation/make_figures.sh` (see "Figures" below).

```
raw FASTQ → 1 Trimmomatic 0.39 → 2 Hostile 2.0.0 ─┬→ 3 Kraken2 2.1.3 → 4 Bracken 2.9      (real reads)
                                                   ├→ 5 shuffle → 5b Kraken2 → 5c Bracken  (shuffled control)
                                                   ├→ 6 GC content per sample
                                                   └→ 7 GC shuffles (2 samples × 20 seeds) → 7b Kraken2 → 7c Bracken
                                                   ├→ 9b Kraken2 vs random-DNA database (9a) → 9c Bracken
                                                   └→ 10 MetaPhlAn 4.2.2
8 synthetic reads at the low-GC sample's GC (no input needed) → 8b Kraken2 → 8c Bracken → comparison with TCGA
```

All software versions, databases and parameters are fixed in [`config/`](config/README.md).
Every script reads its settings from there and hard-codes nothing.

| Folder | Contents |
|---|---|
| `config/` | Versions, databases, parameters, sample sheet, site paths. Details: [`config/README.md`](config/README.md) |
| `scripts/preprocessing/` | SLURM scripts for steps 1–10 (`make_*` submits, `run_*` is one array task); `java/` holds UNCC's synthetic-read generator |
| `scripts/setup_envs.sh` | Creates and checks the conda environments |
| `scripts/tests/` | Tests for the shuffler, the GC tools, step 8 and the step 9 generator (with UNCC's results in `tests/data/`) |
| `scripts/figure_generation/` | Figure inputs and manuscript figures (UNCC's analyses; inputs are the Bracken combined tables) |
| `reference/` | TCGA genus counts and metadata (Sepich-Poore et al. 2024), the random-DNA database's taxon split ([`reference/README.md`](reference/README.md)) |
| `data/`, `logs/` | Outputs and SLURM logs (not tracked by git) |
| `figures/`, `documents/` | Rendered figures; methods text and notes |

---

## Part 1. One-time setup

Do this once per cluster (or once per new user).

**1. Clone the repository** to the folder that will hold the pipeline (this becomes `CMDNA_ROOT`):
```bash
git clone https://github.com/DaisyBrumit/cmDNA.git
cd cmDNA
```

**2. Set the site paths.** Edit `config/paths.conf.sh` and give every variable an absolute path:

| Variable | What it points to |
|---|---|
| `CMDNA_ROOT` | this clone |
| `RAW_FASTQ_DIR` | the raw paired FASTQs listed in `config/samples.tsv` |
| `OUT_ROOT` | where outputs go (`01_trimmed/` … `10_metaphlan/`) |
| `DB_ROOT` | where the databases live: Kraken2 standard, the random-DNA database (step 9), MetaPhlAn (step 10) |
| `HOSTILE_CACHE_DIR` | where the Hostile index lives (fetched automatically if missing) |
| `LOG_ROOT` | where logs go (default `CMDNA_ROOT/logs`) |

**3. Create the conda environments** (one per tool, at the pinned versions):
```bash
bash scripts/setup_envs.sh           # creates any that are missing, then checks them all
bash scripts/setup_envs.sh --check   # check only
```
This makes `cmdna-trimmomatic-0.39`, `cmdna-hostile-2.0.0`, `cmdna-kraken2-2.1.3`,
`cmdna-bracken-2.9`, `cmdna-analysis` (Python 3.11 for shuffling, GC, statistics and figures)
`cmdna-java-17` (step 8's read generator) and `cmdna-metaphlan-4.2.2` (step 10). The
first time an env is built, `bash scripts/setup_envs.sh --lock` writes its lockfile to
`config/envs/locks/`. Commit those so everyone else gets exactly the same packages.

**4. Download the Kraken2 database** (`k2_standard_20251015`, ~78 GB download, ~95 GB
unpacked). The commands are in [`config/README.md`](config/README.md#setting-up-on-a-new-cluster).
The Hostile index (`human-t2t-hla`) needs no manual step: step 2 fetches it if it's missing.

**5. Check the setup:**
```bash
bash config/check_config.sh                          # a few seconds; must report 0 failures
sbatch --wrap "bash config/check_config.sh --md5"    # once per new database copy (slow)
```
It checks paths, the 80 raw FASTQs, the adapter file, env versions, the databases and the
TCGA reference tables, and saves a snapshot in `logs/provenance/`.

---

## Part 2. Running the pipeline

### Before every run

```bash
cd "$CMDNA_ROOT" && git pull && git status    # the scripts you run should be a clean commit
bash config/check_config.sh
cd scripts/preprocessing                      # all step commands below are run from here
```
Each submission records the repo commit in its settings snapshot. "(uncommitted changes)"
there means the run can't be tied to an exact code version, so commit first.

### How every step works

- `sbatch make_<step>_arrays.sh` submits a small job. That job checks inputs and the conda
  env, then submits **one array task per sample**. (`bash make_<step>_arrays.sh` does the same
  from a login node.)
- **Wait for the whole array to finish before starting the next step.** Watch it with
  `squeue -u $USER`. Afterwards, `sacct -j <array job id> -X --format=JobID,State,Elapsed`
  should show every task `COMPLETED`.
- **Logs:** `logs/<step>/`, one file per task (`<step>_<jobid>_<task>.out`). Each ends with
  `Done: <sample> …` when it succeeds. The submit job's own log also moves there, and a
  `<step>_settings_<date>.txt` snapshot records every setting and the repo commit.
- **Rerun only some samples** by passing their 0-based rows in `config/samples.tsv`:
  `sbatch make_kraken_arrays.sh 3,7`. If you rerun a subset, steps with a combine job skip it,
  so rerun the full step (or the combine) afterwards.

### Step 1. Trim adapters and low-quality bases
Adapters are always clipped (`ILLUMINACLIP`), then low-quality bases are trimmed.
```bash
sbatch make_trim_arrays.sh
```
Output: `01_trimmed/<sample>.trimmed_{1P,2P,1U,2U}.fastq.gz`. Logs: `logs/01_trim/`.

### Step 2. Remove human reads
```bash
sbatch make_hostile_arrays.sh
```
Output: `02_host_removed/<sample>.clean_{1,2}.fastq.gz` and `<sample>.hostile.json` (read counts).
Logs: `logs/02_hostile/`. If the index isn't downloaded yet, a fetch job runs first and the
array waits for it.

**Steps 3, 5, 6, 7, 9b and 10 all start from step 2's output, so they can run at the same time.
Step 8 needs no input and can run any time.**

### Step 3. Classify reads (Kraken2)
```bash
sbatch make_kraken_arrays.sh
```
Output: `03_kraken2/<sample>.report.txt` and `<sample>.output.txt.gz`. Logs: `logs/03_kraken2/`.
Takes about 1–2 hours per sample. Each log reports the number of sequences processed and classified.

### Step 4. Estimate genus abundance (Bracken)
```bash
sbatch make_bracken_arrays.sh
```
Output: `04_bracken/G/<sample>.bracken`, then **`04_bracken/G_bracken_combined.tsv`** (all 40
samples; a combine job runs automatically once every task succeeds). Logs: `logs/04_bracken/`.
Settings: 100-mer distribution, genus level. No threshold is passed, so Bracken uses its default:
0 for the `bracken` 2.9 command (as in the manuscript methods and UNCC's runs). Bracken's README
says 10, but that is the default of the inner `est_abundance.py`, which `bracken` overrides.

### Step 5. Shuffled-read control
Shuffles the bases within every host-removed read (seeds 1 for R1, 2 for R2), keeping read
order and R1/R2 pairing. This destroys real biological signal but keeps each read's length and GC, so
whatever still gets classified is the classifier's background.
```bash
sbatch make_shuffle_arrays.sh                  # 5:  shuffle      -> 05_shuffled/reads/
sbatch make_kraken_arrays.sh --shuffled        # 5b: Kraken2      -> 05_shuffled/kraken2/      (after 5)
sbatch make_bracken_arrays.sh --shuffled       # 5c: Bracken      -> 05_shuffled/bracken/G_bracken_combined.tsv  (after 5b)
```
Logs: `logs/05_shuffle/` (plus `kraken2/` and `bracken/` inside it). Hostile is not rerun.
The shuffle starts from step 2's output. Expect classification to drop from ~60–95% to a few percent.

### Step 6. GC content per sample
```bash
sbatch make_gc_arrays.sh
```
Output: **`06_tables/gc_per_sample.tsv`** (`sample`, `mean_gc`, `n_reads`, `n_acgt_bases`), with
GC = (G+C)/(A+C+G+T) over both mates, ignoring N. Logs: `logs/06_gc/`.
Shuffling doesn't change GC, so this table also covers the shuffled reads.

### Step 7. GC noise floor (20 shuffles of two plasma samples)
Shuffles the two plasma samples in `GCPOWER_SAMPLES` (one low-GC, one high-GC) with seeds
1–20 each (R2 seed = seed + 100), giving 40 replicates named `<sample>_seedNN`. How much each
genus varies across seeds is the noise floor from artefacts alone.
```bash
sbatch make_shuffle_arrays.sh --gcpower        # 7:  shuffle  -> 07_gc_shuffles/reads/
sbatch make_kraken_arrays.sh --gcpower         # 7b: Kraken2  -> 07_gc_shuffles/kraken2/   (after 7)
sbatch make_bracken_arrays.sh --gcpower        # 7c: Bracken  -> 07_gc_shuffles/bracken/   (after 7b)
```
Step 7c also builds **`06_tables/gc_shuffles_long.tsv.gz`** (`sample`, `seed`, `genus`, `count`).
It refuses to run unless all 20 seeds of both samples are present. Logs: `logs/07_gc_shuffles/`.
After step 6, check that the two samples are still the low- and high-GC plasma samples
(they were picked from UNCC's reads). If not, change `GCPOWER_SAMPLES` in `config/pipeline.conf.sh`
and record the change in `config/CHANGELOG.md`.

### Step 8. Synthetic reads (manuscript Fig 6)
Generates 10 million random read pairs with no biological signal, then classifies them like any
other sample and compares the genus profile with pooled TCGA counts for each of the 33 cancer
types. If random DNA alone correlates with a cancer's profile, that agreement says nothing about
biology. The reads match the low-GC sample of the step 7 pair (CTC_1204_PLASMA_2_2ND) on this
pipeline's host-removed reads: GC `SYNTH_GC` = 0.435 and read-length scale `SYNTH_LENGTH_SCALE`
= 14.4 (mean 135.6 bp). Reads are 50–150 bp, with no Ns. UNCC's run used 0.458 and 10.7.
```bash
sbatch make_synthetic_reads.sh                 # 8:  generate  -> 08_synthetic/reads/   (needs no other step)
sbatch make_kraken_arrays.sh --synthetic       # 8b: Kraken2   -> 08_synthetic/kraken2/  (after 8)
sbatch make_bracken_arrays.sh --synthetic      # 8c: Bracken   -> 08_synthetic/bracken/  (after 8b)
```
- **Reads:** UNCC's Java generator, with the GC target and length scale as arguments, and
  their seeds (20260618 for R1, 20260619 for R2). The job first regenerates UNCC's
  100,000-pair pilot with UNCC's settings and **stops unless it is byte-identical to theirs**,
  which proves the generator build. Then it writes the full reads at `SYNTH_GC` /
  `SYNTH_LENGTH_SCALE`, validates them (pairing, bases, lengths, GC within 0.002, mean length
  within 1 bp of the model) and records their SHA-256s. It takes about 20–30 minutes.
- **Comparison:** step 8c also runs `synthetic_vs_tcga.py`, which writes
  **`06_tables/synthetic_vs_tcga.tsv`** (per cancer type: Spearman, Pearson, OLS slope, BH
  q-values; Fig 6A, with TCGA-LUAD as Fig 6B) plus a positive-only version and the genus-name
  matching. With UNCC's settings (GC 0.458, scale 10.7), its log also says whether the Bracken
  counts are identical to UNCC's July 2026 run; with other settings that comparison is skipped.
- Logs: `logs/08_synthetic/` (plus `kraken2/` and `bracken/` inside it).

### Step 9. Random-DNA reference database (manuscript Fig 9)
Builds a Kraken2 database from nothing but random DNA: 26 fictional genera (A–Z, one species
each), represented unequally by 26,000 random 1-Mbp sequences (2.6 × 10¹⁰ bp; log-normal
weights; NumPy seed 20261006). Then classifies the real host-removed reads against it. Any
structure in the result (separation by specimen type, counts tracking each genus's share of
the database) can't be biology, because none of the genera exist.
```bash
sbatch make_kraken_arrays.sh --randomdb        # 9b: Kraken2, host-removed reads -> 09_random_db/kraken2/  (after 2)
sbatch make_bracken_arrays.sh --randomdb       # 9c: Bracken                    -> 09_random_db/bracken/   (after 9b)
```
- **Database:** the October 2026 build from the daisy-cmdna-verification work, already at
  `DB_ROOT/synthetic_kraken_daisy/random_db_2.6e10_lognormal_seed20261006/kraken_db` (the
  database behind the manuscript's Fig 9). Before submitting, 9b checks its recorded
  `hash.k2d` md5 (`ca292ea3…`), its Bracken distribution and its taxon split against
  `reference/random_db/taxon_manifest.tsv`, and copies the split (base pairs per genus, Fig 9C's
  x-axis) to `06_tables/random_db_taxa.tsv`. `bash config/check_config.sh --md5` rehashes it.
- **Rebuilding it (9a, only at a site without that database):** `sbatch make_random_db.sh`. One job, up to 72 hours, 128 GB memory, about 100 GB of disk at its peak
  (46 GB once finished), in `RANDOMDB_DIR` under `DB_ROOT`. It generates the library with
  `make_random_kraken_db.py` (the generator from your October 2026 build, unchanged) and
  **stops unless the taxon split matches** `reference/random_db/taxon_manifest.tsv`. Then it
  runs `kraken2-build --no-masking` and `bracken-build` (100-mers) with the pinned Kraken2 and
  Bracken envs, deletes the library, and writes `hash.k2d.md5` last. If the database is
  already built, it does nothing. It also copies the taxon split, with base pairs per genus
  (Fig 9C's x-axis), to `06_tables/random_db_taxa.tsv`.
- **Classification (9b/9c):** the same Kraken2/Bracken scripts and settings as step 3/4,
  with only the database swapped.
- Logs: `logs/09_random_db/` (plus `kraken2/` and `bracken/` inside it).

### Step 10. MetaPhlAn (manuscript Table 3)
Marker-gene profiles of the host-removed reads, as an independent check on Kraken2.
MetaPhlAn 4.2.2 with database `mpa_vJun23_CHOCOPhlAnSGB_202307`, as in UNCC's profiles.
```bash
sbatch make_metaphlan_arrays.sh                # 10: -> 10_metaphlan/<sample>_profile.txt, metaphlan_merged.tsv
```
If the database isn't in `METAPHLAN_DB_DIR` yet, an install job downloads it first (~20 GB)
and the array waits for it. A merge job combines the 40 profiles once every task succeeds.
Logs: `logs/10_metaphlan/`.

### Summary

| Step | Command | Run after | Main output (under `OUT_ROOT`) |
|---|---|---|---|
| 1 | `sbatch make_trim_arrays.sh` | n/a | `01_trimmed/` |
| 2 | `sbatch make_hostile_arrays.sh` | 1 | `02_host_removed/` |
| 3 | `sbatch make_kraken_arrays.sh` | 2 | `03_kraken2/` |
| 4 | `sbatch make_bracken_arrays.sh` | 3 | `04_bracken/G_bracken_combined.tsv` |
| 5 | `sbatch make_shuffle_arrays.sh` | 2 | `05_shuffled/reads/` |
| 5b | `sbatch make_kraken_arrays.sh --shuffled` | 5 | `05_shuffled/kraken2/` |
| 5c | `sbatch make_bracken_arrays.sh --shuffled` | 5b | `05_shuffled/bracken/G_bracken_combined.tsv` |
| 6 | `sbatch make_gc_arrays.sh` | 2 | `06_tables/gc_per_sample.tsv` |
| 7 | `sbatch make_shuffle_arrays.sh --gcpower` | 2 | `07_gc_shuffles/reads/` |
| 7b | `sbatch make_kraken_arrays.sh --gcpower` | 7 | `07_gc_shuffles/kraken2/` |
| 7c | `sbatch make_bracken_arrays.sh --gcpower` | 7b | `07_gc_shuffles/bracken/`, `06_tables/gc_shuffles_long.tsv.gz` |
| 8 | `sbatch make_synthetic_reads.sh` | n/a | `08_synthetic/reads/` |
| 8b | `sbatch make_kraken_arrays.sh --synthetic` | 8 | `08_synthetic/kraken2/` |
| 8c | `sbatch make_bracken_arrays.sh --synthetic` | 8b | `08_synthetic/bracken/`, `06_tables/synthetic_vs_tcga.tsv` |
| 9a | `sbatch make_random_db.sh` (only to rebuild) | n/a | random-DNA database in `DB_ROOT/synthetic_kraken_daisy/` |
| 9b | `sbatch make_kraken_arrays.sh --randomdb` | 2 | `09_random_db/kraken2/` |
| 9c | `sbatch make_bracken_arrays.sh --randomdb` | 9b | `09_random_db/bracken/G_bracken_combined.tsv` |
| 10 | `sbatch make_metaphlan_arrays.sh` | 2 | `10_metaphlan/metaphlan_merged.tsv` |

### Starting part-way through

Every step only needs the previous step's output folder. To start at Kraken2 with
host-removed reads made elsewhere, put (or symlink) them in `02_host_removed/` as
`<sample>.clean_1.fastq.gz` / `<sample>.clean_2.fastq.gz` and run from step 3. Only do this
with reads made at the settings in `config/`, or the results won't match this pipeline.

---

## Tests

```bash
conda activate cmdna-analysis
python scripts/tests/test_shuffle_reads.py   # shuffler: seeded, keeps pairing, same output as UNCC's script
python scripts/tests/test_gc_tools.py        # GC table and GC-shuffle long table
python scripts/tests/test_synthetic_vs_tcga.py   # step 8 statistics reproduce UNCC's Fig 7 table
python scripts/tests/test_random_db.py      # step 9 generator reproduces the October 2026 taxon split

conda activate cmdna-java-17
bash scripts/tests/test_synthetic_reads.sh   # step 8 generator reproduces UNCC's pilot reads byte for byte
```

## Figures

After steps 4, 5, 7, 8 (with `make_bracken_arrays.sh --synthetic`), 9b and 10:
```bash
cd scripts/figure_generation && bash make_figures.sh     # or sbatch make_figures.sh
```
It reads every Bracken result from that run's `G_bracken_combined.tsv`, the table written by
Bracken's own `combine_bracken_outputs.py`. It builds the remaining inputs in
`data/figure_inputs/` and writes the figures to `figures/`. The scripts are UNCC's analyses,
with paths and Bracken input reading updated. `figN.py` makes manuscript Figure N (`figN.png`),
and `tables.py` makes Tables 1–3 (`table{1,2,3}.tsv`; reproduces UNCC's tables exactly from
their inputs). `scripts/figure_generation/README.md` has the full map and the equivalence checks.

## Not built yet

- Lockfiles for the Bracken, analysis, Java and MetaPhlAn envs (run `setup_envs.sh --lock` on the cluster, then commit).

## Adapter clipping

Step 1 always clips adapters (`ILLUMINACLIP:adapters.fasta:2:30:10`) before quality trimming,
as in the JHU original run. UNCC's reproduction didn't clip adapters and kept 5–51× more
reads; this pipeline has no option to do that (removed in config 1.3.0).
