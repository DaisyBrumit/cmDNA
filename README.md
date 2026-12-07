# cmDNA

A reproducible pipeline for the USC circulating microbial DNA (cmDNA) study. It takes
40 paired-end blood samples from raw reads through trimming, host read removal,
taxonomic classification and abundance estimation, plus two shuffled-read controls and
GC content. Count tables and figures come next (not built yet).

```
raw FASTQ → 1 Trimmomatic 0.39 → 2 Hostile 2.0.0 ─┬→ 3 Kraken2 2.1.3 → 4 Bracken 2.9      (real reads)
                                                   ├→ 5 shuffle → 5b Kraken2 → 5c Bracken  (shuffled control)
                                                   ├→ 6 GC content per sample
                                                   └→ 7 GC shuffles (2 samples × 20 seeds) → 7b Kraken2 → 7c Bracken
```

All software versions, databases and parameters are fixed in [`config/`](config/README.md).
Every script reads its settings from there and hard-codes nothing.

| Folder | Contents |
|---|---|
| `config/` | Versions, databases, parameters, sample sheet, site paths. Details: [`config/README.md`](config/README.md) |
| `scripts/preprocessing/` | SLURM scripts for steps 1–7 (`make_*` submits, `run_*` is one array task) |
| `scripts/setup_envs.sh` | Creates and checks the conda environments |
| `scripts/tests/` | Tests for the shuffler and the GC tools |
| `scripts/figure_generation/` | Count tables and manuscript figures (to come) |
| `reference/` | TCGA genus counts and metadata, checksummed ([`reference/README.md`](reference/README.md)) |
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
| `OUT_ROOT` | where outputs go (`01_trimmed/` … `07_gc_shuffles/`) |
| `DB_ROOT` | where the Kraken2 database lives |
| `HOSTILE_CACHE_DIR` | where the Hostile index lives (fetched automatically if missing) |
| `LOG_ROOT` | where logs go (default `CMDNA_ROOT/logs`) |

**3. Create the conda environments** (one per tool, at the pinned versions):
```bash
bash scripts/setup_envs.sh           # creates any that are missing, then checks them all
bash scripts/setup_envs.sh --check   # check only
```
This makes `cmdna-trimmomatic-0.39`, `cmdna-hostile-2.0.0`, `cmdna-kraken2-2.1.3`,
`cmdna-bracken-2.9` and `cmdna-analysis` (Python 3.11 for shuffling, GC and figures). The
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

**Steps 3, 5, 6 and 7 all start from step 2's output, so they can run at the same time.**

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
Settings are the same as UNCC's: 100-mer distribution, genus level, threshold 0.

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
```

## Not built yet

- Count tables and manuscript figures (`scripts/figure_generation/`).
- The synthetic GC = 0.458 read workflow (July 2026 Fig 7).
- Lockfiles for the Bracken and analysis envs (run `setup_envs.sh --lock` on the cluster, then commit).

## Open decision

`TRIM_ADAPTER_CLIP=1` (clip adapters, as the original JHU run did). UNCC's reproduction did not
clip adapters, which is the main suspect for its 5–51× higher retained read counts. Confirm
this once the no-clip comparison runs are done. See `config/CHANGELOG.md`.
