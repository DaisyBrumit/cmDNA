# config/

Everything needed to run the cmDNA pipeline with the same software, databases and
parameters on any SLURM cluster. Scripts in `scripts/` read their settings from here
and hard-code nothing.

| File | What it holds | Edit? |
|---|---|---|
| `paths.conf.sh` | Where things live on your cluster (inputs, outputs, databases, logs) | **Yes, once per site.** Replace every `__SET_ME__` |
| `pipeline.conf.sh` | Tool versions, conda env names, database, every analysis parameter, output layout | Only on purpose, and log it in `CHANGELOG.md` |
| `samples.tsv` | The 40 paired samples: `sample`, `r1`, `r2` (mate 2 is `*_3.fastq.gz`) | No |
| `adapters.fasta` | Adapter sequences for Trimmomatic ILLUMINACLIP | Add it once (see setup step 2) |
| `databases.md5.tsv` | Expected md5s of the Kraken2 database and Hostile index files | No |
| `envs/*.yml` | Conda environment specs, one per tool | No |
| `envs/locks/*.explicit.txt` | Exact package lockfiles (linux-64) for rebuilding an env | Add one after creating each env |
| `check_config.sh` | Checks paths, inputs, env versions and databases; saves a snapshot | Run it before every pipeline run |
| `CHANGELOG.md` | Why each setting was chosen or changed | Add to it whenever `pipeline.conf.sh` changes |
| `../reference/` | External reference data (TCGA tables), checksummed; `check_config.sh` verifies them | No |

## Pinned versions

| Step | Tool | Version | Database / key settings |
|---|---|---|---|
| Trimming | Trimmomatic | 0.39 | `ILLUMINACLIP:adapters.fasta:2:30:10 SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50`, `-validatePairs` |
| Host removal | Hostile (bowtie2) | 2.0.0 (2.5.4) | index `human-t2t-hla` |
| Classification | Kraken2 | 2.1.3 | `k2_standard_20251015`, confidence 0, paired |
| Abundance | Bracken | 2.9 | 100-mer distribution, genus level; threshold not set (Bracken 2.9 default, 0) |
| Shuffled control | Python per-base shuffle | n/a | 1-mer, seeds 1 (R1) and 2 (R2) |
| Random-DNA database (step 9) | kraken2-build / bracken-build | 2.1.3 / 2.9 | 26 taxa, 2.6e10 bp, seed 20261006, `--no-masking`, 100-mers |
| MetaPhlAn (step 10) | MetaPhlAn (bowtie2) | 4.2.2 | `mpa_vJun23_CHOCOPhlAnSGB_202307`, both mates, `--offline` |
| Synthetic reads (step 8) | Java (UNCC's `RandomReadGenerator`) | openjdk 17 | 10M pairs, GC 0.435 and length scale 14.4 (matched to CTC_1204_PLASMA_2_2ND; UNCC: 0.458, 10.7), seeds 20260618/20260619; generator build checked against UNCC's pilot SHA-256s |
| Analysis / figures | Python 3.11 | numpy, pandas, scipy, matplotlib | versions fixed by the lockfile |

## Setting up on a new cluster

1. **Paths.** Edit `paths.conf.sh` and replace every `__SET_ME__` with an absolute path.

2. **Adapters.** Copy the adapter file used in the original run into this folder:
   ```bash
   cp /data/taldere1/blood_microbiome_usc/adapters.fasta config/adapters.fasta
   ```

3. **Conda environments.** One per tool, built by:
   ```bash
   bash scripts/setup_envs.sh            # creates any that are missing, then checks them all
   bash scripts/setup_envs.sh --lock     # first build only: writes lockfiles, then commit them
   ```
   It builds from `envs/locks/<env>.linux-64.explicit.txt` when one exists (exactly the same
   packages), otherwise from `envs/<env>.yml`, and checks every env against the versions in
   `pipeline.conf.sh` and its lockfile. Pass names to do only some, e.g.
   `bash scripts/setup_envs.sh kraken2 bracken analysis`, or `--check` to only check.

   | Env | Used by |
   |---|---|
   | `cmdna-trimmomatic-0.39` | step 1, trimming |
   | `cmdna-hostile-2.0.0` | step 2, host removal |
   | `cmdna-kraken2-2.1.3` | steps 3, 5b, 7b, 8b, 9b; building the step 9 database |
   | `cmdna-bracken-2.9` | steps 4, 5c, 7c, 8c, 9c; the step 9 Bracken distribution |
   | `cmdna-analysis` | steps 5–7 (shuffling, GC), step 8 statistics, count tables and figures |
   | `cmdna-java-17` | step 8, synthetic reads |
   | `cmdna-metaphlan-4.2.2` | step 10, MetaPhlAn |

4. **Kraken2 database** (~78 GB download, ~95 GB unpacked):
   ```bash
   source config/pipeline.conf.sh
   mkdir -p "$KRAKEN2_DB" && cd "$KRAKEN2_DB"
   wget -c "$KRAKEN2_DB_URL" && wget "$KRAKEN2_DB_MD5_URL"
   tar -xzf k2_standard_20251015.tar.gz && md5sum -c --ignore-missing standard.md5
   ```

5. **Hostile index.** Nothing to do by hand: if `human-t2t-hla` isn't in `HOSTILE_CACHE_DIR`
   yet, `make_hostile_arrays.sh` submits one job to fetch it
   (`hostile index fetch --name human-t2t-hla --bowtie2`), and the Hostile array waits for that job.

6. **Check.** Run `bash config/check_config.sh`. Run `sbatch --wrap "bash config/check_config.sh --md5"`
   once after downloading a database; `hash.k2d` alone is ~100 GB, so the md5s take a while.

## Locking environments

`kraken2` already has a lockfile. The first time each other env is built on the cluster, run
`bash scripts/setup_envs.sh --lock` and commit `config/envs/locks/`. After that everyone
rebuilds those envs from the lockfiles, and `setup_envs.sh` / `check_config.sh` flag any env
that no longer matches. This matters most for `cmdna-analysis` (its yml pins only Python 3.11)
and `cmdna-java-17` (only the major version; the step 8 pilot check guards the reads).

## Using the config in a pipeline script

```bash
source "${CMDNA_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}/config/pipeline.conf.sh"
row=$(cmdna_sample_row "$SLURM_ARRAY_TASK_ID")      # sample<TAB>r1<TAB>r2
IFS=$'\t' read -r sample r1 r2 <<< "$row"
cmdna_activate "$KRAKEN2_ENV"
kraken2 --db "$KRAKEN2_DB" --threads "$KRAKEN2_THREADS" $KRAKEN2_FLAGS ...
```
Submit arrays with `--array=0-$(( $(cmdna_n_samples) - 1 ))`.

## Adapter clipping

Adapters are always clipped (`ILLUMINACLIP`, then quality trimming), as in the JHU original
run and the manuscript. Earlier versions had a switch to skip clipping, to compare with UNCC's
reproduction (which didn't clip, and kept 5–51× more reads); it was removed in 1.3.0.
