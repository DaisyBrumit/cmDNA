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

## Pinned versions

| Step | Tool | Version | Database / key settings |
|---|---|---|---|
| Trimming | Trimmomatic | 0.39 | `ILLUMINACLIP:adapters.fasta:2:30:10 SLIDINGWINDOW:4:20 LEADING:20 TRAILING:20 MINLEN:50`, `-validatePairs` |
| Host removal | Hostile (bowtie2) | 2.0.0 (2.5.4) | index `human-t2t-hla` |
| Classification | Kraken2 | 2.1.3 | `k2_standard_20251015`, confidence 0, paired |
| Abundance | Bracken | 2.9 | 100-mer distribution, threshold 0, genus level |
| Shuffled control | Python per-base shuffle | n/a | 1-mer, seeds 1 (R1) and 2 (R2) |
| Analysis / figures | Python 3.11 | numpy, pandas, scipy, matplotlib | versions fixed by the lockfile |

## Setting up on a new cluster

1. **Paths.** Edit `paths.conf.sh` and replace every `__SET_ME__` with an absolute path.

2. **Adapters.** Copy the adapter file used in the original run into this folder:
   ```bash
   cp /data/taldere1/blood_microbiome_usc/adapters.fasta config/adapters.fasta
   ```

3. **Conda environments.** On linux-64, build from the lockfile wherever one exists, so you
   get exactly the same packages. Otherwise build from the yml:
   ```bash
   cd config/envs
   conda create -n cmdna-kraken2-2.1.3 --file locks/kraken2-2.1.3.linux-64.explicit.txt
   for y in trimmomatic-0.39 hostile-2.0.0 bracken-2.9 analysis; do
       lock=locks/${y}.linux-64.explicit.txt
       name=$(awk '/^name:/{print $2}' ${y}.yml)
       if [ -s "$lock" ]; then conda create -y -n "$name" --file "$lock"
       else conda env create -f ${y}.yml; fi
   done
   ```

4. **Kraken2 database** (~78 GB download, ~95 GB unpacked):
   ```bash
   source config/pipeline.conf.sh
   mkdir -p "$KRAKEN2_DB" && cd "$KRAKEN2_DB"
   wget -c "$KRAKEN2_DB_URL" && wget "$KRAKEN2_DB_MD5_URL"
   tar -xzf k2_standard_20251015.tar.gz && md5sum -c --ignore-missing standard.md5
   ```

5. **Hostile index.** Hostile downloads `human-t2t-hla` into `HOSTILE_CACHE_DIR` the first
   time it runs. To fetch it in advance, run
   `conda activate cmdna-hostile-2.0.0; HOSTILE_CACHE_DIR=... hostile index fetch --name human-t2t-hla --bowtie2`
   (on Hostile 2.x, `hostile index fetch --help` lists the exact options).

6. **Check.** Run `bash config/check_config.sh`. Run `sbatch --wrap "bash config/check_config.sh --md5"`
   once after downloading a database; `hash.k2d` alone is ~100 GB, so the md5s take a while.

## Locking environments

`kraken2` already has a lockfile. Write a lockfile for each other environment the first
time you build it on the cluster, then commit it. After that, everyone rebuilds that env
from the lockfile:
```bash
for e in trimmomatic-0.39 hostile-2.0.0 bracken-2.9 analysis; do
    conda list -n cmdna-$e --explicit > config/envs/locks/$e.linux-64.explicit.txt
done
```
`check_config.sh` warns about any environment that has no lockfile yet.

## Using the config in a pipeline script

```bash
source "${CMDNA_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}/config/pipeline.conf.sh"
row=$(cmdna_sample_row "$SLURM_ARRAY_TASK_ID")      # sample<TAB>r1<TAB>r2
IFS=$'\t' read -r sample r1 r2 <<< "$row"
cmdna_activate "$KRAKEN2_ENV"
kraken2 --db "$KRAKEN2_DB" --threads "$KRAKEN2_THREADS" $KRAKEN2_FLAGS ...
```
Submit arrays with `--array=0-$(( $(cmdna_n_samples) - 1 ))`.

## Open decision

`TRIM_ADAPTER_CLIP` in `pipeline.conf.sh` is set to `1` (clip adapters, as the original JHU
run did). UNCC's reproduction did not clip adapters, and that is the main suspect for its
5–51× higher retained read counts. Confirm this setting once the no-clip comparison runs are
finished. See `CHANGELOG.md`.
