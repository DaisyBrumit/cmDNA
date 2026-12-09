"""Inputs for manuscript Figure 9 (random-DNA database): fig9.py.

The 40 pilot samples were classified against a Kraken2/Bracken database built
from pure random DNA (scripts/make_random_kraken_db.py; 26 taxa labelled A..Z),
and the per-sample genus .bracken files were merged with Bracken's
combine_bracken_outputs.py. Defaults, each overridable by an env var:

  SYNTH_BRACKEN   combined Bracken table   OUT_ROOT/09_random_db/bracken/G_bracken_combined.tsv
  SYNTH_MANIFEST  taxon_manifest.tsv from the DB build directory
                                           reference/random_db/taxon_manifest.tsv
  SYNTH_INSPECT   optional kraken2-inspect report run WITHOUT --skip-counts;
                  when set, Fig 9C uses per-genus minimizer counts from it
                  instead of library bp from the manifest
  DAISY_META      sample_categories.txt    reference/sample_categories.txt
  SYNTH_OUT       output directory         FIGURE_DIR (else figures/)

Migrated from daisy-cmdna-verification/synthetic_workflow/synthdb_figures/; only the
default paths changed (OUT_ROOT and FIGURE_DIR come from config/paths.conf.sh).
"""
import csv
import os
from pathlib import Path

import numpy as np

from bracken_combined import sample_name

REPO = Path(__file__).resolve().parents[2]          # cmDNA/ (scripts/figure_generation/synth_data.py)
OUT_ROOT = Path(os.environ.get("OUT_ROOT", REPO / "data"))

BRACKEN  = Path(os.environ.get("SYNTH_BRACKEN",  OUT_ROOT / "09_random_db" / "bracken" / "G_bracken_combined.tsv"))
MANIFEST = Path(os.environ.get("SYNTH_MANIFEST", REPO / "reference" / "random_db" / "taxon_manifest.tsv"))
INSPECT  = Path(os.environ["SYNTH_INSPECT"]) if os.environ.get("SYNTH_INSPECT") else None
META     = Path(os.environ.get("DAISY_META",     REPO / "reference" / "sample_categories.txt"))
OUT      = Path(os.environ.get("SYNTH_OUT",      os.environ.get("FIGURE_DIR", REPO / "figures")))
OUT.mkdir(parents=True, exist_ok=True)


def require(path, label, hint=""):
    if not path.exists():
        raise FileNotFoundError(f"Required {label} not found at {path}.{hint}")
    return path


def load_bracken():
    """Combined Bracken table -> (taxa, samples, taxa x samples int64 read counts).

    Uses the *_num (Bracken new_est_reads) columns; *_frac columns are ignored.
    """
    require(BRACKEN, "combined Bracken table", " Set SYNTH_BRACKEN.")
    with open(BRACKEN) as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        num_cols = [j for j, c in enumerate(hdr) if c.endswith("_num")]
        samples = [sample_name(hdr[j]) for j in num_cols]
        taxa, mat = [], []
        for row in rdr:
            taxa.append(row[0])
            mat.append([int(row[j]) for j in num_cols])
    return taxa, samples, np.array(mat, dtype=np.int64)


def load_specimen_map():
    require(META, "sample_categories.txt", " Set DAISY_META.")
    with open(META) as f:
        return {row["sampList"]: row["SpecimenType"]
                for row in csv.DictReader(f, delimiter="\t")}


def load_db_representation():
    """Per-taxon database representation -> ({label: value}, axis label).

    Minimizer counts from kraken2-inspect when SYNTH_INSPECT is set (the
    synthetic analogue of genus_kmers.tsv), otherwise library bp from the
    build's taxon_manifest.tsv.
    """
    if INSPECT is not None:
        require(INSPECT, "kraken2-inspect report", " Unset SYNTH_INSPECT to use the manifest.")
        out = {}
        with open(INSPECT) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                # pct, clade minimizers, taxon minimizers, rank, taxid, name
                fields = line.rstrip("\n").split("\t")
                if len(fields) >= 6 and fields[3] == "G":
                    out[fields[5].strip()] = int(fields[1])
        if not out:
            raise ValueError(f"No genus rows with minimizer counts in {INSPECT}; "
                             "rerun kraken2-inspect without --skip-counts.")
        return out, "minimizer count in synthetic DB"
    require(MANIFEST, "taxon_manifest.tsv",
            " Copy it from the DB build directory on the cluster or set SYNTH_MANIFEST.")
    with open(MANIFEST) as f:
        return ({row["label"]: int(row["bp"]) for row in csv.DictReader(f, delimiter="\t")},
                "bp in synthetic DB library")
