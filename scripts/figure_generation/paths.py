"""Path resolution for the manuscript figure-reproduction scripts.

Migrated from daisy-cmdna-verification/scripts/paths.py. Script numbers follow the NatureComms
reference manuscript (figN.py makes Figure N; see README.md).

UNS and SHUF are the step 4 and 5 Bracken combined tables. Other inputs built by make_figures.sh land in
``OUT_ROOT/figure_inputs/`` (OUT_ROOT from config/paths.conf.sh, else the repo's
``data/``); override with ``DAISY_DATA``. Sample categories and the TCGA tables
come from ``reference/``; override with ``DAISY_META`` / ``DAISY_TCGA``.

Outputs land in ``FIGURE_DIR`` (config/paths.conf.sh, else the repo's
``figures/``); override with ``DAISY_OUT``.
"""
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]          # cmDNA/ (scripts/figure_generation/paths.py)
OUT_ROOT = Path(os.environ.get("OUT_ROOT", REPO / "data"))

DATA = Path(os.environ.get("DAISY_DATA", OUT_ROOT / "figure_inputs"))
OUT  = Path(os.environ.get("DAISY_OUT",  os.environ.get("FIGURE_DIR", REPO / "figures")))
REF  = REPO / "reference"
TCGA = Path(os.environ.get("DAISY_TCGA", REF / "tcga"))
OUT.mkdir(parents=True, exist_ok=True)

# ---- Bracken combined tables (steps 4 and 5) + metadata --------------------
UNS  = Path(os.environ.get("DAISY_UNS",  OUT_ROOT / "04_bracken" / "G_bracken_combined.tsv"))
SHUF = Path(os.environ.get("DAISY_SHUF", OUT_ROOT / "05_shuffled" / "bracken" / "G_bracken_combined.tsv"))
META = Path(os.environ.get("DAISY_META", REF / "sample_categories.txt"))
GC   = DATA / "gc_per_sample.tsv"
KMER = DATA / "genus_kmers.tsv"

# ---- Precomputed FDR-outlier table (fig5.py input) -------------
FIG6_TABLE = DATA / "fig_7C_table.tsv"

# ---- Sepich-Poore TCGA tables (in the count-tables zip) -----------------
TCGA_S8 = TCGA / "TableS8_T2T_KrakenUniq_BIO_Fullset.csv"
TCGA_S9 = TCGA / "TableS9_metadata_KrakenUniq_BIO_Fullset.csv"

# ---- MetaPhlAn profile directory ----------------------------------------
MPA_DIR = Path(os.environ.get("DAISY_MPA", OUT_ROOT / "10_metaphlan"))


def require(path: Path, label: str):
    """Raise a clear error if an input file the script needs is missing."""
    if not path.exists():
        raise FileNotFoundError(
            f"Required {label} not found at {path}.\n"
            "Run scripts/figure_generation/build_figure_inputs.sh first, or set "
            "DAISY_DATA to the folder holding the figure inputs."
        )
    return path
