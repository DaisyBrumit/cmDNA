#!/usr/bin/env python3
"""Tests for scripts/preprocessing/make_random_kraken_db.py (step 9, random-DNA database).

 - with the config's settings, the taxon split (weights and sequences per taxon) equals
   reference/random_db/taxon_manifest.tsv, the October 2026 build (no 26 GB library needed:
   the split is drawn before any sequence is written)
 - a small real run writes a valid library: Kraken-style headers, taxonomy, base composition

    python scripts/tests/test_random_db.py      (cmdna-analysis env)
Exit status 0 = all checks passed.
"""
import collections
import csv
import importlib.util
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
GEN = os.path.join(ROOT, "scripts", "preprocessing", "make_random_kraken_db.py")
failures = 0


def check(cond, msg):
    global failures
    print(("  ok    " if cond else "  FAIL  ") + msg)
    failures += 0 if cond else 1


def config():
    out = subprocess.run(["bash", "-c", f"source '{ROOT}/config/pipeline.conf.sh' >/dev/null 2>&1; env"],
                         capture_output=True, text=True).stdout
    return dict(l.split("=", 1) for l in out.splitlines() if l.startswith("RANDOMDB_"))


spec = importlib.util.spec_from_file_location("gen", GEN)
gen = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gen)
c = config()
print(f"numpy {np.__version__}; seed {c['RANDOMDB_SEED']}, {c['RANDOMDB_N_TAXA']} taxa, {c['RANDOMDB_TOTAL_BP']} bp")

rng = np.random.default_rng(int(c["RANDOMDB_SEED"]))
w = gen.draw_weights(rng, int(c["RANDOMDB_N_TAXA"]), c["RANDOMDB_DISTRIBUTION"], float(c["RANDOMDB_SIGMA"]), 1.0, 1.0)
n = gen.allocate_sequences(rng, w, int(round(float(c["RANDOMDB_TOTAL_BP"]) / int(c["RANDOMDB_SEQ_LEN"]))))
ref = list(csv.DictReader(open(os.path.join(ROOT, "reference", "random_db", "taxon_manifest.tsv")), delimiter="\t"))
check([r["label"] for r in ref] == [gen.taxon_label(i) for i in range(len(w))], "taxa A..Z, as in the October 2026 build")
check([int(r["n_sequences"]) for r in ref] == n.tolist(), f"sequences per taxon match the October 2026 build ({n.sum():,} in all)")
check(all(f"{a:.6g}" == r["weight"] for a, r in zip(w, ref)), "log-normal weights match to 6 significant digits")

with tempfile.TemporaryDirectory() as t:
    p = subprocess.run([sys.executable, GEN, "--outdir", t, "--total-bp", "2.6e6", "--seq-len", "10000",
                        "--seed", c["RANDOMDB_SEED"]], capture_output=True, text=True)
    check(p.returncode == 0, "small run (260 sequences of 10 kbp) completes")
    seqs, counts, bases = [], collections.Counter(), collections.Counter()
    for line in open(os.path.join(t, "random_library.fna")):
        if line.startswith(">"):
            seqs.append(line[1:].strip())
            counts[line.split("|")[2].strip()] += 1
        else:
            bases.update(line.strip())
    check(all(s.split("|")[1] == "kraken:taxid" and s.split("|")[0].rsplit("_", 1)[0] in [gen.taxon_label(i) for i in range(26)]
              for s in seqs), "headers are <label>_NNNNNN|kraken:taxid|<species taxid>")
    man = list(csv.DictReader(open(os.path.join(t, "taxon_manifest.tsv")), delimiter="\t"))
    check({r["species_taxid"]: int(r["n_sequences"]) for r in man} == dict(counts), "library matches its own manifest")
    gc = (bases["G"] + bases["C"]) / sum(bases.values())
    check(set(bases) == set("ACGT") and abs(gc - 0.5) < 0.002, f"uniform ACGT bases (GC {gc:.4f})")
    nodes = open(os.path.join(t, "taxonomy", "nodes.dmp")).read()
    check(nodes.count("\tgenus\t") == 26 and nodes.count("\tspecies\t") == 26, "taxonomy: 26 genera, one species each")

print(f"\n{'All checks passed' if failures == 0 else f'{failures} check(s) FAILED'}")
sys.exit(1 if failures else 0)
