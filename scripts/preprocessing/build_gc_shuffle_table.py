#!/usr/bin/env python3
"""Long table of Bracken counts for the GC noise-floor shuffles (step 7).

One row per (sample, seed, genus) with Bracken's new_est_reads, read from the step 7 Bracken
combined table (G_bracken_combined.tsv, written by combine_bracken_outputs.py), in the same
layout as UNCC's
power_simple_long.tsv, which the July 2026 Fig 8/9 scripts read:

    sample  seed  genus  count

Rows come from the replicate sheet written by make_shuffle_arrays.sh --gcpower
(sample=<source>_seedNN, source, seed). Unlike UNCC's power_simple.py, which went ahead
with 15 of 20 seeds, every replicate must be present.

    build_gc_shuffle_table.py --sheet GCPOWER_SHEET --combined G_bracken_combined.tsv --n-seeds 20 --out OUT.tsv.gz
"""
import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--combined", required=True, help="Bracken combined table of the <sample>_seedNN replicates")
    ap.add_argument("--n-seeds", type=int, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    with open(a.sheet) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    seeds = defaultdict(list)
    for r in rows:
        seeds[r["source"]].append(int(r["seed"]))
    for src, ss in seeds.items():
        if sorted(ss) != list(range(1, a.n_seeds + 1)):
            sys.exit(f"Error: {src} has seeds {sorted(ss)} in {a.sheet}, expected 1..{a.n_seeds}")

    # combine_bracken_outputs.py names columns <file name>_num, i.e. <sample>.bracken_num
    with open(a.combined) as fh:
        rdr = csv.reader(fh, delimiter="\t")
        hdr = next(rdr)
        table = list(rdr)
    col = {}
    for j, c in enumerate(hdr):
        if c.endswith("_num"):
            name = c[:-len("_num")]
            col[name[:-len(".bracken")] if name.endswith(".bracken") else name] = j
    if hdr[0] != "name" or not col:
        sys.exit(f"Error: {a.combined} is not a Bracken combined table")
    missing = [r["sample"] for r in rows if r["sample"] not in col]
    if missing:
        sys.exit(f"Error: {len(missing)} replicate(s) missing from {a.combined}, e.g. {missing[:3]}")

    n = 0
    tmp = a.out + ".tmp"
    opener = gzip.open if a.out.endswith(".gz") else open
    with opener(tmp, "wt", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "seed", "genus", "count"])
        for r in sorted(rows, key=lambda r: (r["source"], int(r["seed"]))):
            j = col[r["sample"]]
            for b in table:
                w.writerow([r["source"], int(r["seed"]), b[0], int(b[j])])
                n += 1
    os.replace(tmp, a.out)
    print(f"wrote {a.out}: {n} rows from {len(rows)} replicates in {a.combined} "
          f"({', '.join(f'{s} x {len(v)}' for s, v in seeds.items())})", file=sys.stderr)


if __name__ == "__main__":
    main()
