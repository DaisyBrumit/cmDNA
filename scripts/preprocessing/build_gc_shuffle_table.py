#!/usr/bin/env python3
"""Long table of Bracken counts for the GC noise-floor shuffles (step 7).

One row per (sample, seed, genus) with Bracken's new_est_reads, the same layout as UNCC's
power_simple_long.tsv, which the July 2026 Fig 8/9 scripts read:

    sample  seed  genus  count

Rows come from the replicate sheet written by make_shuffle_arrays.sh --gcpower
(sample=<source>_seedNN, source, seed). Unlike UNCC's power_simple.py, which went ahead
with 15 of 20 seeds, every replicate must be present.

    build_gc_shuffle_table.py --sheet GCPOWER_SHEET --bracken-dir DIR --n-seeds 20 --out OUT.tsv.gz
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
    ap.add_argument("--bracken-dir", required=True, help="folder of <sample>_seedNN.bracken files")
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

    def bracken_file(r):
        return os.path.join(a.bracken_dir, r["sample"] + ".bracken")

    missing = [r["sample"] for r in rows
               if not os.path.isfile(bracken_file(r)) or os.path.getsize(bracken_file(r)) == 0]
    if missing:
        sys.exit(f"Error: {len(missing)} Bracken file(s) missing or empty in {a.bracken_dir}, e.g. {missing[:3]}")

    n = 0
    tmp = a.out + ".tmp"
    opener = gzip.open if a.out.endswith(".gz") else open
    with opener(tmp, "wt", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "seed", "genus", "count"])
        for r in sorted(rows, key=lambda r: (r["source"], int(r["seed"]))):
            with open(bracken_file(r)) as fh:
                for b in csv.DictReader(fh, delimiter="\t"):
                    w.writerow([r["source"], int(r["seed"]), b["name"], int(b["new_est_reads"])])
                    n += 1
    os.replace(tmp, a.out)
    print(f"wrote {a.out}: {n} rows from {len(rows)} Bracken files "
          f"({', '.join(f'{s} x {len(v)}' for s, v in seeds.items())})", file=sys.stderr)


if __name__ == "__main__":
    main()
