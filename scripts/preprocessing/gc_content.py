#!/usr/bin/env python3
"""Mean GC content of a sample's reads (both mates), and the per-sample GC table.

Same definition as UNCC's build_tables.py (gc_per_sample.tsv):
    mean_gc = (G + C) / (A + C + G + T)   over every base of every read in R1 and R2
Ns and other symbols are left out of both counts. n_reads counts reads in both mates.

    gc_content.py sample SAMPLE R1.fastq.gz R2.fastq.gz OUT.tsv   # one sample -> one row
    gc_content.py combine OUT.tsv ROW1.tsv ROW2.tsv ...           # rows -> gc_per_sample.tsv
"""
import gzip
import sys

HEADER = "sample\tmean_gc\tn_reads\tn_acgt_bases\n"


def count_gc(paths):
    gc = at = nreads = 0
    for path in paths:
        op = gzip.open if path.endswith(".gz") else open
        with op(path, "rt") as fh:
            for i, line in enumerate(fh):
                if i % 4 == 1:
                    s = line.rstrip("\n").upper()
                    g = s.count("G") + s.count("C")
                    gc += g
                    at += s.count("A") + s.count("T")
                    nreads += 1
    return gc, at, nreads


def one_sample(sample, r1, r2, out):
    gc, at, nreads = count_gc([r1, r2])
    tot = gc + at
    if tot == 0:
        sys.exit(f"Error: no A/C/G/T bases in {r1} / {r2}")
    with open(out, "w") as fh:
        fh.write(HEADER)
        fh.write(f"{sample}\t{gc / tot:.6f}\t{nreads}\t{tot}\n")
    print(f"{sample}: mean GC {gc / tot:.6f} over {nreads} reads ({tot} A/C/G/T bases)", file=sys.stderr)


def combine(out, rows):
    lines = []
    for path in rows:
        with open(path) as fh:
            body = [l for l in fh if l.strip()]
        if not body or body[0] != HEADER or len(body) != 2:
            sys.exit(f"Error: {path} is not a one-sample GC row file")
        lines.append(body[1])
    names = [l.split("\t")[0] for l in lines]
    if len(set(names)) != len(names):
        sys.exit("Error: duplicate samples among the row files")
    with open(out, "w") as fh:
        fh.write(HEADER)
        fh.writelines(sorted(lines))
    print(f"wrote {out} ({len(lines)} samples)", file=sys.stderr)


def main():
    if len(sys.argv) >= 6 and sys.argv[1] == "sample":
        one_sample(*sys.argv[2:6])
    elif len(sys.argv) >= 4 and sys.argv[1] == "combine":
        combine(sys.argv[2], sys.argv[3:])
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
