#!/usr/bin/env python3
"""Shuffle the bases within each read of a FASTQ file (the shuffled-read control).

Each read's sequence is cut into blocks of --kmer bases (default 1 = single bases) and the
blocks are put back in random order. Read length, base composition and GC are unchanged;
only base order (and so the k-mer signal Kraken2 classifies on) is destroyed. Headers and
quality strings are copied unchanged.

Built from two earlier versions:
  * UNCC  daisy-cmdna-verification/pipeline/shuffle_reads.py: per-base, seeded, keeps read
    order. With --kmer 1 this script gives byte-identical sequences to it for the same
    input and seed.
  * JHU   refresh/scripts/shuffle.py: block (n-mer) shuffling, kept here as --kmer n.
    Its unseeded RNG and completion-order output (which breaks R1/R2 pairing) are not
    carried over.

Reproducible: one random.Random(seed) stream runs through the file in input order, so the
same input, seed and --kmer always give the same output. Reads stay in input order, so R1
and R2 files shuffled separately still pair line for line.

    shuffle_reads.py IN.fastq.gz OUT.fastq.gz --seed 1 [--kmer 1]
"""
import argparse
import gzip
import random
import sys


def shuffle_seq(seq, rng, k):
    """Return seq with its k-base blocks in random order (k=1: single bases).

    The last block is the leftover len(seq) % k bases, if any, and is shuffled with
    the others (as in the JHU script).
    """
    if k == 1:
        chars = list(seq)
        rng.shuffle(chars)          # same call sequence as UNCC's shuffle_reads.py
        return "".join(chars)
    blocks = [seq[i:i + k] for i in range(0, len(seq), k)]
    rng.shuffle(blocks)
    return "".join(blocks)


def shuffle_fastq(infile, outfile, seed, k):
    rng = random.Random(seed)
    n = 0
    opener_in = gzip.open if infile.endswith(".gz") else open
    opener_out = gzip.open if outfile.endswith(".gz") else open
    out_kw = {"compresslevel": 6} if outfile.endswith(".gz") else {}
    with opener_in(infile, "rt") as fin, opener_out(outfile, "wt", **out_kw) as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            plus = fin.readline()
            qual = fin.readline()
            if not header.startswith("@") or not plus.startswith("+") or not qual:
                sys.exit(f"Error: {infile} is not valid FASTQ near read {n + 1}")
            fout.write(header)
            fout.write(shuffle_seq(seq, rng, k) + "\n")
            fout.write(plus)
            fout.write(qual)
            n += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("infile", help="input FASTQ (.gz or plain)")
    ap.add_argument("outfile", help="output FASTQ (.gz is compressed)")
    ap.add_argument("--seed", type=int, required=True, help="random seed")
    ap.add_argument("--kmer", type=int, default=1, help="block size in bases (default 1)")
    args = ap.parse_args()
    if args.kmer < 1:
        sys.exit("Error: --kmer must be >= 1")
    n = shuffle_fastq(args.infile, args.outfile, args.seed, args.kmer)
    print(f"shuffled {n} reads (seed {args.seed}, {args.kmer}-base blocks): "
          f"{args.infile} -> {args.outfile}", file=sys.stderr)


if __name__ == "__main__":
    main()
