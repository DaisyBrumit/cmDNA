#!/usr/bin/env python3
"""Tests for scripts/preprocessing/shuffle_reads.py (the shuffled-read control).

Adapted from daisy-cmdna-verification/tests/test_shuffle_invariants.py. Checks that the
shuffle does what the manuscript says ("randomizing the order of bases in each sequence ...
while retaining base proportions, sequence lengths, and GC content") and what the pipeline
needs (reproducible, read order kept so R1/R2 still pair, identical to UNCC's shuffler).

    python scripts/tests/test_shuffle_reads.py              # synthetic reads
    python scripts/tests/test_shuffle_reads.py READS.fastq.gz   # also a real FASTQ
Exit status 0 = all checks passed.
"""
import gzip
import os
import random
import sys
import tempfile
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "preprocessing"))
import shuffle_reads  # noqa: E402

failures = 0


def check(cond, msg):
    global failures
    print(("  ok    " if cond else "  FAIL  ") + msg)
    failures += 0 if cond else 1


def read_fastq(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = fh.read().splitlines()
    return [lines[i:i + 4] for i in range(0, len(lines), 4)]


def uncc_reference(path, seed):
    """UNCC's shuffle_reads.py algorithm (daisy-cmdna-verification/pipeline), inlined."""
    rng = random.Random(seed)
    out = []
    for h, s, p, q in read_fastq(path):
        chars = list(s)
        rng.shuffle(chars)
        out.append([h, "".join(chars), p, q])
    return out


def make_fastq(path, n=2000, seed=0):
    rng = random.Random(seed)
    with gzip.open(path, "wt") as fh:
        for i in range(n):
            L = rng.choice([35, 50, 77, 100, 149, 150])
            s = "".join(rng.choice("ACGTN" if i % 97 == 0 else "ACGT") for _ in range(L))
            fh.write(f"@read{i} 1:N:0\n{s}\n+\n{'I' * L}\n")


def gc(s):
    return (s.count("G") + s.count("C")) / max(1, len(s))


def run_checks(src, tmp, label):
    print(f"\n{label}: {src}")
    a = os.path.join(tmp, "a.fastq.gz")
    b = os.path.join(tmp, "b.fastq.gz")
    c = os.path.join(tmp, "c.fastq.gz")
    n = shuffle_reads.shuffle_fastq(src, a, seed=1, k=1)
    shuffle_reads.shuffle_fastq(src, b, seed=1, k=1)
    shuffle_reads.shuffle_fastq(src, c, seed=2, k=1)
    orig, sa, sb, sc = read_fastq(src), read_fastq(a), read_fastq(b), read_fastq(c)

    check(n == len(orig) == len(sa), f"read count kept ({n})")
    check(all(o[0] == s[0] and o[2] == s[2] and o[3] == s[3] for o, s in zip(orig, sa)),
          "headers, '+' lines and qualities unchanged, in input order (R1/R2 stay paired)")
    check(all(len(o[1]) == len(s[1]) for o, s in zip(orig, sa)), "every read keeps its length")
    check(all(Counter(o[1]) == Counter(s[1]) for o, s in zip(orig, sa)),
          "every read keeps its base composition")
    check(all(abs(gc(o[1]) - gc(s[1])) < 1e-12 for o, s in zip(orig, sa)), "every read keeps its GC")
    long_reads = [(o[1], s[1]) for o, s in zip(orig, sa) if len(set(o[1])) > 1 and len(o[1]) >= 30]
    changed = sum(o != s for o, s in long_reads)
    check(changed >= 0.99 * len(long_reads), f"base order changed in {changed}/{len(long_reads)} reads")
    check(sa == sb, "same seed gives identical output (reproducible)")
    check(sa != sc, "different seed gives different output")
    check(sa == uncc_reference(src, 1), "identical to UNCC's shuffle_reads.py (seed 1, 1-base blocks)")

    k = 3
    d = os.path.join(tmp, "d.fastq.gz")
    shuffle_reads.shuffle_fastq(src, d, seed=1, k=k)
    sd = read_fastq(d)

    def blocks(s):
        return Counter(s[i:i + k] for i in range(0, len(s), k))

    # reads whose length is a multiple of k: the shuffled read must be the same k-base
    # blocks in a new order. Other reads (a shorter tail block moves too): same bases.
    whole = [(o[1], s[1]) for o, s in zip(orig, sd) if len(o[1]) % k == 0]
    check(len(whole) > 0 and all(blocks(o) == blocks(s) for o, s in whole),
          f"--kmer {k}: reads are rearrangements of their own {k}-base blocks ({len(whole)} reads checked)")
    check(all(Counter(o[1]) == Counter(s[1]) and o[0] == s[0] for o, s in zip(orig, sd)),
          f"--kmer {k}: every read keeps its bases and its place in the file")


def main():
    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "synthetic.fastq.gz")
        make_fastq(src)
        run_checks(src, tmp, "Synthetic reads")
        if len(sys.argv) > 1:
            real = os.path.join(tmp, "real_head.fastq.gz")
            with (gzip.open if sys.argv[1].endswith(".gz") else open)(sys.argv[1], "rt") as fin, \
                    gzip.open(real, "wt") as fout:
                for i, line in enumerate(fin):
                    if i >= 4 * 20000:
                        break
                    fout.write(line)
            run_checks(real, tmp, "First 20,000 reads of")
    print(f"\n{'All checks passed' if failures == 0 else f'{failures} check(s) FAILED'}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
