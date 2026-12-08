#!/usr/bin/env python3
"""Tests for scripts/preprocessing/gc_content.py and build_gc_shuffle_table.py.

    python scripts/tests/test_gc_tools.py
Exit status 0 = all checks passed.
"""
import csv
import gzip
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PRE = os.path.join(HERE, "..", "preprocessing")
sys.path.insert(0, PRE)
import gc_content  # noqa: E402

failures = 0


def check(cond, msg):
    global failures
    print(("  ok    " if cond else "  FAIL  ") + msg)
    failures += 0 if cond else 1


def write_fastq(path, seqs):
    with gzip.open(path, "wt") as fh:
        for i, s in enumerate(seqs):
            fh.write(f"@r{i}\n{s}\n+\n{'I' * len(s)}\n")


def run(*args):
    return subprocess.run([sys.executable, *args], capture_output=True, text=True)


def main():
    with tempfile.TemporaryDirectory() as t:
        print("gc_content.py")
        r1, r2 = os.path.join(t, "a_1.fq.gz"), os.path.join(t, "a_2.fq.gz")
        write_fastq(r1, ["GGCC", "AATT", "GCNN"])        # 6 GC of 10 ACGT
        write_fastq(r2, ["acgt", "GGGG"])                # 2+4 GC of 8 (lower case counted)
        row = os.path.join(t, "a.gc.tsv")
        p = run(os.path.join(PRE, "gc_content.py"), "sample", "A", r1, r2, row)
        check(p.returncode == 0, "one-sample mode runs")
        rec = list(csv.DictReader(open(row), delimiter="\t"))[0]
        check(abs(float(rec["mean_gc"]) - 12 / 18) < 1e-6, f"mean_gc = (G+C)/(A+C+G+T) = 12/18 (got {rec['mean_gc']})")
        check(rec["n_reads"] == "5" and rec["n_acgt_bases"] == "18", "n_reads counts both mates; Ns excluded from bases")

        # same number as UNCC's build_tables.py formula on random reads
        rng = random.Random(1)
        seqs = ["".join(rng.choice("ACGTN") for _ in range(rng.randint(50, 150))) for _ in range(3000)]
        write_fastq(r1, seqs[:1500]); write_fastq(r2, seqs[1500:])
        gc = sum(s.count("G") + s.count("C") for s in seqs); at = sum(s.count("A") + s.count("T") for s in seqs)
        run(os.path.join(PRE, "gc_content.py"), "sample", "B", r1, r2, os.path.join(t, "b.gc.tsv"))
        got = float(list(csv.DictReader(open(os.path.join(t, "b.gc.tsv")), delimiter="\t"))[0]["mean_gc"])
        check(f"{got:.6f}" == f"{gc / (gc + at):.6f}", "matches UNCC's build_tables.py GC formula")

        out = os.path.join(t, "gc_per_sample.tsv")
        p = run(os.path.join(PRE, "gc_content.py"), "combine", out, os.path.join(t, "b.gc.tsv"), row)
        lines = open(out).read().splitlines()
        check(p.returncode == 0 and lines[0] == "sample\tmean_gc\tn_reads\tn_acgt_bases" and
              [l.split("\t")[0] for l in lines[1:]] == ["A", "B"], "combine writes one sorted table")
        p = run(os.path.join(PRE, "gc_content.py"), "combine", out, row, row)
        check(p.returncode != 0, "combine refuses duplicate samples")

        print("build_gc_shuffle_table.py")
        sheet = os.path.join(t, "sheet.tsv")
        names = [f"{src}_seed{k:02d}" for src in ("LOW", "HIGH") for k in (1, 2, 3)]
        with open(sheet, "w") as fh:
            fh.write("sample\tsource\tseed\n")
            for name in names:
                src, k = name.split("_seed")
                fh.write(f"{name}\t{src}\t{int(k)}\n")

        def combined(path, samples):
            # the layout combine_bracken_outputs.py writes for <sample>.bracken inputs
            with open(path, "w") as b:
                b.write("name\ttaxonomy_id\ttaxonomy_lvl\t" + "\t".join(
                    f"{n}.bracken_num\t{n}.bracken_frac" for n in samples) + "\n")
                for genus, taxid, per_seed in (("Homo", 9605, 100), ("Bacillus", 1386, 1)):
                    b.write(f"{genus}\t{taxid}\tG\t" + "\t".join(
                        f"{per_seed * int(n[-2:])}\t0.5" for n in samples) + "\n")

        comb = os.path.join(t, "G_bracken_combined.tsv")
        combined(comb, names)
        long_out = os.path.join(t, "long.tsv.gz")
        p = run(os.path.join(PRE, "build_gc_shuffle_table.py"), "--sheet", sheet, "--combined", comb,
                "--n-seeds", "3", "--out", long_out)
        check(p.returncode == 0, "builds the long table from a Bracken combined table")
        rows = list(csv.DictReader(gzip.open(long_out, "rt"), delimiter="\t"))
        check(list(rows[0].keys()) == ["sample", "seed", "genus", "count"], "columns sample, seed, genus, count (UNCC layout)")
        check(len(rows) == 12 and rows[0] == {"sample": "HIGH", "seed": "1", "genus": "Homo", "count": "100"}
              and rows[-1] == {"sample": "LOW", "seed": "3", "genus": "Bacillus", "count": "3"},
              "one row per sample x seed x genus, using the *_num (new_est_reads) columns")
        combined(comb, [n for n in names if n != "LOW_seed02"])
        p = run(os.path.join(PRE, "build_gc_shuffle_table.py"), "--sheet", sheet, "--combined", comb,
                "--n-seeds", "3", "--out", long_out)
        check(p.returncode != 0 and "missing" in p.stderr, "fails if any replicate is missing from the table")
        p = run(os.path.join(PRE, "build_gc_shuffle_table.py"), "--sheet", sheet, "--combined", comb,
                "--n-seeds", "20", "--out", long_out)
        check(p.returncode != 0, "fails if the sheet doesn't have seeds 1..n")

    print(f"\n{'All checks passed' if failures == 0 else f'{failures} check(s) FAILED'}")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
