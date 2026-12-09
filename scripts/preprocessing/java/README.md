# java/

UNCC's synthetic-read generator for step 8, from
`daisy-cmdna-verification/synthetic_workflow/scripts/java/org/daisy/` (July 2026 run).

**Changed in config 1.6.0.** The GC target and the read-length scale are optional arguments,
where UNCC's originals had them fixed at 0.458 and 10.7. Nothing else changed. Without the new
arguments, or with `0.458 10.7`, the reads are byte-identical to UNCC's. Step 8 regenerates
UNCC's pilot with those defaults and stops unless it matches their SHA-256s.
`scripts/tests/test_synthetic_reads.sh` checks both ways.

| File | SHA-256 (cmDNA) | UNCC original | What it does |
|---|---|---|---|
| `org/daisy/RandomReadGenerator.java` | `c78de7e379cf1ee53879502c5b05baae75013f2ab9af53d3fbcf8c2a80a96e1f` | `25be5738…e9834` | `<pairs> <r1-seed> <r2-seed> <r1.fastq.gz> <r2.fastq.gz> [<gc> <length-scale>]`. Streams independent read pairs to gzip FASTQ (L64X128MixRandom; p(G)=p(C)=gc/2, p(A)=p(T)=(1−gc)/2; length min(150, max(50, round(150 − E))), E ~ Exp(mean = length scale); quality `I`). Defaults: GC 0.458, scale 10.7. |
| `org/daisy/FastqValidator.java` | `79f12c6c1427b7fca9f37682fb630b2071b173fd97200c5eec10174eb53f7d42` | `7fb9c1d6…9e2c` | `<pairs> <r1> <r2> [<gc> <length-scale>]`. Checks pairing, record structure, bases (ACGT only), lengths 50–150, and GC and mean length. With 3 arguments it uses UNCC's gates (GC 0.458 ± 0.002, mean 138.5–141). With 5 it checks GC within 0.002 of the target and mean length within 1 bp of the model's expected mean (139.305 bp for scale 10.7). |

`run_synthetic_reads.sh` compiles them with the `cmdna-java-17` env at run time.
UNCC's `CancerAnalysis.java` is replaced by `../synthetic_vs_tcga.py`, which gives the same numbers.
