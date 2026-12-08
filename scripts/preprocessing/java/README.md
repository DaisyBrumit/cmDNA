# java/

UNCC's synthetic-read generator for step 8, copied **unchanged** from
`daisy-cmdna-verification/synthetic_workflow/scripts/java/org/daisy/` (July 2026 run).
Do not edit these files: step 8 checks that they regenerate UNCC's pilot reads byte for byte.

| File | SHA-256 | What it does |
|---|---|---|
| `org/daisy/RandomReadGenerator.java` | `25be573867877942b1ebf4c6da4e1f4bfe2a4fe6761aa0bd1d35906cb05e9834` | Streams N independent read pairs to gzip FASTQ (L64X128MixRandom; p(A)=p(T)=0.271, p(G)=p(C)=0.229; length min(150, max(50, round(150 − E))), E ~ Exp(mean 10.7); quality `I`) |
| `org/daisy/FastqValidator.java` | `7fb9c1d6a777954a8205765fb9614845f5449345d0c1a40f97c9630229869e2c` | Checks pairing, record structure, bases (ACGT only), lengths 50–150, GC 0.458 ± 0.002, mean length 138.5–141 |

`run_synthetic_reads.sh` compiles them with the `cmdna-java-17` env at run time.
UNCC's `CancerAnalysis.java` is replaced by `../synthetic_vs_tcga.py`, which gives the same numbers.
