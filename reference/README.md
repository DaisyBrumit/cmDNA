# reference/

External data the pipeline compares against. Nothing here is produced by the pipeline.
The paths are set in `config/pipeline.conf.sh` (`TCGA_DIR`, `TCGA_COUNTS`, `TCGA_METADATA`).

## tcga/

TCGA microbial genus counts and their sample metadata, used for the TCGA comparison panels:
pooled Daisy reads vs pooled TCGA-LUAD (and the other cancer types) per genus.

| File | Contents | Shape |
|---|---|---|
| `TableS8_T2T_KrakenUniq_BIO_Fullset.csv` | Genus read counts per TCGA sample (KrakenUniq after T2T human filtering; "BIO" genus set). Rows `sampleid`, columns genera. | 7,827 samples × 294 genera |
| `TableS9_metadata_KrakenUniq_BIO_Fullset.csv` | Metadata for the same samples, keyed by `sampleid`. `investigation` is the cancer type (e.g. `TCGA-LUAD`). Also includes `sample_type` and `experimental_strategy`. | 7,827 samples × 44 columns |

Every `sampleid` in the counts table has a metadata row. The samples span 33 cancer types,
4,734 WGS and 3,093 RNA-Seq libraries, and include primary tumours, blood-derived normals,
solid-tissue normals and metastases.

TCGA-LUAD has 395 samples:

| | RNA-Seq | WGS |
|---|---|---|
| Primary Tumor | 42 | 168 |
| Blood Derived Normal | 0 | 101 |
| Solid Tissue Normal | 9 | 75 |

UNCC's figure scripts pooled all 395 LUAD samples (`investigation == "TCGA-LUAD"`), whatever
the sample type or sequencing strategy.

**Source.** Tables S8 (genus counts) and S9 (metadata) of Sepich-Poore, G. D. et al.
*Robustness of cancer microbiome signals over a broad range of methodological variation.*
Oncogene 43, 1127–1148 (2024), as cited in the cmDNA manuscript (reference 8). They are
**not** supplementary tables of the cmDNA manuscript. Copied 2026-12-05 from UNCC's
verification bundle (`daisy-cmdna-verification/data/daisy_data.zip`, files dated 2026-06-15);
the S9 file is byte-identical to the copy in that repository's `data/` folder.

**Checksums** (`tcga/SHA256SUMS`; check with `cd reference/tcga && shasum -a 256 -c SHA256SUMS`):

| File | MD5 | SHA-256 |
|---|---|---|
| `TableS8_T2T_KrakenUniq_BIO_Fullset.csv` | `5252e96209e25ff9e84014f24ada7587` | `39a363d3e354924c4f4124f787186545a2b52af16902c3b9cc1486bb63cfdaa8` |
| `TableS9_metadata_KrakenUniq_BIO_Fullset.csv` | `50331eaec9657e4b0b59f77cc0022136` | `ce40cbf898660ea0838f529ff9aa060e1131f37fe72f4be4f2cf612cbf4cdce7` |

## random_db/

`taxon_manifest.tsv`: the taxon split of the random-DNA Kraken2 database (step 9, manuscript
Fig 9), from the October 2026 build (`daisy-cmdna-verification/synthetic_workflow/output/`).
26 fictional genera A–Z with log-normal weights; `n_sequences` 1-Mbp random sequences each
(26,000 in all, 2.6 × 10¹⁰ bp). `run_random_db.sh` stops unless a new build reproduces it
exactly, and the `bp` column is the x-axis of Fig 9C. That build's `hash.k2d` md5 was
`ca292ea379d612714915bf8d8d3e2539` (Kraken2 2.1.2).

## sample_categories.txt

Specimen type, enrichment, subject, time of day and flowcell for the 40 libraries. The
figure scripts group samples by `SpecimenType` (DNA_control, Mock_blood_draw_control, PBMC,
Plasma). Copied unchanged on 2026-12-08 from UNCC's `daisy_data.zip`
(`data/sample_categories.txt`, dated 2026-06-15). Its sample names match
`config/samples.tsv`. SHA-256
`fb32ebe007db5c05a8064db75f2de3e16d2a14f47a2cd8fac66d1f8f605d6b18`.

## kraken2/

`k2_standard_20251015.inspect.txt` is the `inspect.txt` shipped with the Kraken2 standard
database `k2_standard_20251015`: `kraken2-inspect` output with minimizer counts per taxon.
It was copied unchanged; md5 `f76e392d66c8e5cd146206023025277b`, and `standard.md5` in the
database folder should list the same md5. `make_figures.sh` takes the genus rows, column 2
(clade minimizers), to make `genus_kmers.tsv` for Figure 4. That table is byte-identical to
UNCC's `genus_kmers.tsv`. Check the file with
`cd reference/kraken2 && shasum -a 256 -c SHA256SUMS`.
