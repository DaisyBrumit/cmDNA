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

**Names.** "TableS8/S9" is the numbering of the publication these tables come from. They are
**not** supplementary tables of the cmDNA manuscript.

**Source.** Copied 2026-12-05 from UNCC's verification bundle
(`daisy-cmdna-verification/data/daisy_data.zip`, files dated 2026-06-15). The S9 file is
byte-identical to the copy in that repository's `data/` folder. **The original publication
still needs confirming:** add the citation here when known.

**Checksums** (`tcga/SHA256SUMS`; check with `cd reference/tcga && shasum -a 256 -c SHA256SUMS`):

| File | MD5 | SHA-256 |
|---|---|---|
| `TableS8_T2T_KrakenUniq_BIO_Fullset.csv` | `5252e96209e25ff9e84014f24ada7587` | `39a363d3e354924c4f4124f787186545a2b52af16902c3b9cc1486bb63cfdaa8` |
| `TableS9_metadata_KrakenUniq_BIO_Fullset.csv` | `50331eaec9657e4b0b59f77cc0022136` | `ce40cbf898660ea0838f529ff9aa060e1131f37fe72f4be4f2cf612cbf4cdce7` |
