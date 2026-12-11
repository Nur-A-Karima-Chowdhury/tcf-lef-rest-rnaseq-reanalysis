# TCF/LEF and REST target signatures: pre-registered RNA-seq reanalysis

Pre-registered RNA-seq reanalysis of TCF/LEF and REST target signatures in stress resilience and susceptibility. This repository collects the workflow, scripts, QC reports and results for the project. Sections are added as each part of the analysis is completed.

## Project workflow

| Stage | Folder | Status |
|---|---|---|
| Data download (SRA Toolkit), QC (fastp) and transcript quantification (Salmon), 48h group | [`Quantification/`](Quantification/) | complete |
| Downstream analysis | (to be added) | planned |

Download, QC and quantification of the 48h group (runs SRR2182341 to SRR2182349) were performed by Nur-A-Karima Chowdhury as part of the team's divided workflow. Other parts of the project are documented separately.

## Quantification (48h group)

Nine single-end RNA-seq runs: SRR2182341 to SRR2182349.

### Methods

- **Data:** FASTQ files were generated from SRA with the SRA Toolkit (prefetch / fasterq-dump).
- **QC:** fastp 1.4.0 in QC-only mode (no trimming or filtering). Salmon was run on the original, untrimmed reads.
- **Quantification:** Salmon 2.11.0 with `-l A --validateMappings -p 2`, using a transcriptome-only index (mm9 / Ensembl 67 cDNA, k=31).
- **Integrity checks:** ENA's compressed-file checksums do not apply to FASTQs generated from SRA. Integrity was therefore checked with a gzip test, a local MD5 file, and exact agreement of the read count with ENA's `read_count` in the file, in fastp and in Salmon.

### Results

| Run | Reads | Mapped fragments | Mapped % |
|---|---|---|---|
| SRR2182341 | 37,223,357 | 30,185,644 | 81.09 |
| SRR2182342 | 37,384,850 | 28,453,683 | 76.11 |
| SRR2182343 | 38,248,700 | 29,914,188 | 78.21 |
| SRR2182344 | 58,344,302 | 47,416,428 | 81.27 |
| SRR2182345 | 53,928,704 | 43,087,258 | 79.90 |
| SRR2182346 | 42,101,755 | 34,501,845 | 81.95 |
| SRR2182347 | 27,050,342 | 21,573,130 | 79.75 |
| SRR2182348 | 39,926,180 | 30,892,383 | 77.37 |
| SRR2182349 | 22,967,729 | 17,951,020 | 78.16 |

All 9 runs passed the read-count checks (file, fastp and Salmon agree with ENA's `read_count`). Mapping rates range from 76.11% to 81.95%. Per-run details are in `step4_manifest_48h.tsv`.

### Contents of `Quantification/`

- `quant/<run>/quant.sf`: Salmon transcript-level results (TPM and NumReads)
- `quant/<run>/meta_info.json` and `cmd_info.json`: run details (including the mapping rate) and the exact Salmon command
- `step4_manifest_48h.tsv`: per-run read counts, mapped fragments, mapping rate and PASS/FAIL status
- `qc/`: fastp HTML and JSON reports
- `logs/`: fastp and Salmon logs
- `scripts/`: scripts used to run and record each sample
-  `scripts/get_runs.sh`: SRA download and conversion of the runs (SRA Toolkit)
