# TCF/LEF and REST target signatures: pre-registered RNA-seq reanalysis

Pre-registered RNA-seq reanalysis of TCF/LEF and REST target signatures in stress resilience and susceptibility. This repository collects the workflow, scripts, QC reports and results for the project. Sections are added as each part of the analysis is completed.

## Project workflow

| Stage | Folder | Status |
|---|---|---|
| Data download (SRA Toolkit), QC (fastp) and transcript quantification (Salmon), 48h group | [`Quantification/`](Quantification/) | complete |
| RNA-seq QC and differential expression (DESeq2), 48h group | [`DifferentialExpression/`](DifferentialExpression/48h) | complete |
| Target-signature enrichment (fgsea, camera, roast), 48h group | [`results/step6/`](results/step6) | complete (provisional) |
| Combined analysis across timepoints | (to be added) | planned |

Download, quantification, differential expression and enrichment analysis of the 48h group (runs SRR2182341 to SRR2182349) were performed by Nur-A-Karima Chowdhury as part of the team's divided workflow. Other parts of the project are documented separately.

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


## Differential expression (48h group)

Step 5 starts from the Step 4 Salmon quantifications of the nine NAc runs (SRR2182341 to SRR2182349) and applies QC and differential expression within the 48h time point only. Design: 3 CON, 3 RES and 3 SUS samples. Results from other time points are documented separately.

### Methods

- **Import:** `tximport` summarised the Salmon transcript estimates to genes (30,099 genes) with the Step 4 transcript-to-gene map (mm9 / Ensembl 67). All 88,315 transcript IDs in every run were found in the map. Because the default reader was blocked on the analysis computer, files were read with `read.delim`, which does not change the counts.
- **QC:** Salmon mapping rates and read counts were checked per run. PCA was run on variance-stabilised counts (`vst`, blind) and a sample-distance heatmap was drawn.
- **Outlier rule (pre-registered):** a sample is flagged for exclusion review only if it is both a PCA outlier (more than 3 scaled MAD from the median on PC1 or PC2) and has a mapping rate more than 10 percentage points below the median. A single flag does not lead to exclusion.
- **Filtering:** genes were kept if CPM was at least 1 in at least 3 samples (14,418 of 30,099 genes kept).
- **Differential expression:** DESeq2 with design `~ group`; three contrasts (RES vs SUS, SUS vs CON, RES vs CON); adjusted p-value (FDR) threshold 0.05; log2 fold changes shrunk with `ashr`. Filter and threshold were fixed before looking at results.
- **Software:** R 4.6.1, Bioconductor 3.24 (DESeq2 1.54.2, tximport 1.42.0), ashr 2.2-63. Full session details are in `de/sessionInfo.txt`.

### Results

QC: mapping rates ranged from 76.11% to 81.95%, and the Salmon read counts agreed with the ENA read counts for all 9 runs. No sample met both exclusion criteria, so all 9 samples were kept. SRR2182342, SRR2182344 and SRR2182346 were flagged by PCA only; SRR2182342 was the most separated sample.

| Contrast | Genes tested | FDR < 0.05 | Higher in first group | Higher in second group |
|---|---|---|---|---|
| RES vs SUS | 14,413 | 21 | 15 (RES) | 6 (SUS) |
| SUS vs CON | 14,413 | 71 | 44 (SUS) | 27 (CON) |
| RES vs CON | 14,413 | 57 | 38 (RES) | 19 (CON) |

"Genes tested" is the number of genes with an adjusted p-value (14,418 passed the filter; 5 per contrast have no adjusted p-value). With three samples per group, statistical power is limited, so effect sizes and uncertainty should be interpreted cautiously.

### Contents of `DifferentialExpression/48h/`

- `de/`: the three contrast tables (`RES_vs_SUS.csv`, `SUS_vs_CON.csv`, `RES_vs_CON.csv`) and `sessionInfo.txt`
- `qc/`: `sample_qc_48h.csv`, `outlier_flags_48h.csv`, `pca_48h.png`, `sample_distances_48h.png`
- `reports/`: `de_summary_48h.csv`
- `metadata/`: `step5_samples_48h.csv` (sample manifest)
- `scripts/`: `step5_48h.R`

The tximport and DESeq2 objects (`.rds`) are not stored here because of their size; they can be regenerated with the script.

## Target-signature enrichment (48 h, provisional)

TCF/LEF (69 genes) and REST (10 genes) sets, tested over 14,415 genes, 3 mice per group.

- Signed fgsea, camera and roast: no set at provisional q < 0.05.
- Absolute-statistic fgsea (sensitivity): REST, RES vs CON, NES 1.75, q = 0.006. Exploratory, no direction.
- Adjusted values are not final until all three timepoints are combined.

![48 h enrichment](results/step6/enrichment/48h/fgsea_48h_provisional_nes_v2.png)

Files: [results](results/step6/enrichment/48h), [reports](results/step6/reports), [script](logs/step6)
