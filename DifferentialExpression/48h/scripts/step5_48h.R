proj <- "D:/Projects/ibc2027_tf_signatures"

time_value <- "48h"
tag <- "48h"
quant_time_dir <- "48h"
expected_per_group <- 3

needed <- c("tximport", "DESeq2", "ashr", "jsonlite", "ggplot2")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse=", "))
library(tximport); library(DESeq2); library(ashr)
library(jsonlite); library(ggplot2)

meta_all <- read.csv(file.path(proj, "metadata", "nac_runs.csv"),
                     stringsAsFactors=FALSE)
required_cols <- c("Run", "region", "group", "time", "include")
if (!all(required_cols %in% names(meta_all)))
  stop("Metadata lacks required columns: ",
       paste(setdiff(required_cols, names(meta_all)), collapse=", "))
include_flag <- !is.na(meta_all$include) &
  tolower(trimws(as.character(meta_all$include))) == "true"
meta_tp <- meta_all[meta_all$region == "NAc" &
                      meta_all$time == time_value & include_flag, , drop=FALSE]
if (!nrow(meta_tp)) stop("No included NAc samples match time_value; check label.")
meta_tp$group <- factor(meta_tp$group, levels=c("CON", "RES", "SUS"))
print(table(meta_tp$group))
expected <- c(CON=expected_per_group, RES=expected_per_group,
              SUS=expected_per_group)
observed <- table(meta_tp$group)
if (!all(names(expected) %in% names(observed)) ||
    any(observed[names(expected)] != expected))
  stop("Group counts differ from expected design; review metadata.")
rownames(meta_tp) <- meta_tp$Run
print(meta_tp[, c("Run", "group", "time")])
quant_dir <- file.path(proj, "results", "step4", "quant", quant_time_dir)
quant_files <- file.path(quant_dir, meta_tp$Run, "quant.sf")
names(quant_files) <- meta_tp$Run
quant_check <- data.frame(Run=meta_tp$Run, QuantFile=quant_files,
                          Exists=file.exists(quant_files),
                          SizeBytes=ifelse(file.exists(quant_files),
                                           file.info(quant_files)$size, NA))
print(quant_check)
if (!all(quant_check$Exists) || any(quant_check$SizeBytes <= 0, na.rm=TRUE))
  stop("A quant.sf is missing or empty; resolve Step 4 first.")
meta_files <- file.path(quant_dir, meta_tp$Run, "aux_info", "meta_info.json")
if (!all(file.exists(meta_files))) stop("A Salmon meta_info.json is missing.")
cat("Sections 1-2 passed.\n")




sample_file <- file.path(proj, "metadata", paste0("step5_samples_", tag, ".csv"))
intermediate_dir <- file.path(proj, "results", "step5", "intermediate")
qc_dir <- file.path(proj, "results", "step5", "qc", tag)
de_dir <- file.path(proj, "results", "step5", "de", tag)
report_dir <- file.path(proj, "results", "step5", "reports", tag)
for (d in c(intermediate_dir, qc_dir, de_dir, report_dir))
  dir.create(d, recursive=TRUE, showWarnings=FALSE)

contrast_names <- c("RES_vs_SUS", "SUS_vs_CON", "RES_vs_CON")
expected_outputs <- c(sample_file,
                      file.path(intermediate_dir, paste0("tximport_", tag, ".rds")),
                      file.path(qc_dir, paste0("sample_qc_", tag, ".csv")),
                      file.path(qc_dir, paste0("outlier_flags_", tag, ".csv")),
                      file.path(qc_dir, paste0("pca_", tag, ".png")),
                      file.path(qc_dir, paste0("sample_distances_", tag, ".png")),
                      file.path(de_dir, paste0("dds_", tag, ".rds")),
                      file.path(de_dir, "sessionInfo.txt"),
                      file.path(report_dir, paste0("de_summary_", tag, ".csv")),
                      file.path(de_dir, paste0(contrast_names, ".csv")))
if (any(file.exists(expected_outputs))) {
  print(expected_outputs[file.exists(expected_outputs)])
  stop("Output exists. Inspect it and choose a new tag/location; do not overwrite blindly.")
}
sample_table <- meta_tp[, c("Run", "region", "group", "time"), drop=FALSE]
write.csv(sample_table, sample_file, row.names=FALSE)
cat("Saved sample table:", sample_file, "\n"
    
    
    
    
    
    
    
    
    tx2gene <- read.delim(file.path(proj, "metadata",
                                    "tx2gene_mm9_ensembl67.tsv"), header=FALSE,
                          col.names=c("TXNAME", "GENEID"), stringsAsFactors=FALSE)
    if (anyDuplicated(tx2gene$TXNAME)) stop("Duplicate transcript in tx2gene map.")
    quant_ids <- lapply(quant_files, function(f)
      read.delim(f, stringsAsFactors=FALSE)$Name)
    unmatched <- lapply(quant_ids, setdiff, y=tx2gene$TXNAME)
    coverage <- data.frame(Run=names(quant_ids),
                           QuantTranscriptIDs=lengths(quant_ids),
                           UnmatchedIDs=lengths(unmatched))
    print(coverage)
    if (any(coverage$UnmatchedIDs > 0)) stop("Transcript map coverage is incomplete.")
    txi <- tximport(quant_files, type="salmon", tx2gene=tx2gene,
                    ignoreTxVersion=FALSE)
    if (!identical(colnames(txi$counts), meta_tp$Run))
      stop("Imported count columns do not match metadata sample order.")
    saveRDS(txi, file.path(intermediate_dir, paste0("tximport_", tag, ".rds")))
    cat("Imported gene matrix:", dim(txi$counts), "\n")
    
    
    remove.packages("vroom")
    install.packages("vroom", repos = "https://packagemanager.posit.co/cran/2026-06-01")
    library(vroom)
    
    exists("meta_tp"); exists("quant_files"); exists("tx2gene"); exists("intermediate_dir")
    
    
    
    library(tximport)
    txi <- tximport(quant_files, type="salmon", tx2gene=tx2gene,
                    ignoreTxVersion=FALSE, importer=read.delim)
    if (!identical(colnames(txi$counts), meta_tp$Run))
      stop("Imported count columns do not match metadata sample order.")
    saveRDS(txi, file.path(intermediate_dir, paste0("tximport_", tag, ".rds")))
    cat("Imported gene matrix:", dim(txi$counts), "\n")
    
    txi <- tximport(quant_files, type="salmon", tx2gene=tx2gene,
                    ignoreTxVersion=FALSE, importer=read.delim)
    if (!identical(colnames(txi$counts), meta_tp$Run))
      stop("Imported count columns do not match metadata sample order.")
    saveRDS(txi, file.path(intermediate_dir, paste0("tximport_", tag, ".rds")))
    cat("Imported gene matrix:", dim(txi$counts), "\n")
    
    
    library(DESeq2); library(jsonlite); library(ggplot2)
    
    
    salmon_qc <- lapply(meta_files, jsonlite::fromJSON)
    qc <- data.frame(Run=meta_tp$Run, group=meta_tp$group, time=meta_tp$time,
                     ProcessedReads=vapply(salmon_qc, function(x) as.numeric(x$num_processed), 0),
                     MappedReads=vapply(salmon_qc, function(x) as.numeric(x$num_mapped), 0))
    qc$MappingRatePercent <- 100 * qc$MappedReads / qc$ProcessedReads
    if ("read_count" %in% names(meta_tp)) {
      qc$ENA_ReadCount <- as.numeric(meta_tp$read_count)
      qc$ReadCountMatchesENA <- qc$ProcessedReads == qc$ENA_ReadCount
    }
    print(qc)
    write.csv(qc, file.path(qc_dir, paste0("sample_qc_", tag, ".csv")), row.names=FALSE)
    
    dds_qc <- DESeqDataSetFromTximport(txi, colData=meta_tp, design=~group)
    vsd <- vst(dds_qc, blind=TRUE)
    pca_data <- plotPCA(vsd, intgroup="group", returnData=TRUE)
    pca_data$Run <- rownames(pca_data)
    percent_var <- round(100 * attr(pca_data, "percentVar"))
    pca_plot <- ggplot(pca_data, aes(PC1, PC2, color=group)) +
      geom_point(size=3) +
      geom_text(aes(label=Run), show.legend=FALSE, vjust=-0.8, size=3) +
      scale_x_continuous(expand=expansion(mult=0.12)) +
      scale_y_continuous(expand=expansion(mult=0.12)) +
      labs(title=paste(tag, "NAc sample PCA"),
           x=paste0("PC1: ", percent_var[1], "%"),
           y=paste0("PC2: ", percent_var[2], "%")) + theme_bw()
    ggsave(file.path(qc_dir, paste0("pca_", tag, ".png")), pca_plot,
           width=8, height=6, dpi=300)
    
    sample_dist <- as.matrix(dist(t(assay(vsd))))
    png(file.path(qc_dir, paste0("sample_distances_", tag, ".png")),
        width=1400, height=1200, res=160)
    heatmap(sample_dist, symm=TRUE, scale="none", margins=c(9, 9),
            main=paste(tag, "NAc sample distances"))
    dev.off()
    
    
    
    
    mad_outlier <- function(x) {
      spread <- mad(x, constant=1.4826, na.rm=TRUE)
      if (!is.finite(spread) || spread == 0) return(rep(FALSE, length(x)))
      abs(x - median(x, na.rm=TRUE)) > 3 * spread
    }
    pca_flags <- data.frame(Run=pca_data$Run, PC1=pca_data$PC1, PC2=pca_data$PC2,
                            PCAFlag=mad_outlier(pca_data$PC1) | mad_outlier(pca_data$PC2))
    flags <- merge(qc, pca_flags, by="Run", sort=FALSE)
    map_median <- median(flags$MappingRatePercent, na.rm=TRUE)
    flags$LowMappingFlag <- flags$MappingRatePercent < (map_median - 10)
    flags$BothFlags <- flags$PCAFlag & flags$LowMappingFlag
    print(flags[, c("Run", "PC1", "PC2", "MappingRatePercent",
                    "PCAFlag", "LowMappingFlag", "BothFlags")])
    write.csv(flags, file.path(qc_dir, paste0("outlier_flags_", tag, ".csv")), row.names=FALSE)
    if (any(flags$BothFlags))
      stop("Sample meets both preregistered criteria. Review and document before DE.")

    
    
    
    
    
    
    
    
    
    dds <- DESeqDataSetFromTximport(txi, colData=meta_tp, design=~group)
    count_matrix <- counts(dds, normalized=FALSE)
    library_sizes <- colSums(count_matrix)
    cpm <- sweep(count_matrix, 2, library_sizes, "/") * 1e6
    minimum_group_size <- min(table(meta_tp$group))
    keep_gene <- rowSums(cpm >= 1) >= minimum_group_size
    cat("Genes before filter:", nrow(dds), "\n")
    cat("Genes kept:", sum(keep_gene), "\n")
    cat("Filter: CPM >= 1 in at least", minimum_group_size, "samples\n")
    dds <- DESeq(dds[keep_gene, ])
    
    contrasts <- list(RES_vs_SUS=c("group", "RES", "SUS"),
                      SUS_vs_CON=c("group", "SUS", "CON"),
                      RES_vs_CON=c("group", "RES", "CON"))
    summary_rows <- vector("list", length(contrasts))
    names(summary_rows) <- names(contrasts)
    for (contrast_name in names(contrasts)) {
      contrast_vec <- contrasts[[contrast_name]]
      res <- results(dds, contrast=contrast_vec, alpha=0.05)
      shrunk <- lfcShrink(dds, contrast=contrast_vec, res=res, type="ashr")
      tab <- as.data.frame(res)
      tab$gene_id <- rownames(tab)
      tab$log2FoldChange_shrunken <- shrunk$log2FoldChange
      tab <- tab[, c("gene_id", setdiff(names(tab), "gene_id"))]
      write.csv(tab, file.path(de_dir, paste0(contrast_name, ".csv")),
                row.names=FALSE)
      sig <- !is.na(tab$padj) & tab$padj < 0.05
      summary_rows[[contrast_name]] <- data.frame(
        Timepoint=tag, Contrast=contrast_name, GenesInTable=nrow(tab),
        GenesWithAdjustedP=sum(!is.na(tab$padj)), GenesFDRBelow0_05=sum(sig),
        HigherInFirstGroup=sum(sig & tab$log2FoldChange_shrunken > 0, na.rm=TRUE),
        HigherInSecondGroup=sum(sig & tab$log2FoldChange_shrunken < 0, na.rm=TRUE))
    }
    de_summary <- do.call(rbind, summary_rows)
    print(de_summary)
    saveRDS(dds, file.path(de_dir, paste0("dds_", tag, ".rds")))
    write.csv(de_summary, file.path(report_dir, paste0("de_summary_", tag, ".csv")),
              row.names=FALSE)
    writeLines(capture.output(sessionInfo()), file.path(de_dir, "sessionInfo.txt"))
    cat("Finished:", tag, "\nQC:", qc_dir, "\nDE:", de_dir,
        "\nSummary:", report_dir, "\n")
    
    
    
    
    
    
    
    out <- c(sample_file,
             file.path(intermediate_dir, paste0("tximport_", tag, ".rds")),
             file.path(qc_dir, paste0("sample_qc_", tag, ".csv")),
             file.path(qc_dir, paste0("outlier_flags_", tag, ".csv")),
             file.path(qc_dir, paste0("pca_", tag, ".png")),
             file.path(qc_dir, paste0("sample_distances_", tag, ".png")),
             file.path(de_dir, paste0("dds_", tag, ".rds")),
             file.path(de_dir, "sessionInfo.txt"),
             file.path(report_dir, paste0("de_summary_", tag, ".csv")),
             file.path(de_dir, paste0(contrast_names, ".csv")))
    data.frame(File=basename(out), Exists=file.exists(out),
               Size=file.info(out)$size)