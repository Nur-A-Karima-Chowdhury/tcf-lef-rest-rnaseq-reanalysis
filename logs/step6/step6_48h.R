
# Set the project directory
proj <- "D:/Projects/ibc2027_tf_signatures"

# Read the sample metadata
meta_all <- read.csv(
  file.path(proj, "metadata", "nac_runs.csv"),
  stringsAsFactors = FALSE
)

# Check available timepoint labels
sort(unique(meta_all$time))

# Check sample numbers by region, timepoint and group
table(meta_all$region, meta_all$time, meta_all$group)

# Check available Salmon quantification folders
list.dirs(
  file.path(proj, "results", "step4", "quant"),
  recursive = FALSE,
  full.names = FALSE
)



proj <- "/mnt/d/Projects/ibc2027_tf_signatures"   # R inside WSL
if (!dir.exists(proj)) proj <- "D:/Projects/ibc2027_tf_signatures"   # Windows R/RStudio
stopifnot(dir.exists(proj))

tp_key <- "48h"
contrasts <- c("RES_vs_SUS", "SUS_vs_CON", "RES_vs_CON")

sample_file <- file.path(proj, "metadata", paste0("step5_samples_", tp_key, ".csv"))

need <- c(
  file.path(proj, "results/step5/de", tp_key, paste0(contrasts, ".csv")),
  sample_file,
  file.path(proj, "results/step5/intermediate", paste0("tximport_", tp_key, ".rds")),
  file.path(proj, "metadata/signatures/signatures_v1.rds"),
  file.path(proj, "results/step6/intermediate/signature_gene_id_map_v1_gtf.csv")
)
print(data.frame(exists = file.exists(need), file = sub(proj, "", need, fixed = TRUE)))

print(list.files(file.path(proj, "results/step5"), recursive = TRUE))

if (file.exists(sample_file)) print(table(read.csv(sample_file)$group))

print(sapply(c("fgsea", "limma", "edgeR", "ggplot2"), requireNamespace, quietly = TRUE))



if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("fgsea", "limma", "edgeR"), update = FALSE, ask = FALSE)
sapply(c("fgsea", "limma", "edgeR"), requireNamespace, quietly = TRUE)



proj <- "D:/Projects/ibc2027_tf_signatures"
tp_key <- "48h"
contrasts <- c("RES_vs_SUS", "SUS_vs_CON", "RES_vs_CON")

# 1. search for the frozen signature files
print(list.files(c(dirname(proj), file.path(Sys.getenv("USERPROFILE"), "Downloads")),
                 pattern = "signatures_v1.*\\.rds$|signature_gene_id_map_v1.*\\.csv$",
                 recursive = TRUE, full.names = TRUE))

# 2. load DE tables and build the common gene universe
de_dir <- file.path(proj, "results/step5/de", tp_key)
de_list <- lapply(setNames(contrasts, contrasts), function(x)
  read.csv(file.path(de_dir, paste0(x, ".csv")), stringsAsFactors = FALSE))

stopifnot(all(vapply(de_list, function(d)
  all(c("gene_id", "stat") %in% names(d)) && !anyDuplicated(d$gene_id), logical(1))))

universe <- Reduce(intersect, lapply(de_list, function(d)
  d$gene_id[!is.na(d$gene_id) & is.finite(d$stat)]))

ranked <- lapply(de_list, function(d) {
  d <- d[d$gene_id %in% universe, ]
  sort(setNames(d$stat, d$gene_id), decreasing = TRUE)
})

print(sapply(de_list, nrow))
cat("Common finite-statistic genes:", length(universe), "\n")
print(head(universe))


dir.create(file.path(proj, "metadata/signatures"), recursive = TRUE, showWarnings = FALSE)
sig_path <- file.path(proj, "metadata/signatures/signatures_v1.rds")
file.copy(file.path(Sys.getenv("USERPROFILE"), "Downloads", "signatures_v1.rds"),
          sig_path, overwrite = FALSE)

sig_obj <- readRDS(sig_path)
cat("Source:", sig_obj$primary_source, "\n")
cat("Date:", as.character(sig_obj$date), "\n")
print(lengths(sig_obj$sigs))


library(limma)
library(edgeR)

meta <- read.csv(file.path(proj, "metadata", "step5_samples_48h.csv"), stringsAsFactors = FALSE)
txi <- readRDS(file.path(proj, "results/step5/intermediate/tximport_48h.rds"))
counts <- txi$counts

stopifnot(all(colnames(counts) %in% meta$Run))
meta <- meta[match(colnames(counts), meta$Run), ]
meta$group <- factor(meta$group, levels = c("CON", "RES", "SUS"))
rownames(meta) <- meta$Run

dge <- DGEList(counts = counts)
keep <- rowSums(cpm(dge, normalized.lib.sizes = FALSE) >= 1) >= min(table(meta$group))
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")

design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- levels(meta$group)
v <- voom(dge, design, plot = FALSE)

cat("Genes kept:", sum(keep), "of", length(keep), "\n")
cat("Ranked genes missing from voom:", length(setdiff(universe, rownames(v$E))), "\n")




missing <- setdiff(universe, rownames(v$E))
cpm_raw <- cpm(DGEList(counts = counts), normalized.lib.sizes = FALSE)

print(data.frame(gene_id = missing,
                 samples_cpm_ge1 = rowSums(cpm_raw[missing, , drop = FALSE] >= 1),
                 max_cpm = round(apply(cpm_raw[missing, , drop = FALSE], 1, max), 2)))
print(round(counts[missing, , drop = FALSE]))




library(limma); library(edgeR); library(fgsea)

proj <- "D:/Projects/ibc2027_tf_signatures"
tp_key <- "48h"
contrasts <- c("RES_vs_SUS", "SUS_vs_CON", "RES_vs_CON")


map_path <- file.path(proj, "results/step6/intermediate/signature_gene_id_map_v1_gtf.csv")
dir.create(dirname(map_path), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(map_path)) stopifnot(file.copy(
  file.path(Sys.getenv("USERPROFILE"), "Downloads", "signature_gene_id_map_v1_gtf.csv"), map_path))


de_list <- lapply(setNames(contrasts, contrasts), function(x)
  read.csv(file.path(proj, "results/step5/de", tp_key, paste0(x, ".csv"))))
universe <- Reduce(intersect, lapply(de_list, function(d) d$gene_id[is.finite(d$stat)]))

meta <- read.csv(file.path(proj, "metadata/step5_samples_48h.csv"))
counts <- readRDS(file.path(proj, "results/step5/intermediate/tximport_48h.rds"))$counts
meta <- meta[match(colnames(counts), meta$Run), ]
meta$group <- factor(meta$group, levels = c("CON", "RES", "SUS"))
dge <- DGEList(counts = counts)
keep <- rowSums(cpm(dge, normalized.lib.sizes = FALSE) >= 1) >= min(table(meta$group))
dge <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE], method = "TMM")
design <- model.matrix(~ 0 + group, data = meta)
colnames(design) <- levels(meta$group)
v <- voom(dge, design)

universe_48h <- intersect(universe, rownames(v$E))
stopifnot(length(universe_48h) == 14415)
ranked <- lapply(de_list, function(d) {
  d <- d[d$gene_id %in% universe_48h, ]
  sort(setNames(d$stat, d$gene_id), decreasing = TRUE)
})


log_file <- file.path(proj, "DECISIONS.md")
if (!file.exists(log_file) || !any(grepl("48h Step 6 working decisions", readLines(log_file))))
  cat("\n## 48h Step 6 working decisions (", as.character(Sys.Date()), ", pending lead approval)\n",
      "- Universe: 14415 genes; 3 DESeq2-ranked genes fail the CPM filter. Threshold unchanged.\n",
      "- camera/roast: v[ids, ] (keeps voom weights); guide's v$E version also run.\n",
      "- Signatures: frozen v1 object unchanged; stored source B-DoRothEA (prereg says A-C).\n",
      "- Reference (M39 vs mm9 Ensembl 67): unresolved.\n",
      sep = "", file = log_file, append = TRUE)




set.seed(20261219)
primary <- do.call(rbind, lapply(contrasts, function(cn) {
  z <- fgsea(gene_sets, ranked[[cn]], minSize = 10, maxSize = 500, eps = 0)
  z$contrast <- cn
  z$timepoint <- tp_key
  z
}))
primary$padj_timepoint_provisional <- p.adjust(primary$pval, method = "BH")
primary$leadingEdge <- vapply(primary$leadingEdge, paste, "", collapse = ";")
print(as.data.frame(primary)[, c("contrast", "pathway", "size", "NES", "pval",
                                 "padj_timepoint_provisional")])
out <- file.path(out_dir, "fgsea_primary_signed_48h.csv")
if (file.exists(out)) stop("Output exists; inspect before replacing.")
write.csv(primary, out, row.names = FALSE)



run_tests <- function(use_weights) {
  set.seed(20261219)
  cm <- makeContrasts(RES_vs_SUS = RES - SUS, SUS_vs_CON = SUS - CON,
                      RES_vs_CON = RES - CON, levels = design)
  cam <- list(); ro <- list()
  for (cn in contrasts) {
    ids <- names(ranked[[cn]])
    y <- if (use_weights) v[ids, ] else v$E[ids, ]
    idx <- lapply(gene_sets, function(g) which(ids %in% g))
    a <- camera(y, idx, design, contrast = cm[, cn], inter.gene.cor = 0.01)
    b <- mroast(y, idx, design, contrast = cm[, cn], nrot = 9999)
    cam[[cn]] <- data.frame(a, signature = rownames(a), contrast = cn, timepoint = tp_key)
    ro[[cn]] <- data.frame(b, signature = rownames(b), contrast = cn, timepoint = tp_key)
  }
  cam <- do.call(rbind, cam); ro <- do.call(rbind, ro)
  cam$padj_timepoint_provisional <- p.adjust(cam$PValue, "BH")
  ro$padj_mixed_timepoint_provisional <- p.adjust(ro$PValue.Mixed, "BH")
  list(camera = cam, roast = ro)
}
main <- run_tests(TRUE)
guide <- run_tests(FALSE)

set.seed(20261219)
absolute <- do.call(rbind, lapply(contrasts, function(cn) {
  z <- fgsea(gene_sets, sort(abs(ranked[[cn]]), decreasing = TRUE),
             minSize = 10, maxSize = 500, eps = 0, scoreType = "pos")
  z$contrast <- cn; z$timepoint <- tp_key; z
}))
absolute$padj_timepoint_provisional <- p.adjust(absolute$pval, "BH")
absolute$leadingEdge <- vapply(absolute$leadingEdge, paste, "", collapse = ";")

save_new <- function(x, name) {
  f <- file.path(out_dir, name)
  if (file.exists(f)) stop("Exists: ", f)
  write.csv(x, f, row.names = FALSE)
}
save_new(main$camera, "camera_48h.csv")
save_new(main$roast, "roast_48h.csv")
save_new(guide$camera, "camera_48h_guide_vE.csv")
save_new(guide$roast, "roast_48h_guide_vE.csv")
save_new(absolute, "fgsea_sensitivity_absolute_48h.csv")

print(main$camera[, c("contrast", "signature", "Direction", "PValue", "padj_timepoint_provisional")], row.names = FALSE)
print(main$roast[, c("contrast", "signature", "PValue.Mixed", "padj_mixed_timepoint_provisional")], row.names = FALSE)
print(as.data.frame(absolute)[, c("contrast", "pathway", "NES", "pval", "padj_timepoint_provisional")], row.names = FALSE)


library(ggplot2)

pick <- function(x, label) data.frame(contrast = x$contrast, pathway = x$pathway,
                                      analysis = label, NES = x$NES, q = x$padj_timepoint_provisional)
plot_data <- rbind(pick(primary, "Signed primary"),
                   pick(absolute, "Absolute-statistic sensitivity"))
plot_data$contrast <- factor(plot_data$contrast, levels = contrasts)
plot_data$pathway <- factor(plot_data$pathway, levels = c("TCFLEF", "REST"))
plot_data$analysis <- factor(plot_data$analysis,
                             levels = c("Signed primary", "Absolute-statistic sensitivity"))

p <- ggplot(plot_data, aes(contrast, NES, color = q < 0.05)) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_point(size = 3) +
  geom_text(aes(label = sprintf("q=%.3f", q)), vjust = -0.9, size = 3, show.legend = FALSE) +
  facet_grid(pathway ~ analysis, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.30))) +
  scale_color_manual(values = c("TRUE" = "#C43C39", "FALSE" = "#356A9A"),
                     labels = c("TRUE" = "Provisional q < 0.05", "FALSE" = "Provisional q >= 0.05")) +
  labs(title = "Target-set enrichment at 48h (n = 3 per group)",
       subtitle = "Per-timepoint adjusted values are provisional",
       x = "Comparison", y = "Normalized enrichment score", color = NULL) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
print(p)

for (ext in c("png", "pdf")) {
  f <- file.path(out_dir, paste0("fgsea_48h_provisional_nes_v2.", ext))
  if (!file.exists(f)) ggsave(f, p, width = 9, height = 6, dpi = 300)
}

report_dir <- file.path(proj, "results/step6/reports")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
note <- file.path(report_dir, "step6_48h_note.md")
if (!file.exists(note)) writeLines(c(
  "# Step 6, 48h (provisional)",
  "- Mice: CON 3, RES 3, SUS 3 (low power).",
  "- Universe: 14415 genes. Mapped sets: TCFLEF 69, REST 10.",
  "- Methods: signed fgsea (primary), absolute-statistic fgsea, camera, mroast; seed 20261219.",
  "- Signed fgsea, camera, roast: no set with provisional BH q < 0.05.",
  "- Absolute fgsea: REST in RES_vs_CON, NES 1.75, p 0.001, q 0.006 (no direction; exploratory).",
  "- Pending: lead approval of universe and weights; reference annotation; signature source label.",
  "- Final 18-test adjustment waits for all three timepoints.",
  paste("- Outputs:", paste(list.files(out_dir), collapse = ", "))), note)

writeLines(capture.output(sessionInfo()), file.path(report_dir, "sessionInfo_step6_48h.txt"))
cat("Guide v$E version, smallest q: camera", min(guide$camera$padj_timepoint_provisional),
    "roast", min(guide$roast$padj_mixed_timepoint_provisional), "\n")




proj <- "D:/Projects/ibc2027_tf_signatures"
up <- "D:/Projects/step6_upload"

files <- c(list.files(file.path(proj, "results/step6/enrichment/48h"), full.names = TRUE),
           list.files(file.path(proj, "results/step6/reports"), pattern = "48h", full.names = TRUE))
dest <- file.path(up, sub(paste0(proj, "/"), "", files, fixed = TRUE))
for (d in unique(dirname(dest))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
file.copy(files, dest)

file.copy(file.path(proj, "DECISIONS.md"),
          file.path(up, "results/step6/reports/decisions_step6_48h.md"))
dir.create(file.path(up, "logs/step6"), recursive = TRUE, showWarnings = FALSE)

print(list.files(up, recursive = TRUE))