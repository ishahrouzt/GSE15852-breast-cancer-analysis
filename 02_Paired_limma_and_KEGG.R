# ==============================================================================
# Project: Identification of Differentially Expressed Genes (DEGs) and
#          Dysregulated Signaling Pathways in Breast Cancer (Paired Analysis)
# Dataset: GSE15852 (NCBI GEO) | Platform: Affymetrix HG-U133A (GPL96)
# Preprocessing Note: GEO Series Matrix provides MAS5.0 Signal intensities;
#          log2 transformation is applied here to reduce skewness and improve
#          distributional properties (NOT equivalent to RMA from raw .CEL files).
# Samples: 86 Paired Clinical Samples (43 Tumor vs. 43 Adjacent Normal Tissues)
# ==============================================================================

library(GEOquery)
library(Biobase)
library(limma)
library(EnhancedVolcano)
library(gprofiler2)
library(ggplot2)

# ------------------------------------------------------------------------------
# 1. Data Retrieval, Alignment Check & Log2 Verification
# ------------------------------------------------------------------------------
gse <- getGEO("GSE15852", GSEMatrix = TRUE)
eset <- gse[[1]]

expr <- exprs(eset)
pdata <- pData(eset)

# Explicitly verify that sample columns in expr match rows in pdata
stopifnot(identical(colnames(expr), rownames(pdata)))
cat("Sample alignment verified: colnames(expr) match rownames(pdata).\n")

# Verify and apply log2 transformation
cat("Raw expression range:", range(expr, na.rm = TRUE), "\n")
if (max(expr, na.rm = TRUE) > 100) {
  expr[expr <= 0] <- NA
  expr <- log2(expr)
  cat("Applied log2 transformation. New range:", range(expr, na.rm = TRUE), "\n")
} else {
  cat("Data appears to already be log2-transformed.\n")
}

# ------------------------------------------------------------------------------
# 2. Extract Patient IDs & Build Paired Design Matrix (limma)
# ------------------------------------------------------------------------------
# Extract group (Normal vs. Tumor) from title
groups <- ifelse(grepl("Normal", pdata$title, ignore.case = TRUE), "Normal", "Tumor")
groups <- factor(groups, levels = c("Normal", "Tumor"))

# Extract paired Patient ID from sample title (e.g., "Normal BC0043N" -> "BC0043")
patient_raw <- sub("^(Normal|Cancer)\\s+", "", pdata$title)
patient_id <- sub("[NT]$", "", patient_raw)
patient <- factor(patient_id)

# Sanity checks: confirm 43 patients, each with exactly 2 samples (1 Normal, 1 Tumor)
cat("Number of unique patients:", nlevels(patient), "\n")
print(table(groups))
stopifnot(all(table(patient) == 2))
stopifnot(all(rowSums(table(patient, groups) == 1) == 2))
cat("Pairing integrity verified: all 43 patients have 1 Normal and 1 Tumor sample.\n")

# Paired linear model design: controls for baseline differences between patients
design <- model.matrix(~ patient + groups)

fit <- lmFit(expr, design)
fit2 <- eBayes(fit)

# Extract Tumor vs. Normal coefficient (groupsTumor) with BH (FDR) correction
results_paired <- topTable(
  fit2,
  coef = "groupsTumor",
  adjust.method = "BH",
  number = Inf,
  sort.by = "P"
)

# Annotate probes with Gene Symbols from GPL96
fdata <- fData(eset)
results_paired$Gene_Symbol <- fdata[rownames(results_paired), "Gene Symbol"]

# Preview top 20 paired DEGs
head(results_paired, 20)

# Save paired DEG results
write.csv(results_paired, file = "Breast_Cancer_DEGS_Paired_Result.csv", row.names = TRUE)

# ------------------------------------------------------------------------------
# 3. Volcano Plot (Paired Model)
# ------------------------------------------------------------------------------
results_paired$Label <- ifelse(
  is.na(results_paired$Gene_Symbol) | results_paired$Gene_Symbol == "",
  rownames(results_paired),
  results_paired$Gene_Symbol
)

volcano_plot <- EnhancedVolcano(
  results_paired,
  lab = results_paired$Label,
  x = "logFC",
  y = "adj.P.Val",
  title = "Paired Volcano Plot: Breast Cancer vs Normal Tissue",
  subtitle = "Dataset: GSE15852 (Paired limma model, n = 43 pairs)",
  pCutoff = 0.01,
  FCcutoff = 1.5,
  pointSize = 2.5,
  labSize = 3.5,
  col = c("grey30", "royalblue", "red2", "red2"),
  legendLabels = c("NS", "Log2 FC", "adj.P.Val", "adj.P.Val and log2 FC"),
  legendPosition = "right",
  drawConnectors = FALSE
)

ggsave("Volcano_Plot_GSE15852_Paired.png", plot = volcano_plot, width = 10, height = 7, dpi = 300)

# ------------------------------------------------------------------------------
# 4. Separate KEGG Pathway Enrichment (Up-regulated, Down-regulated, & Combined)
# ------------------------------------------------------------------------------
clean_genes <- function(gene_vec) {
  genes <- unlist(strsplit(as.character(gene_vec), "///"))
  genes <- trimws(genes)
  genes <- genes[!is.na(genes) & genes != "" & genes != "---"]
  unique(genes)
}

sig_up   <- subset(results_paired, adj.P.Val < 0.01 & logFC > 1.5)
sig_down <- subset(results_paired, adj.P.Val < 0.01 & logFC < -1.5)
sig_all  <- subset(results_paired, adj.P.Val < 0.01 & abs(logFC) > 1.5)

genes_up   <- clean_genes(sig_up$Gene_Symbol)
genes_down <- clean_genes(sig_down$Gene_Symbol)
genes_all  <- clean_genes(sig_all$Gene_Symbol)

cat(sprintf("Significant probes | All: %d | Up: %d | Down: %d\n",
            nrow(sig_all), nrow(sig_up), nrow(sig_down)))
cat(sprintf("Unique gene symbols | All: %d | Up: %d | Down: %d\n",
            length(genes_all), length(genes_up), length(genes_down)))

run_kegg <- function(gene_vec, out_csv, out_png) {
  res <- gost(
    query = gene_vec,
    organism = "hsapiens",
    sources = c("KEGG"),
    correction_method = "g_SCS",
    significant = TRUE
  )
  if (!is.null(res) && !is.null(res$result) && nrow(res$result) > 0) {
    tbl <- res$result
    tbl$parents <- sapply(tbl$parents, paste, collapse = "; ")
    write.csv(tbl, file = out_csv, row.names = FALSE)
    p <- gostplot(res, capped = TRUE, interactive = FALSE)
    ggsave(out_png, plot = p, width = 10, height = 6, dpi = 300)
    return(tbl[, c("term_name", "p_value", "intersection_size")])
  } else {
    message("No significant KEGG pathways found for ", out_csv)
    return(NULL)
  }
}

kegg_all  <- run_kegg(genes_all,  "KEGG_Paired_Combined.csv", "Manhattan_KEGG_Paired_Combined.png")
kegg_up   <- run_kegg(genes_up,   "KEGG_Paired_Up.csv",       "Manhattan_KEGG_Paired_Up.png")
kegg_down <- run_kegg(genes_down, "KEGG_Paired_Down.csv",     "Manhattan_KEGG_Paired_Down.png")

cat("\n--- KEGG: Combined (Up + Down) ---\n"); print(kegg_all)
cat("\n--- KEGG: Up-regulated only ---\n");    print(kegg_up)
cat("\n--- KEGG: Down-regulated only ---\n");  print(kegg_down)

# ------------------------------------------------------------------------------
# 5. Check Key Biomarkers in Paired Model
# ------------------------------------------------------------------------------
key_genes <- c("CD24", "KRT19", "EPCAM", "PPP1R1A", "RBP4")
print(subset(results_paired, Gene_Symbol %in% key_genes)[, c("Gene_Symbol", "logFC", "adj.P.Val")])
