# ==============================================================================
# Project: Identification of Differentially Expressed Genes (DEGs) and
#          Dysregulated Signaling Pathways in Breast Cancer
# Dataset: GSE15852 (NCBI GEO) | Platform: Affymetrix HG-U133A (GPL96)
# Samples: 86 Paired Clinical Samples (43 Tumor vs. 43 Adjacent Normal Tissues)
# Tools:   R / Bioconductor (GEOquery, Biobase, limma, EnhancedVolcano, gprofiler2)
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. Package Installation and Loading
# ------------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

bioc_pkgs <- c("GEOquery", "Biobase", "limma", "EnhancedVolcano")
missing_bioc <- bioc_pkgs[!sapply(bioc_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_bioc) > 0) {
  BiocManager::install(missing_bioc, update = FALSE)
}

cran_pkgs <- c("gprofiler2", "ggplot2")
missing_cran <- cran_pkgs[!sapply(cran_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing_cran) > 0) {
  install.packages(missing_cran)
}

library(GEOquery)
library(Biobase)
library(limma)
library(EnhancedVolcano)
library(gprofiler2)
library(ggplot2)

# ------------------------------------------------------------------------------
# 1. Data Retrieval & Quality Control (QC)
# ------------------------------------------------------------------------------
# Fetch GSE15852 from NCBI GEO
gse <- getGEO("GSE15852", GSEMatrix = TRUE)
eset <- gse[[1]]

# Extract expression matrix (22,283 probes x 86 samples)
expr <- exprs(eset)

# Check dimensions and summary statistics of raw expression data
dim(expr)
summary(as.vector(expr))
quantile(expr[, 1], na.rm = TRUE)

# Visualize raw expression distribution
boxplot(expr, las = 2, main = "Raw Expression Distribution (GSE15852)")
hist(expr[, 1], main = "Expression Distribution of Sample 1", xlab = "Intensity")

# Apply log2 transformation to stabilize variance if data is not already log-scaled
if (max(expr, na.rm = TRUE) > 100) {
  expr[expr <= 0] <- NA
  expr <- log2(expr)
}

# ------------------------------------------------------------------------------
# 2. Sample Grouping & Differential Expression Analysis (limma)
# ------------------------------------------------------------------------------
# Extract phenotype metadata and define groups (Normal vs. Tumor)
pdata <- pData(eset)
groups <- ifelse(grepl("Normal", pdata$title, ignore.case = TRUE), "Normal", "Tumor")
groups <- factor(groups, levels = c("Normal", "Tumor"))

# Verify sample counts (expected: 43 Normal, 43 Tumor)
print(table(groups))

# Create design matrix and fit linear model
design <- model.matrix(~ 0 + groups)
colnames(design) <- levels(groups)

fit <- lmFit(expr, design)
contrast.matrix <- makeContrasts(Tumor - Normal, levels = design)
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Extract full differential expression table (22,283 variables) with BH (FDR) correction
results <- topTable(fit2, adjust.method = "BH", number = Inf, sort.by = "P")

# Annotate probes with Gene Symbols from platform annotation (GPL96)
fdata <- fData(eset)
results$Gene_Symbol <- fdata[rownames(results), "Gene Symbol"]

# Preview top 20 differentially expressed probes
head(results, 20)

# Save Deliverable 1: Full DEG results table
write.csv(results, file = "Breast_Cancer_DEGS_Result.csv", row.names = TRUE)

# ------------------------------------------------------------------------------
# 3. Volcano Plot Visualization (EnhancedVolcano)
# ------------------------------------------------------------------------------
# Fallback to probe ID when Gene Symbol is missing or empty
results$Label <- ifelse(
  is.na(results$Gene_Symbol) | results$Gene_Symbol == "",
  rownames(results),
  results$Gene_Symbol
)

volcano_plot <- EnhancedVolcano(
  results,
  lab = results$Label,
  x = "logFC",
  y = "adj.P.Val",
  title = "Volcano Plot of Breast Cancer vs Normal Tissue",
  subtitle = "Dataset: GSE15852",
  pCutoff = 0.01,
  FCcutoff = 1.5,
  pointSize = 2.5,
  labSize = 3.5,
  col = c("grey30", "royalblue", "red2", "red2"),
  legendLabels = c("NS", "Log2 FC", "p-value", "p-value and log2 FC"),
  legendPosition = "right",
  drawConnectors = FALSE
)

# Save Deliverable 2: Volcano plot image
ggsave("Volcano_Plot_GSE15852.png", plot = volcano_plot, width = 10, height = 7, dpi = 300)

# ------------------------------------------------------------------------------
# 4. KEGG Pathway Enrichment Analysis (gprofiler2)
# ------------------------------------------------------------------------------
# Filter statistically significant DEGs (adj.P.Val < 0.01 and |log2FC| > 1.5)
sig_degs <- subset(results, adj.P.Val < 0.01 & abs(logFC) > 1.5)
cat("Number of significant DEGs (probes):", nrow(sig_degs), "\n")

# Clean gene symbols (remove blanks and split multi-gene annotations separated by '///')
raw_genes <- sig_degs$Gene_Symbol[!is.na(sig_degs$Gene_Symbol) & sig_degs$Gene_Symbol != ""]
gene_list <- unique(trimws(unlist(strsplit(as.character(raw_genes), "///"))))

# Run KEGG enrichment analysis using g:SCS multiple testing correction
gost_res <- gost(
  query = gene_list,
  organism = "hsapiens",
  sources = c("KEGG"),
  correction_method = "g_SCS",
  significant = TRUE
)

# Extract KEGG results table and flatten list column 'parents' for CSV export
kegg_table <- gost_res$result
kegg_table$parents <- sapply(kegg_table$parents, paste, collapse = "; ")

# Save Deliverable 3: KEGG pathway enrichment table
write.csv(kegg_table, file = "Breast_Cancer_Pathways_KEGG.csv", row.names = FALSE)

# Print summary of enriched KEGG pathways
print(kegg_table[, c("term_name", "p_value", "intersection_size")])

# ------------------------------------------------------------------------------
# 5. Manhattan Plot Visualization
# ------------------------------------------------------------------------------
# Generate static Manhattan plot of enriched pathways
manhattan_plot <- gostplot(gost_res, capped = TRUE, interactive = FALSE)

# Save Deliverable 4: Manhattan plot image
ggsave("Manhattan_Plot_KEGG.png", plot = manhattan_plot, width = 10, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# 6. Quick Verification of Key Biomarkers & Session Info
# ------------------------------------------------------------------------------
key_genes <- c("CD24", "KRT19", "EPCAM", "PPP1R1A", "RBP4")
print(subset(results, Gene_Symbol %in% key_genes)[, c("Gene_Symbol", "logFC", "adj.P.Val")])

# Record package versions for reproducibility
sessionInfo()
