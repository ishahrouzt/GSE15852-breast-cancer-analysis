# ==============================================================================
# Organize & Export All Final Results for GitHub and LinkedIn
# Run this right after your paired limma + gprofiler2 script finishes
# ==============================================================================

# Create clean directory structure
out_dir <- "GitHub_LinkedIn_Results"
dir_tables  <- file.path(out_dir, "01_Tables")
dir_figures <- file.path(out_dir, "02_Figures")
dir_summary <- file.path(out_dir, "03_Summary")

dir.create(dir_tables,  recursive = TRUE, showWarnings = FALSE)
dir.create(dir_figures, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_summary, recursive = TRUE, showWarnings = FALSE)

# 1. Save full & significant DEG tables
write.csv(results_paired,
          file.path(dir_tables, "GSE15852_All_Probes_Paired_limma.csv"),
          row.names = TRUE)

sig_all <- subset(results_paired, adj.P.Val < 0.01 & abs(logFC) > 1.5)
sig_all <- sig_all[order(sig_all$adj.P.Val), ]
write.csv(sig_all,
          file.path(dir_tables, "GSE15852_Significant_DEGs_150_Probes.csv"),
          row.names = TRUE)

# 2. Save Key Biomarkers Table (useful for README & LinkedIn)
key_genes <- c("CD24", "KRT19", "EPCAM", "PPP1R1A", "RBP4")
key_df <- subset(results_paired, Gene_Symbol %in% key_genes)
# Keep the most significant probe per key gene
key_df <- key_df[order(key_df$adj.P.Val), ]
key_df_unique <- key_df[!duplicated(key_df$Gene_Symbol),
                        c("Gene_Symbol", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val")]
write.csv(key_df_unique,
          file.path(dir_tables, "Key_Biomarkers_Summary.csv"),
          row.names = TRUE)

# 3. Save KEGG enrichment tables (with platform-specific GPL96 background)
if (exists("gost_custom") && !is.null(gost_custom$result)) {
  kegg_custom_tbl <- gost_custom$result
  kegg_custom_tbl$parents <- sapply(kegg_custom_tbl$parents, paste, collapse = "; ")
  write.csv(kegg_custom_tbl,
            file.path(dir_tables, "KEGG_Paired_CustomBG_GPL96.csv"),
            row.names = FALSE)
  
  # Save Manhattan plot for custom background enrichment
  p_manh <- gostplot(gost_custom, capped = TRUE, interactive = FALSE)
  ggsave(file.path(dir_figures, "Manhattan_KEGG_CustomBG_GPL96.png"),
         plot = p_manh, width = 10, height = 6, dpi = 300)
}

# Copy existing figures into 02_Figures if they are in the working directory
fig_files <- c("Volcano_Plot_GSE15852_Paired.png",
               "Manhattan_KEGG_Paired_Combined.png",
               "Manhattan_KEGG_Paired_Down.png")
for (f in fig_files) {
  if (file.exists(f)) {
    file.copy(from = f, to = file.path(dir_figures, f), overwrite = TRUE)
  }
}

# 4. Generate a single clean text summary (easy copy-paste for LinkedIn / GitHub)
summary_file <- file.path(dir_summary, "Project_Results_Summary.txt")
sink(summary_file)

cat("==============================================================\n")
cat("BREAST CANCER TRANSCRIPTOMIC ANALYSIS (GSE15852) - SUMMARY\n")
cat("==============================================================\n\n")

cat("Dataset: GSE15852 (NCBI GEO)\n")
cat("Platform: Affymetrix Human Genome U133A Array (GPL96)\n")
cat("Samples: 86 paired samples (43 Tumor vs. 43 Adjacent Normal)\n")
cat("Preprocessing: MAS 5.0 (from GEO) + log2 transformation\n")
cat("Statistical Model: Paired limma (~ patient + groups), BH FDR\n")
cat("Significance Threshold: adj.P.Val < 0.01 & |log2FC| > 1.5\n\n")

cat("--- DEG COUNTS ---\n")
cat("Total analyzed probes:", nrow(results_paired), "\n")
cat("Significant probes:", nrow(sig_all), "\n")
cat("Upregulated probes:", sum(sig_all$logFC > 1.5), "\n")
cat("Downregulated probes:", sum(sig_all$logFC < -1.5), "\n\n")

cat("--- TOP KEY BIOMARKERS (MOST SIGNIFICANT PROBE PER GENE) ---\n")
print(key_df_unique, row.names = TRUE)
cat("\n")

if (exists("gost_custom") && !is.null(gost_custom$result)) {
  cat("--- ENRICHED KEGG PATHWAYS (CUSTOM GPL96 BACKGROUND) ---\n")
  print(gost_custom$result[, c("term_name", "p_value", "intersection_size", "intersection")],
        row.names = FALSE)
  cat("\n")
}

cat("--- R SESSION INFO ---\n")
print(sessionInfo())
sink()

cat("Done! All organized files are saved in:", normalizePath(out_dir), "\n")
