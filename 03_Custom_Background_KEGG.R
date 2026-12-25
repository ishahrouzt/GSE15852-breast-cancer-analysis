# ==============================================================================
# Script 03: KEGG Pathway Enrichment with Platform-Specific Custom Background
# Platform: Affymetrix HG-U133A (GPL96)
# Note: Requires objects created in 02_Paired_limma_and_KEGG.R
#       (fdata, results_paired, genes_all, genes_up, genes_down).
# ==============================================================================

library(gprofiler2)

# ------------------------------------------------------------------------------
# 1. Define Platform-Specific Background Universe (GPL96)
# ------------------------------------------------------------------------------
raw_bg <- fdata$"Gene Symbol"[
  !is.na(fdata$"Gene Symbol") &
  fdata$"Gene Symbol" != "" &
  fdata$"Gene Symbol" != "---"
]
background_genes <- unique(trimws(unlist(strsplit(as.character(raw_bg), "///"))))
background_genes <- background_genes[background_genes != "" & background_genes != "---"]

cat("Unique valid gene symbols in GPL96 background:", length(background_genes), "\n")

# ------------------------------------------------------------------------------
# 2. Combined DEGs KEGG Enrichment with GPL96 Custom Background
# ------------------------------------------------------------------------------
gost_custom <- gost(
  query = genes_all,
  organism = "hsapiens",
  sources = "KEGG",
  correction_method = "g_SCS",
  domain_scope = "custom",
  custom_bg = background_genes,
  evcodes = TRUE,
  significant = TRUE
)

if (!is.null(gost_custom) && !is.null(gost_custom$result) && nrow(gost_custom$result) > 0) {
  kegg_intersections <- gost_custom$result[, c("term_name", "p_value", "intersection_size", "intersection")]
  cat("\n--- KEGG (Combined DEGs | Custom GPL96 BG) ---\n")
  print(kegg_intersections)

  # Check direction (logFC & adj.P.Val) of each pathway's genes in the paired model
  for (i in seq_len(nrow(kegg_intersections))) {
    pw_name <- kegg_intersections$term_name[i]
    pw_genes <- trimws(unlist(strsplit(kegg_intersections$intersection[i], ",")))

    cat("\n==================================================\n")
    cat("Pathway:", pw_name, "\n")
    cat("==================================================\n")

    sub_res <- subset(results_paired, Gene_Symbol %in% pw_genes)[, c("Gene_Symbol", "logFC", "adj.P.Val")]
    sub_res <- sub_res[order(sub_res$logFC), ]
    print(sub_res)
  }
} else {
  message("No significant KEGG pathways found for combined DEGs with custom GPL96 background.")
}

# ------------------------------------------------------------------------------
# 3. Direction-Stratified KEGG Enrichment (Up & Down) with GPL96 Custom Background
# ------------------------------------------------------------------------------
gost_up_bg <- gost(
  query = genes_up,
  organism = "hsapiens",
  sources = "KEGG",
  correction_method = "g_SCS",
  domain_scope = "custom",
  custom_bg = background_genes,
  evcodes = TRUE,
  significant = TRUE
)

gost_down_bg <- gost(
  query = genes_down,
  organism = "hsapiens",
  sources = "KEGG",
  correction_method = "g_SCS",
  domain_scope = "custom",
  custom_bg = background_genes,
  evcodes = TRUE,
  significant = TRUE
)

cat("\n--- KEGG (Up-regulated DEGs | Custom GPL96 BG) ---\n")
if (!is.null(gost_up_bg) && !is.null(gost_up_bg$result) && nrow(gost_up_bg$result) > 0) {
  print(gost_up_bg$result[, c("term_name", "p_value", "intersection_size")])
} else {
  cat("No significant KEGG pathways found for up-regulated DEGs.\n")
}

cat("\n--- KEGG (Down-regulated DEGs | Custom GPL96 BG) ---\n")
if (!is.null(gost_down_bg) && !is.null(gost_down_bg$result) && nrow(gost_down_bg$result) > 0) {
  print(gost_down_bg$result[, c("term_name", "p_value", "intersection_size")])
} else {
  cat("No significant KEGG pathways found for down-regulated DEGs.\n")
}
