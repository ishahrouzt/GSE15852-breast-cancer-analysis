# Define platform-specific background universe (GPL96)
raw_bg <- fdata$"Gene Symbol"[!is.na(fdata$"Gene Symbol") & fdata$"Gene Symbol" != "" & fdata$"Gene Symbol" != "---"]
background_genes <- unique(trimws(unlist(strsplit(as.character(raw_bg), "///"))))
background_genes <- background_genes[background_genes != "" & background_genes != "---"]

# 1. Extract intersection genes with evcodes = TRUE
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

# 2. Print pathway names, adjusted p-values, and exact intersecting genes
kegg_intersections <- gost_custom$result[, c("term_name", "p_value", "intersection_size", "intersection")]
print(kegg_intersections)

# 3. Check direction (logFC & adj.P.Val) of each pathway's genes in the paired model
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
