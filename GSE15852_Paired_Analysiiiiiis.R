 C
raw_expr <- exprs(eset)


fig_dir <- "GitHub_LinkedIn_Results/02_Figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)


png(file.path(fig_dir, "Figure1_Raw_QC_GSE15852.png"), width = 3000, height = 1400, res = 300)
par(mfrow = c(1, 2), mar = c(6, 4.5, 4, 2))

 
boxplot(raw_expr,
        las = 2,
        outline = FALSE,
        cex.axis = 0.5,
        col = "steelblue",
        main = "A. Raw MAS 5.0 Expression Distribution (n = 86)",
        ylab = "Raw Signal Intensity")


hist(raw_expr[, 1],
     breaks = 50,
     col = "tomato",
     border = "white",
     main = "B. Raw Intensity Histogram (Sample 1)",
     xlab = "Raw Signal Intensity",
     ylab = "Frequency")

dev.off()
cat("Saved:", file.path(fig_dir, "Figure1_Raw_QC_GSE15852.png"), "\n")