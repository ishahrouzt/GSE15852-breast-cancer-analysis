Transcriptomic Analysis and Pathway Enrichment of Breast Cancer Using Paired Clinical Microarray Data (GSE15852)

Author: Shahrouz Seidi Moghaddam  
Date: March 2026  
Dataset: [GSE15852](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15852) (NCBI Gene Expression Omnibus)  
Platform: Affymetrix Human Genome U133A Array (GPL96)  
Environment: R (`v4.6.1`) / Bioconductor (`v3.23`)  
Key Packages: `GEOquery`, `Biobase`, `limma`, `EnhancedVolcano`, `gprofiler2`, `ggplot2`


Executive Summary

Breast cancer progression involves coordinated alterations in gene expression, cellular adhesion, immune regulation, and metabolic pathways. This repository presents a reproducible paired transcriptomic workflow analyzing 86 clinical microarray samples (43 primary breast tumor tissues and 43 matched adjacent normal tissues; `GSE15852`).
Unlike conventional unpaired comparisons, a paired linear model (`limma`) including patient-specific effects was implemented to account for inter-patient baseline variability. Functional enrichment was performed using a platform-specific custom background (`GPL96`) and direction-stratified queries to improve the relevance of the enrichment background and assess pathway polarity.

Key Highlights
150 significant probes (129 unique genes) met stringent thresholds (`adj.P.Val < 0.01`, `|log2FC| > 1.5`): 39 up-regulated (35 unique genes) and 111 down-regulated (94 unique genes).
Top epithelial markers up-regulated: `KRT19` (+4.74), `CD24` (+3.96), and `EPCAM` (+2.39).
Top down-regulated genes: `RBP4` (-4.11) and `PPP1R1A` (-3.21); `MAOA` (-2.71) was the top-ranked overall probe (`adj.P.Val = 9.95 × 10⁻¹⁵`).
Directional pathway dichotomy: All significantly enriched pathways in the direction-stratified analysis PPAR signaling, AMPK signaling, and Adipocytokine signaling were identified in the down-regulated gene set, consistent with altered lipid-associated gene expression and potentially influenced by differences in tissue composition between tumor and adjacent normal samples.


1. Objectives

1. Perform reproducible differential gene expression (DGE) analysis on paired breast cancer microarray data (`GSE15852`) using a paired linear model including patient-specific effects.
2. Identify high-confidence up-regulated epithelial markers and down-regulated metabolic regulators.
3. Characterize dysregulated KEGG signaling pathways using a platform-specific (`GPL96`) background universe and direction-stratified enrichment.
4. Establish a transparent, documented, and reproducible bioinformatic workflow.

2. Materials & Methods

2.1 Dataset & Study Design
Source: Retrieved from NCBI GEO via `GEOquery`.
Platform: Affymetrix Human Genome U133A Array (`GPL96`, 22,283 probe sets).
Cohort: 86 paired clinical RNA samples from 43 breast cancer patients (1 primary tumor `T` + 1 matched adjacent normal `N` per patient).

2.2 Preprocessing, Quality Control & Alignment Verification
Inspection of GEO Series Matrix metadata (`pData`) confirmed that expression values were preprocessed using Affymetrix Microarray Suite v5.0 (MAS 5.0) and GCOS v2.0 with global trimmed mean scaling.

Processed Signal Range: `0.4325` to `19,036` (Median: `444.0`, Mean: `768.3`, Q1: `165.2`, Q3: `1,013.0`).
Log2 Transformation: `log2(expr)` transformation applied (resulting range: `-1.2094` to `14.2164`) to reduce skewness and improve distributional properties.
Normalization Transparency Note: No additional between-array quantile normalization (`normalizeBetweenArrays`) was applied in order to preserve exact consistency with the original GEO series matrix structure (MAS 5.0 + `log2` rather than raw `.CEL` RMA normalization).
Alignment & Pairing Check: Programmatic verification (`stopifnot(identical(colnames(expr), rownames(pdata)))`) confirmed exact sample alignment. Patient IDs parsed from sample titles confirmed exactly 43 unique pairs (1 Normal, 1 Tumor each).

2.3 Paired Differential Expression Analysis (`limma`)
A paired linear model including patient-specific effects was fitted in `limma`, with `Normal` as the reference level:

`design <- model.matrix(~ patient + groups)`  
`fit <- lmFit(expr, design)`  
`fit <- eBayes(fit)`

Multiple hypothesis testing was adjusted via Benjamini-Hochberg (FDR). Significance thresholds:
`adj.P.Val < 0.01`
`|log2FC| > 1.5`

2.4 Probe-to-Gene Mapping & KEGG Enrichment (`gprofiler2`)
Probes were annotated using the `Gene Symbol` column from `GPL96` (`fData`). Multi-mapped entries (`"///"`) were split, trimmed, filtered (`NA`, `""`, `"---"`), and deduplicated.
Enrichment was executed via `gprofiler2::gost()` with:
Organism: `hsapiens`
Correction: `g:SCS` (`significant = TRUE`)
Background (`custom_bg`): All unique valid gene symbols on `GPL96` (`domain_scope = "custom"`) to improve the relevance of the enrichment background relative to the whole human genome.
Stratification: Combined DEGs, up-regulated only, and down-regulated only.


3. Results

3.1 Differential Expression Landscape
Across 22,283 analyzed probes:
Up-regulated in Tumor: 39 probes (35 unique gene symbols)
Down-regulated in Tumor: 111 probes (94 unique gene symbols)

![Volcano Plot of Paired Differential Expression in GSE15852](Volcano_Plot_GSE15852_Paired.png)

3.2 Key Differentially Expressed Biomarkers

| Gene Symbol | Probe ID | log2FC | AveExpr | Moderated t | Adjusted P (BH) | Regulation | Functional Role |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| MAOA | `212741_at` | -2.71 | 9.81 | -14.51 | 9.95 × 10⁻¹⁵ | Down-regulated | Monoamine oxidase; metabolic enzyme (top overall probe) |
| RBP4 | `219140_s_at` | -4.11 | 8.90 | -13.10 | 1.95 × 10⁻¹³ | Down-regulated | Retinol-binding protein; adipocyte/TME regulator |
| PPP1R1A | `205478_at` | -3.21 | 8.25 | -12.19 | 8.51 × 10⁻¹³ | Down-regulated | Protein phosphatase 1 regulatory inhibitor; reduced expression in this dataset |
| EPCAM | `201839_s_at` | +2.39 | 9.88 | +10.30 | 2.81 × 10⁻¹² | Up-regulated | Epithelial cell adhesion molecule; carcinoma marker |
| CD24 | `266_s_at` | +3.96 | 8.99 | +10.79 | 5.07 × 10⁻¹² | Up-regulated | Reported immune-evasion-associated marker; cell-surface glycoprotein |
| KRT19 | `201650_at` | +4.74 | 8.23 | +10.40 | 5.73 × 10⁻¹² | Up-regulated | Epithelial keratin biomarker linked to carcinoma phenotype |

Note: Multiple independent probes targeting `CD24` (`209771_x_at`, `216379_x_at`, `208651_x_at`, `208650_s_at`, `209772_s_at`) consistently showed significant up-regulation, reinforcing the robustness of this finding.

3.3 KEGG Pathway Enrichment (`GPL96` Custom Background)

| # | KEGG Pathway | Adjusted P (g:SCS) | Size | Intersecting Genes |
| :---: | :--- | :---: | :---: | :--- |
| 1 | PPAR signaling pathway | 4.09 × 10⁻¹¹ | 12 | `ADIPOQ`, `ANGPTL4`, `SORBS1`, `LPL`, `FABP4`, `PLIN1`, `PCK1`, `PPARG`, `CD36`, `ACADL`, `ACSL1`, `FABP5` |
| 2 | AMPK signaling pathway | 4.21 × 10⁻⁴ | 8 | `ADIPOQ`, `LEP`, `ACACB`, `PCK1`, `PPARG`, `CD36`, `PPP2R1B`, `IGF1` |
| 3 | Adipocytokine signaling pathway | 2.35 × 10⁻³ | 6 | `ADIPOQ`, `LEP`, `ACACB`, `PCK1`, `CD36`, `ACSL1` |

![Manhattan Plot of KEGG Pathway Enrichment](Manhattan_KEGG_CustomBG_GPL96.png)

3.4 Direction-Stratified Pathway Validation
Up-regulated DEGs (35 genes): `0` significantly enriched KEGG pathways.
Down-regulated DEGs (94 genes): All significantly enriched pathways in the direction-stratified analysis were identified in the down-regulated gene set, with stronger significance for the three core pathways plus two additional lipid/steroid-related pathways (values below are `g:SCS` adjusted p-values):
  1. PPAR signaling pathway (`adj. p = 1.32 × 10⁻¹²`, 12 genes)
  2. AMPK signaling pathway (`adj. p = 4.82 × 10⁻⁵`, 8 genes)
  3. Adipocytokine signaling pathway (`adj. p = 3.09 × 10⁻⁴`, 6 genes)
  4. Ovarian steroidogenesis (`adj. p = 2.23 × 10⁻²`, 4 genes)
  5. Non-alcoholic fatty liver disease (`adj. p = 2.87 × 10⁻²`, 6 genes)

All intersecting genes contributing to PPAR, AMPK, and Adipocytokine signaling were down-regulated (`log2FC < -1.5`), including `SORBS1` (-3.12), `LPL` (-3.07), `LEP` (-3.04), `ACACB` (-3.02), `PCK1` (-2.70), `PLIN1` (-2.51), `CD36` (-2.43), `ANGPTL4` (-2.14), `FABP5` (-2.03), `PPARG` (-1.99), `ADIPOQ` (-1.97), `FABP4` (-1.92), `ACSL1` (-1.89), `PPP2R1B` (-1.60), `ACADL` (-1.54), and `IGF1` (-1.54).


4. Biological Interpretation

Epithelial & Immune-Evasion-Associated Markers: Elevated expression of `KRT19` and `EPCAM` is consistent with epithelial carcinoma characteristics, while elevation of `CD24` is consistent with a reported immune-evasion-associated marker rather than direct proof of functional immune evasion in these samples.
Lipid-Associated Transcriptional Patterns: Down-regulation of lipid metabolism-related genes, including `PPARG`, `CD36`, `LPL`, `ACSL1`, and `ACADL`, indicates altered lipid-associated transcriptional patterns in tumor samples. These findings may partly reflect differences in tissue composition and do not directly establish metabolic pathway activity or flux.
Tissue Composition Effect: Adjacent normal breast tissue may contain a substantial adipocyte-rich stromal component (`ADIPOQ`, `LEP`, `PLIN1`, `FABP4`). Accounting for this potential histological contrast between epithelial-dense tumor cores and adipose-rich normal stroma helps avoid over-interpretation of bulk microarray pathway enrichment.


5. Limitations & Future Directions

Preprocessing: Analyzed GEO MAS 5.0 series matrix values after `log2` transformation. Downloading raw `.CEL` files and applying RMA normalization (`affy`) would allow sensitivity benchmarking.
Probe-to-Gene Collapsing: Formal collapsing methods (e.g., `limma::avereps`, `WGCNA::collapseRows`) can be explored for downstream co-expression networks.
Cross-Cohort Validation: Future work should validate findings in independent RNA-seq cohorts (e.g., `TCGA-BRCA`) and apply tumor purity estimates or single-cell deconvolution to separate intrinsic tumor metabolism from stromal/adipose dilution.


6. Repository Files

Analysis Scripts (Run in Order in a Shared R Session)
Note: The paired analysis is the primary statistical workflow and is used for the main results reported in this README. The initial unpaired analysis is retained for comparison. Scripts `02`–`05` reuse objects created in memory by earlier steps (`eset`, `fdata`, `results_paired`, `genes_all`), so they should be sourced sequentially within the same R session.

`01_Unpaired_Analysis.R` — Initial unpaired analysis for baseline comparison.
`02_Paired_limma_and_KEGG.R` — Paired `limma` modeling, Volcano plot, and direction-stratified KEGG enrichment.
`03_Custom_Background_KEGG.R` — KEGG enrichment using platform-specific `GPL96` custom background (combined and direction-stratified).
`04_Export_Results_and_Summary.R` — Exports organized tables, figures, and `Project_Results_Summary.txt` (`sessionInfo()`).
`05_QC_Plot_Raw_MAS5.R` — Generates quality control boxplot and histogram of processed MAS 5.0 intensities.

Output Tables, Figures & Summary
For convenience and direct preview on GitHub, final output files are stored in the repository root. When re-running the scripts locally, outputs are written to `GitHub_LinkedIn_Results/` (`01_Tables/`, `02_Figures/`, and `03_Summary/`).

`GSE15852_All_Probes_Paired_limma.csv` — Full results (22,283 probes).
`GSE15852_Significant_DEGs_150_Probes.csv` — Filtered DEGs (`adj.P.Val < 0.01`, `|log2FC| > 1.5`).
`Key_Biomarkers_Summary.csv` — Summary metrics for focal biomarkers.
`KEGG_Paired_CustomBG_GPL96.csv` — KEGG enrichment results (custom `GPL96` BG).
`Figure1_Raw_QC_GSE15852.png` — Quality control plot of processed signal intensities.
`Volcano_Plot_GSE15852_Paired.png` — High-resolution Volcano plot.
`Manhattan_KEGG_CustomBG_GPL96.png` — High-resolution Manhattan plot.
`Project_Results_Summary.txt` — Numerical summary & R `sessionInfo()`.


7. How to Reproduce

1. Clone this repository: `git clone https://github.com/ishahrouzt/GSE15852-breast-cancer-analysis.git`
2. Install required Bioconductor and CRAN packages in R (`>= 4.x`):
   Bioconductor: `if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install(c("GEOquery", "Biobase", "limma", "EnhancedVolcano"))`
   CRAN: `install.packages(c("gprofiler2", "ggplot2"))`
   Exact package versions used in this analysis are recorded in `Project_Results_Summary.txt` via `sessionInfo()`.
3. Open R/RStudio in the repository root and run the scripts sequentially within the same R session:
   ```r
   source("01_Unpaired_Analysis.R")
   source("02_Paired_limma_and_KEGG.R")
   source("03_Custom_Background_KEGG.R")
   source("04_Export_Results_and_Summary.R")
   source("05_QC_Plot_Raw_MAS5.R")
