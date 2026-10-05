# =============================================================================
# Script 03: CSCC scRNA-seq — Differential Expression Analysis
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : Output from Script 02 — CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# FMCs (Fast Migrating Cells) and SMCs (Slow Migrating Cells) were sorted
# from cSCC tumours based on migration speed. Understanding transcriptional
# differences between these populations may reveal mechanisms underlying
# tumour invasion and metastatic potential in cSCC.
#
# ANALYTICAL STRATEGY
# -------------------
# Single-cell DEG analysis is challenged by:
#   (a) Zero-inflation and overdispersion of count data
#   (b) Batch effects across patients and plates
#   (c) Cell cycle variation (already regressed in Script 01)
#   (d) High dimensionality relative to sample size
#
# We address these by:
#   1. ComBat batch correction (Johnson et al. 2007) on log-normalised counts
#      → preserves biological signal while removing plate/patient batch effects
#   2. Four independent DEG methods with orthogonal statistical frameworks:
#      - limma      : linear model with empirical Bayes moderation
#      - Wilcoxon   : non-parametric rank-sum test (distribution-free)
#      - LASSO-LR   : L1-penalised logistic regression (feature selection)
#      - LSVC       : linear support vector classifier (margin-based)
#   3. Consensus gene set: intersection of all 4 methods
#      → maximises specificity by requiring convergent evidence
#
# CUTOFFS
# -------
#   limma    : padj < 0.05, |log2FC| > log2(1.1)
#   Wilcoxon : padj < 0.05, |log2FC| > log2(1.1)
#   LR       : non-zero LASSO coefficient (lambda.min)
#   LSVC     : top 200 genes by absolute SVM weight
#
# KEY REFERENCES
# --------------
# - limma: Ritchie ME et al. Nucleic Acids Res. 2015;43(7):e47.
#          doi:10.1093/nar/gkv007
# - ComBat: Johnson WE, Li C, Rabinovic A. Biostatistics. 2007;8(1):118-127.
#           doi:10.1093/biostatistics/kxj037
# - Wilcoxon: Mann HB & Whitney DR. Ann Math Stat. 1947;18(1):50-60.
#             doi:10.1214/aoms/1177730491
# - glmnet (LASSO-LR): Friedman J et al. J Stat Softw. 2010;33(1):1-22.
#                      doi:10.18637/jss.v033.i01
# - e1071 (LSVC): Meyer D et al. R package e1071. 2023.
#                 https://CRAN.R-project.org/package=e1071
# - Seurat v5: Hao Y et al. Nat Methods. 2024;21:153-163.
#              doi:10.1038/s41592-023-01979-x
# =============================================================================


# -----------------------------------------------------------------------------
# 0. ENVIRONMENT CHECK
# -----------------------------------------------------------------------------
message("Seurat version : ", packageVersion("Seurat"))
message("R version      : ", R.version$version.string)

if (packageVersion("Seurat") < "5.0.0") {
  stop("This script requires Seurat >= 5.0.0.")
}


# -----------------------------------------------------------------------------
# 1. LIBRARIES

# =============================================================================
# TIMER — start
# =============================================================================
.script_start_time <- proc.time()
message(sprintf("\n[TIMER] Script started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# -----------------------------------------------------------------------------
library(Seurat)
library(SeuratObject)
library(limma)          # Linear models for microarray/RNA-seq data
library(edgeR)          # CPM normalisation utility
library(sva)            # ComBat batch correction
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)        # Non-overlapping labels in volcano plots
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap) # Publication-quality heatmaps
library(circlize)       # Color scales for ComplexHeatmap
library(stringr)
library(eulerr)         # Euler/Venn diagrams
library(glmnet)         # LASSO logistic regression
library(e1071)          # Linear SVC
library(svglite)
library(data.table)


# -----------------------------------------------------------------------------
# HELPER FUNCTIONS — save SVG, PDF, and TIFF (300 dpi)
# -----------------------------------------------------------------------------
# Both functions write to /tmp first, then copy to OUT_DIR.
# This avoids stream errors on SMB/network paths with spaces,
# which affect svglite and tiff() when writing directly to network shares.

save_plot <- function(plot, name, out_dir = OUT_DIR,
                      width = 10, height = 8, dpi = 300) {
  tmp   <- file.path(tempdir(), name)
  final <- file.path(out_dir,  name)

  svglite(paste0(tmp, ".svg"), width = width, height = height)
  print(plot); dev.off()
  file.copy(paste0(tmp, ".svg"), paste0(final, ".svg"), overwrite = TRUE)

  pdf(paste0(tmp, ".pdf"), width = width, height = height)
  print(plot); dev.off()
  file.copy(paste0(tmp, ".pdf"), paste0(final, ".pdf"), overwrite = TRUE)

  tiff(paste0(tmp, ".tiff"), width = width, height = height,
       units = "in", res = dpi, compression = "lzw")
  print(plot); dev.off()
  file.copy(paste0(tmp, ".tiff"), paste0(final, ".tiff"), overwrite = TRUE)

  message("  Saved: ", name, "  [.svg | .pdf | .tiff]")
}

# Wrapper for base/grid graphics (ComplexHeatmap, UpSetR, eulerr)
save_base_plot_smb <- function(expr, name, out_dir = OUT_DIR,
                               width = 12, height = 8, dpi = 300) {
  tmp   <- file.path(tempdir(), name)
  final <- file.path(out_dir,  name)

  svglite(paste0(tmp, ".svg"), width = width, height = height)
  expr; dev.off()
  file.copy(paste0(tmp, ".svg"), paste0(final, ".svg"), overwrite = TRUE)

  pdf(paste0(tmp, ".pdf"), width = width, height = height)
  expr; dev.off()
  file.copy(paste0(tmp, ".pdf"), paste0(final, ".pdf"), overwrite = TRUE)

  tiff(paste0(tmp, ".tiff"), width = width, height = height,
       units = "in", res = dpi, compression = "lzw")
  expr; dev.off()
  file.copy(paste0(tmp, ".tiff"), paste0(final, ".tiff"), overwrite = TRUE)

  message("  Saved: ", name, "  [.svg | .pdf | .tiff]")
}


# -----------------------------------------------------------------------------
# 2. PATHS AND PARAMETERS
# -----------------------------------------------------------------------------
DATA_DIR   <- "."
OUT_DIR    <- "."

INPUT_RDS  <- file.path(DATA_DIR,
                        "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
OUTPUT_RDS <- file.path(OUT_DIR,
                        "CSCC_6pat_MT10_DEG_v5.rds")

# DEG cutoffs
CUTOFF_PADJ   <- 0.05
CUTOFF_FC     <- log2(1.1)   # minimal fold-change threshold
CUTOFF_LSVC_N <- 200         # top N genes from LSVC by absolute weight


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 02 first.")
}

sObj <- readRDS(INPUT_RDS)
message("  Cells: ", ncol(sObj), " | Genes: ", nrow(sObj))
message("  Patients  : ", paste(sort(unique(sObj$patient)),    collapse = ", "))
message("  Treatment : ", paste(sort(unique(sObj$treatment)),  collapse = ", "))
message("  Batch     : ", paste(sort(unique(sObj$batch)),      collapse = ", "))

# Verify required metadata columns
required_cols <- c("treatment", "patient", "batch")
missing_cols  <- setdiff(required_cols, colnames(sObj@meta.data))
if (length(missing_cols) > 0) {
  stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
}


# -----------------------------------------------------------------------------
# 4. EXTRACT LOG-NORMALISED COUNT MATRIX FOR COMBAT
# -----------------------------------------------------------------------------
# ComBat operates on log-normalised continuous expression values.
# We use the RNA assay (log-normalised counts), NOT SCT, because:
#   - SCT already applies variance stabilisation that is not designed for ComBat
#   - limma and Wilcoxon work on the additive log scale
#   - LR and LSVC benefit from standardised continuous features
#
# Normalisation: CPM + log1p (equivalent to Seurat's NormalizeData defaults)

message("\n=== Extracting log-normalised count matrix ===")

DefaultAssay(sObj) <- "RNA"

# In Seurat v5, use layer = "counts"
expr_raw <- as.matrix(GetAssayData(sObj, assay = "RNA", layer = "counts"))

# CPM normalisation + log1p
expr_cpm <- sweep(expr_raw, 2, colSums(expr_raw), "/") * 1e6
expr_log <- log1p(expr_cpm)

# Remove genes with zero variance (invariant across all cells)
# ComBat and limma cannot handle zero-variance genes
gene_var  <- apply(expr_log, 1, var)
expr_filt <- expr_log[gene_var > 0, ]

message("  Genes after variance filter: ", nrow(expr_filt),
        " / ", nrow(expr_log))
message("  Cells: ", ncol(expr_filt))


# -----------------------------------------------------------------------------
# 5. COMBAT BATCH CORRECTION
# -----------------------------------------------------------------------------
# ComBat uses an empirical Bayes framework to estimate and remove batch effects.
# The model matrix (mod) includes treatment to PROTECT the biological signal
# of interest from being removed along with the batch effect.
#
# Batch variable: plate number (12 plates across 6 patients)
# This accounts for both inter-patient and inter-plate technical variation.
#
# Reference:
#   Johnson WE, Li C, Rabinovic A. Biostatistics. 2007;8(1):118-127.
#   doi:10.1093/biostatistics/kxj037

message("\n=== ComBat batch correction ===")

batch_vec  <- sObj@meta.data$batch
mod_combat <- model.matrix(~ treatment, data = sObj@meta.data)

message("  Batches (plates): ", paste(sort(unique(batch_vec)), collapse = ", "))
message("  Running ComBat...")

expr_combat <- ComBat(
  dat         = expr_filt,
  batch       = batch_vec,
  mod         = mod_combat,
  par.prior   = TRUE,
  prior.plots = FALSE
)

message("  ComBat complete: ", nrow(expr_combat),
        " genes x ", ncol(expr_combat), " cells")


# -----------------------------------------------------------------------------
# 6. METHOD 1: LIMMA
# -----------------------------------------------------------------------------
# limma fits a linear model per gene with empirical Bayes variance moderation.
# This borrows information across genes to stabilise variance estimates,
# which is particularly powerful for small sample sizes.
#
# Model: ~ 0 + treatment + patient
#   - treatment: the effect of interest (FMC vs SMC)
#   - patient: included as a blocking factor to account for residual
#              inter-patient variation not captured by ComBat
#
# Reference:
#   Ritchie ME et al. Nucleic Acids Res. 2015;43(7):e47.
#   doi:10.1093/nar/gkv007

message("\n=== Method 1: limma ===")

run_limma <- function(expr_matrix, metadata,
                      level_a = "fast", level_b = "slow") {

  keep      <- rowSums(expr_matrix) > 0
  expr_filt <- expr_matrix[keep, ]

  # Design matrix: treatment + patient as blocking factor
  design <- model.matrix(~ 0 + treatment + patient, data = metadata)
  colnames(design) <- gsub("treatment|patient", "", colnames(design))

  fit   <- lmFit(expr_filt, design)
  contr <- makeContrasts(
    contrasts = paste0(level_a, " - ", level_b),
    levels    = colnames(design)
  )
  fit2  <- contrasts.fit(fit, contr)
  fit2  <- eBayes(fit2)

  tbl <- topTable(fit2, number = Inf, adjust.method = "BH") %>%
    rownames_to_column("gene") %>%
    dplyr::rename(
      limma_logFC = logFC,
      limma_pval  = P.Value,
      limma_padj  = adj.P.Val,
      limma_t     = t
    ) %>%
    dplyr::select(gene, limma_logFC, limma_t, limma_pval, limma_padj)

  return(tbl)
}

limma_res <- run_limma(
  expr_matrix = expr_combat,
  metadata    = sObj@meta.data
)

n_limma <- nrow(filter(limma_res,
                        limma_padj < CUTOFF_PADJ &
                        abs(limma_logFC) > CUTOFF_FC))
message("  limma DEGs (padj < ", CUTOFF_PADJ,
        ", |FC| > log2(1.1)): ", n_limma)


# -----------------------------------------------------------------------------
# 7. METHOD 2: WILCOXON RANK-SUM TEST
# -----------------------------------------------------------------------------
# Distribution-free test comparing expression ranks between FMCs and SMCs.
# Applied on ComBat-corrected values so batch effects are accounted for.
# logFC computed as difference of group means (on log scale = log ratio).
#
# Reference:
#   Mann HB & Whitney DR. Ann Math Stat. 1947;18(1):50-60.
#   doi:10.1214/aoms/1177730491

message("\n=== Method 2: Wilcoxon rank-sum test ===")

run_wilcoxon <- function(expr_combat_matrix, metadata,
                         level_a = "fast", level_b = "slow") {

  treat <- metadata$treatment
  idx_a <- which(treat == level_a)
  idx_b <- which(treat == level_b)

  message("  ", level_a, ": ", length(idx_a),
          " cells | ", level_b, ": ", length(idx_b), " cells")

  pvals <- apply(expr_combat_matrix, 1, function(x) {
    tryCatch(
      wilcox.test(x[idx_a], x[idx_b], exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
  })

  fc <- rowMeans(expr_combat_matrix[, idx_a, drop = FALSE]) -
        rowMeans(expr_combat_matrix[, idx_b, drop = FALSE])

  tbl <- data.frame(
    gene         = rownames(expr_combat_matrix),
    wilcox_logFC = fc,
    wilcox_pval  = pvals,
    wilcox_padj  = p.adjust(pvals, method = "BH"),
    stringsAsFactors = FALSE
  )
  return(tbl)
}

wilcox_res <- run_wilcoxon(
  expr_combat_matrix = expr_combat,
  metadata           = sObj@meta.data
)

n_wilcox <- nrow(filter(wilcox_res,
                         wilcox_padj < CUTOFF_PADJ &
                         abs(wilcox_logFC) > CUTOFF_FC))
message("  Wilcoxon DEGs (padj < ", CUTOFF_PADJ,
        ", |FC| > log2(1.1)): ", n_wilcox)


# -----------------------------------------------------------------------------
# 8. METHOD 3: LASSO LOGISTIC REGRESSION (LR)
# -----------------------------------------------------------------------------
# LASSO (L1-penalised) logistic regression selects features (genes) that
# jointly discriminate FMCs from SMCs. The L1 penalty drives coefficients
# of non-informative genes to exactly zero, providing automatic feature
# selection. Cross-validated lambda (lambda.min) is used for coefficient
# estimation.
#
# Reference:
#   Friedman J, Hastie T, Tibshirani R. J Stat Softw. 2010;33(1):1-22.
#   doi:10.18637/jss.v033.i01

message("\n=== Method 3: LASSO Logistic Regression ===")

run_logistic_regression <- function(expr_combat_matrix, metadata,
                                    level_a = "fast", level_b = "slow",
                                    alpha_val = 1,    # 1 = LASSO
                                    nfolds    = 5) {

  # glmnet expects cells as rows, genes as columns
  X <- t(expr_combat_matrix)
  y <- factor(metadata$treatment, levels = c(level_b, level_a))

  set.seed(42)
  cv_fit <- cv.glmnet(
    X, y,
    family       = "binomial",
    alpha        = alpha_val,
    nfolds       = nfolds,
    type.measure = "auc"
  )

  message("  Optimal lambda (lambda.min): ",
          round(cv_fit$lambda.min, 5))

  coefs <- coef(cv_fit, s = "lambda.min")
  coef_df <- data.frame(
    gene     = rownames(coefs)[-1],   # remove intercept
    LR_coef  = as.numeric(coefs)[-1],
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(gene != "") %>%
    dplyr::mutate(
      LR_score    = abs(LR_coef),
      LR_selected = LR_coef != 0
    ) %>%
    dplyr::arrange(desc(LR_score))

  return(coef_df)
}

lr_res <- run_logistic_regression(
  expr_combat_matrix = expr_combat,
  metadata           = sObj@meta.data
)

n_lr <- sum(lr_res$LR_selected)
message("  LASSO-LR genes with non-zero coefficient: ", n_lr)


# -----------------------------------------------------------------------------
# 9. METHOD 4: LINEAR SUPPORT VECTOR CLASSIFIER (LSVC)
# -----------------------------------------------------------------------------
# Linear SVM finds the maximum-margin hyperplane separating FMCs and SMCs
# in gene expression space. Gene weights (w = coefs %*% support vectors)
# reflect each gene's contribution to the classification boundary.
# We select the top 200 genes by absolute weight.
#
# To reduce computational cost, LSVC is run on the top 50% most variable
# genes (by variance on ComBat-corrected matrix).
#
# Reference:
#   Meyer D et al. e1071: Misc Functions of the Department of Statistics,
#   Probability Theory Group, TU Wien. R package. 2023.
#   https://CRAN.R-project.org/package=e1071

message("\n=== Method 4: Linear SVC (LSVC) ===")

# Filter to top 50% most variable genes to reduce runtime
gene_var_combat  <- apply(expr_combat, 1, var)
expr_combat_hvg  <- expr_combat[
  gene_var_combat > median(gene_var_combat), ]

message("  Using ", nrow(expr_combat_hvg),
        " genes (top 50% by variance) for LSVC")

run_lsvc <- function(expr_combat_matrix, metadata,
                     level_a  = "fast", level_b = "slow",
                     cost_val = 0.1) {

  X <- t(expr_combat_matrix)
  y <- factor(metadata$treatment, levels = c(level_b, level_a))

  set.seed(42)
  svm_fit <- svm(
    X, y,
    kernel = "linear",
    type   = "C-classification",
    cost   = cost_val,
    scale  = TRUE
  )

  # Gene importance weights: w = t(coefs) %*% support_vectors
  w <- t(svm_fit$coefs) %*% svm_fit$SV

  svc_df <- data.frame(
    gene         = colnames(X),
    LSVC_weight  = as.numeric(w),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::mutate(LSVC_score = abs(LSVC_weight)) %>%
    dplyr::arrange(desc(LSVC_score))

  return(svc_df)
}

lsvc_res <- run_lsvc(
  expr_combat_matrix = expr_combat_hvg,
  metadata           = sObj@meta.data
)

message("  LSVC complete. Top gene: ", lsvc_res$gene[1],
        " (weight = ", round(lsvc_res$LSVC_weight[1], 4), ")")


# -----------------------------------------------------------------------------
# 10. COMBINED SCORE TABLE
# -----------------------------------------------------------------------------
# Merge all 4 method results by gene name.
# Add rank-based aggregation score: mean rank across all methods
# (lower rank = more important gene in that method).

message("\n=== Building combined score table ===")

scores_combined <- limma_res %>%
  full_join(wilcox_res, by = "gene") %>%
  full_join(
    lr_res %>% dplyr::select(gene, LR_coef, LR_score, LR_selected),
    by = "gene"
  ) %>%
  full_join(
    lsvc_res %>% dplyr::select(gene, LSVC_weight, LSVC_score),
    by = "gene"
  ) %>%
  dplyr::mutate(
    rank_limma  = rank(-abs(limma_logFC),  na.last = "keep"),
    rank_wilcox = rank(-abs(wilcox_logFC), na.last = "keep"),
    rank_lr     = rank(-LR_score,          na.last = "keep"),
    rank_lsvc   = rank(-LSVC_score,        na.last = "keep"),
    mean_rank   = rowMeans(
      cbind(rank_limma, rank_wilcox, rank_lr, rank_lsvc),
      na.rm = TRUE
    )
  ) %>%
  dplyr::arrange(mean_rank)

write.csv(scores_combined,
          file.path(OUT_DIR, "CSCC_DEG_scores_all_methods.csv"),
          row.names = FALSE)
message("  Saved: CSCC_DEG_scores_all_methods.csv")


# -----------------------------------------------------------------------------
# 11. DEFINE SIGNIFICANT GENE SETS PER METHOD
# -----------------------------------------------------------------------------
message("\n=== Defining significant gene sets ===")

sig_limma  <- limma_res %>%
  filter(limma_padj  < CUTOFF_PADJ,
         abs(limma_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_wilcox <- wilcox_res %>%
  filter(wilcox_padj < CUTOFF_PADJ,
         abs(wilcox_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_lr <- lr_res %>%
  filter(LR_selected == TRUE) %>%
  pull(gene) %>% unique()

sig_lsvc <- lsvc_res %>%
  slice_max(LSVC_score, n = CUTOFF_LSVC_N) %>%
  pull(gene) %>% unique()

message("  limma    (padj<0.05, |FC|>log2(1.1)): n = ", length(sig_limma))
message("  Wilcoxon (padj<0.05, |FC|>log2(1.1)): n = ", length(sig_wilcox))
message("  LR       (LASSO selected)            : n = ", length(sig_lr))
message("  LSVC     (top ", CUTOFF_LSVC_N, " by |weight|)        : n = ",
        length(sig_lsvc))


# -----------------------------------------------------------------------------
# 12. CONSENSUS GENE SET (intersection of all 4 methods)
# -----------------------------------------------------------------------------
# Requiring convergent evidence from 4 orthogonal methods maximises
# specificity. A gene must be significant in ALL four to be in the consensus.

message("\n=== Consensus gene set ===")

our_consensus <- Reduce(intersect, list(sig_limma, sig_wilcox,
                                        sig_lr, sig_lsvc))
our_consensus <- unique(our_consensus)

message("  Consensus genes (intersection of 4 methods): ",
        length(our_consensus))
message("  Genes: ", paste(sort(our_consensus), collapse = ", "))

write.csv(
  data.frame(gene = sort(our_consensus)),
  file.path(OUT_DIR, "CSCC_DEG_consensus_genes.csv"),
  row.names = FALSE
)

# Full table for consensus genes
consensus_table <- scores_combined %>%
  filter(gene %in% our_consensus) %>%
  arrange(mean_rank)

write.csv(consensus_table,
          file.path(OUT_DIR, "CSCC_DEG_consensus_table.csv"),
          row.names = FALSE)
message("  Saved: CSCC_DEG_consensus_genes.csv")
message("  Saved: CSCC_DEG_consensus_table.csv")


# -----------------------------------------------------------------------------
# 13. UPSET PLOT — overlap between methods
# -----------------------------------------------------------------------------
# Euler/Venn diagrams do not scale well when set sizes are very asymmetric
# (here: limma n=1908 vs LSVC n=200). UpSet plots handle this correctly
# by showing intersection sizes as a bar chart rather than area proportions.
#
# We use ComplexUpset (ggplot2-based) which supports SVG/PDF/TIFF output,
# unlike base UpSetR which is incompatible with svglite.
#
# References:
#   Krassowski M et al. PLoS One. 2020;15(12):e0243108.
#   doi:10.1371/journal.pone.0243108
#   Conway JR et al. Bioinformatics. 2017;33(18):2938-2940.
#   doi:10.1093/bioinformatics/btx364

message("\n=== UpSet plot — DEG method overlap ===")

library(ComplexUpset)

# Build binary membership matrix (genes x methods)
all_genes  <- unique(c(sig_limma, sig_wilcox, sig_lr, sig_lsvc))
upset_df   <- data.frame(
  gene     = all_genes,
  limma    = all_genes %in% sig_limma,
  Wilcoxon = all_genes %in% sig_wilcox,
  LR       = all_genes %in% sig_lr,
  LSVC     = all_genes %in% sig_lsvc,
  stringsAsFactors = FALSE
)

methods <- c("limma", "Wilcoxon", "LR", "LSVC")

p_upset <- upset(
  upset_df,
  intersect   = methods,
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts     = TRUE,
      text       = list(size = 3.5),
      bar_number_threshold = 1,
      fill       = "#E41A1C"
    )
  ),
  set_sizes = (
    upset_set_size(
      geom   = geom_bar(fill = "#377EB8", width = 0.6),
      filter_intersections = FALSE
    ) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ),
  sort_intersections = "descending",
  sort_sets          = FALSE,
  width_ratio        = 0.2,
  name               = "DEG method overlap"
) +
  labs(
    title    = "DEG overlap across 4 methods — FMC vs SMC",
    subtitle = paste0("Consensus (all 4 methods) = ", length(our_consensus),
                      " genes")
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_upset, "DEG_UpSet_4methods", out_dir = OUT_DIR,
          width = 12, height = 6)


# -----------------------------------------------------------------------------
# 14. CORRELATION PLOT: limma logFC vs Wilcoxon logFC
# -----------------------------------------------------------------------------
message("\n=== logFC correlation plot ===")

p_corr <- scores_combined %>%
  filter(!is.na(limma_logFC), !is.na(wilcox_logFC)) %>%
  mutate(in_consensus = gene %in% our_consensus) %>%
  ggplot(aes(x = limma_logFC, y = wilcox_logFC,
             color = in_consensus)) +
  geom_point(alpha = 0.2, size = 0.5) +
  scale_color_manual(values = c("FALSE" = "grey60", "TRUE" = "#E41A1C"),
                     labels = c("Other genes", "Consensus"),
                     name   = NULL) +
  geom_smooth(method = "lm", color = "black",
              linewidth = 0.7, se = FALSE,
              data = filter(scores_combined,
                            !is.na(limma_logFC), !is.na(wilcox_logFC))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  labs(title    = "logFC concordance: limma vs Wilcoxon",
       subtitle = "ComBat-corrected | FMC vs SMC",
       x = "limma log2FC (fast − slow)",
       y = "Wilcoxon log2FC (fast − slow)") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50"))

save_plot(p_corr, "DEG_logFC_correlation_limma_wilcoxon",
          width = 6, height = 6)


# -----------------------------------------------------------------------------
# 15. VOLCANO PLOT — limma results
# -----------------------------------------------------------------------------
message("\n=== Volcano plot ===")

# Label top consensus genes on the volcano (all 44 consensus genes)
# plus top limma-only DEGs not in consensus for context
top_label_genes <- union(
  consensus_table %>% arrange(mean_rank) %>% pull(gene),       # all consensus
  limma_res %>%
    filter(limma_padj < CUTOFF_PADJ,
           abs(limma_logFC) > CUTOFF_FC) %>%
    arrange(limma_padj) %>%
    head(20) %>%
    pull(gene)                                                  # top 20 limma
)

# Volcano plot with 3 layers:
#   (1) NS genes          — small grey points
#   (2) limma-only DEGs   — medium coloured points (red/blue by direction)
#   (3) Consensus DEGs    — large filled diamonds, highlighted on top
#
# Labels shown for: all consensus genes + top 20 limma DEGs by padj

volcano_df <- limma_res %>%
  mutate(
    direction = case_when(
      limma_padj < CUTOFF_PADJ & limma_logFC >  CUTOFF_FC ~ "Up in FMC",
      limma_padj < CUTOFF_PADJ & limma_logFC < -CUTOFF_FC ~ "Up in SMC",
      TRUE ~ "NS"
    ),
    category = case_when(
      gene %in% our_consensus & limma_logFC >  CUTOFF_FC ~ "Consensus — Up in FMC",
      gene %in% our_consensus & limma_logFC < -CUTOFF_FC ~ "Consensus — Up in SMC",
      limma_padj < CUTOFF_PADJ & limma_logFC >  CUTOFF_FC ~ "limma — Up in FMC",
      limma_padj < CUTOFF_PADJ & limma_logFC < -CUTOFF_FC ~ "limma — Up in SMC",
      TRUE ~ "NS"
    ),
    label = ifelse(gene %in% top_label_genes, gene, "")
  )

# Colour and size mappings
volcano_colors <- c(
  "Consensus — Up in FMC" = "#B22222",   # dark red
  "Consensus — Up in SMC" = "#1A4A8A",   # dark blue
  "limma — Up in FMC"     = "#F08080",   # light red
  "limma — Up in SMC"     = "#6BAED6",   # light blue
  "NS"                    = "grey80"
)

volcano_sizes <- c(
  "Consensus — Up in FMC" = 2.5,
  "Consensus — Up in SMC" = 2.5,
  "limma — Up in FMC"     = 0.8,
  "limma — Up in SMC"     = 0.8,
  "NS"                    = 0.4
)

volcano_shapes <- c(
  "Consensus — Up in FMC" = 18,   # filled diamond
  "Consensus — Up in SMC" = 18,
  "limma — Up in FMC"     = 16,   # filled circle
  "limma — Up in SMC"     = 16,
  "NS"                    = 16
)

volcano_alpha <- c(
  "Consensus — Up in FMC" = 1.0,
  "Consensus — Up in SMC" = 1.0,
  "limma — Up in FMC"     = 0.5,
  "limma — Up in SMC"     = 0.5,
  "NS"                    = 0.3
)

p_volcano <- ggplot(volcano_df,
                    aes(x     = limma_logFC,
                        y     = -log10(limma_pval),
                        color = category,
                        size  = category,
                        shape = category,
                        alpha = category,
                        label = label)) +
  # Layer 1: NS (bottom)
  geom_point(data = filter(volcano_df, category == "NS")) +
  # Layer 2: limma-only DEGs
  geom_point(data = filter(volcano_df,
                            category %in% c("limma — Up in FMC",
                                            "limma — Up in SMC"))) +
  # Layer 3: Consensus DEGs (top, larger diamonds)
  geom_point(data = filter(volcano_df,
                            category %in% c("Consensus — Up in FMC",
                                            "Consensus — Up in SMC"))) +
  scale_color_manual(values = volcano_colors,  name = NULL) +
  scale_size_manual( values = volcano_sizes,   name = NULL) +
  scale_shape_manual(values = volcano_shapes,  name = NULL) +
  scale_alpha_manual(values = volcano_alpha,   name = NULL) +
  geom_text_repel(
    data              = filter(volcano_df, label != ""),
    size              = 2.8,
    color             = "black",
    max.overlaps      = 80,
    segment.size      = 0.25,
    segment.color     = "grey50",
    box.padding       = 0.4,
    min.segment.length = 0.1,
    force             = 2,
    # Bold labels for consensus genes
    fontface = ifelse(
      filter(volcano_df, label != "")$gene %in% our_consensus,
      "bold", "plain"
    )
  ) +
  geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  guides(
    color = guide_legend(override.aes = list(size  = c(3, 3, 1.5, 1.5, 1),
                                             shape = c(18,18,16,16,16),
                                             alpha = 1)),
    size  = "none",
    shape = "none",
    alpha = "none"
  ) +
  labs(
    title    = "Differential expression: FMC vs SMC",
    subtitle = paste0("limma | ComBat-corrected | padj < 0.05, |log2FC| > log2(1.1)\n",
                      "Diamonds = consensus (4 methods, n = ", length(our_consensus),
                      ") | Circles = limma only"),
    x = "log2FC (fast − slow)",
    y = "-log10(p-value)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position   = "top",
    legend.text       = element_text(size = 9),
    legend.key.size   = unit(0.5, "cm")
  )

save_plot(p_volcano, "DEG_Volcano_limma", width = 9, height = 9)


# -----------------------------------------------------------------------------
# 16. HEATMAP — top consensus genes
# -----------------------------------------------------------------------------
message("\n=== Heatmap of consensus genes ===")

# Use all consensus genes (or top 50 if > 50)
genes_heatmap <- if (length(our_consensus) > 50) {
  consensus_table %>% head(50) %>% pull(gene)
} else {
  our_consensus
}

genes_in_matrix <- intersect(genes_heatmap, rownames(expr_combat))

if (length(genes_in_matrix) > 0) {

  mat_hm        <- expr_combat[genes_in_matrix, ]
  mat_hm_scaled <- t(scale(t(mat_hm)))

  # Cap at 99th percentile to reduce outlier effects
  cap <- quantile(abs(mat_hm_scaled), 0.99, na.rm = TRUE)
  mat_hm_scaled[mat_hm_scaled >  cap] <-  cap
  mat_hm_scaled[mat_hm_scaled < -cap] <- -cap

  # Column annotations
  ann_treatment <- factor(sObj$treatment,  levels = c("fast", "slow"))
  ann_patient   <- factor(sObj$patient)

  n_pat <- length(levels(ann_patient))
  col_treatment <- c("fast" = "#E41A1C", "slow" = "#377EB8")
  col_patient   <- setNames(
    colorRampPalette(brewer.pal(8, "Dark2"))(n_pat),
    levels(ann_patient)
  )

  col_fun <- colorRamp2(c(-cap, 0, cap),
                        c("steelblue", "white", "red3"))

  hm <- Heatmap(
    mat_hm_scaled,
    name                  = "Z-score",
    col                   = col_fun,
    column_split          = ann_treatment,
    cluster_columns       = TRUE,
    cluster_column_slices = TRUE,
    show_column_dend      = FALSE,
    show_column_names     = FALSE,
    column_title_gp       = gpar(fontsize = 11, fontface = "bold"),
    column_gap            = unit(3, "mm"),
    cluster_rows          = TRUE,
    show_row_dend         = FALSE,
    row_names_gp          = gpar(fontsize = 7),
    top_annotation = HeatmapAnnotation(
      Treatment = ann_treatment,
      Patient   = ann_patient,
      col       = list(Treatment = col_treatment,
                       Patient   = col_patient),
      annotation_name_gp = gpar(fontsize = 9)
    )
  )

  save_base_plot_smb(
    draw(hm,
         column_title = paste0("Consensus DEGs — FMC vs SMC (n = ",
                               length(genes_in_matrix), " genes)")),
    "DEG_Heatmap_consensus_genes", out_dir = OUT_DIR, width = 14, height = 10
  )

} else {
  warning("No consensus genes found in ComBat matrix — check gene names.")
}


# -----------------------------------------------------------------------------
# 17. SUMMARY TABLE — cutoffs and gene counts
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("  ============ CUTOFFS USED ============")
message("  limma    padj < ", CUTOFF_PADJ,
        " & |FC| > log2(1.1)  : n = ", length(sig_limma))
message("  Wilcoxon padj < ", CUTOFF_PADJ,
        " & |FC| > log2(1.1)  : n = ", length(sig_wilcox))
message("  LR       LASSO selected             : n = ", length(sig_lr))
message("  LSVC     top ", CUTOFF_LSVC_N,
        " by |weight|          : n = ", length(sig_lsvc))
message("  Consensus (intersection 4 methods)  : n = ",
        length(our_consensus))
message("  ======================================")


# -----------------------------------------------------------------------------
# 18. ADD CONSENSUS FLAG TO SEURAT OBJECT AND SAVE
# -----------------------------------------------------------------------------
sObj$is_consensus_DEG <- colnames(sObj) %in% our_consensus  # always FALSE
# (consensus is a gene list, not a per-cell flag — store in misc slot)
sObj@misc$DEG_consensus   <- our_consensus
sObj@misc$DEG_limma       <- sig_limma
sObj@misc$DEG_wilcox      <- sig_wilcox
sObj@misc$DEG_lr          <- sig_lr
sObj@misc$DEG_lsvc        <- sig_lsvc
sObj@misc$scores_combined <- scores_combined

saveRDS(sObj, OUTPUT_RDS)
message("\n  Saved: ", OUTPUT_RDS)


# -----------------------------------------------------------------------------
# 19. SESSION INFO
# -----------------------------------------------------------------------------
message("\n=== Session information ===")

# =============================================================================
# TIMER — end
# =============================================================================
.script_elapsed <- proc.time() - .script_start_time
.elapsed_sec    <- .script_elapsed["elapsed"]
.elapsed_min    <- floor(.elapsed_sec / 60)
.elapsed_s      <- round(.elapsed_sec %% 60, 1)
message(sprintf(
  "\n[TIMER] Script finished : %s",
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
))
message(sprintf(
  "[TIMER] Total runtime   : %d min %.1f sec  (%.1f sec total)",
  .elapsed_min, .elapsed_s, .elapsed_sec
))

sessionInfo()
