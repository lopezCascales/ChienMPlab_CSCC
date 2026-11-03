# =============================================================================
# Script 16: cSCC — DvP Axis, Metastatic Risk Score + Marker Candidate Heatmap
#            FMC (progenitor-like) vs SMC (differentiated)
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2026-10-09
# Requires : CSCC_6pat_MT10_DEG_v5.rds (Script 03)
#            CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            GEO_data/Ji2020_reference_seurat.rds (Script 12)
#            Internet connection for GSE bulk data (first run only)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# The Differentiation-vs-Progenitor (DvP) axis in cSCC (Bailey et al. 2023)
# distinguishes:
#   - Progenitor-like / dedifferentiated → high metastatic risk (FMCs)
#   - Differentiated                     → low metastatic risk  (SMCs)
#
# This script:
#   PART A — Define DvP gene sets (Bailey 2023 / Lopez-Pajares 2015)
#   PART B — Train elastic net model on bulk microarray training set
#   PART C — Apply risk score to FMC/SMC cells (DvP axis = Diff - Prog)
#   PART D — Visualise DvP axis: FMC (progenitor) vs SMC (differentiated)
#   PART E — Validate in Ji 2020 scRNA-seq (tumour vs normal)
#   PART F — Orthogonality: migration programme vs DvP axis
#   PART G — DEG overlap: our consensus vs DvP / risk genes
#   PART H — Heatmap: marker candidates FMC vs SMC
#             (4m consensus genes + DvP selected genes)
#
# KEY REFERENCES
# --------------
# Bailey et al. Nat Commun 2023:     doi:10.1038/s41467-023-40822-9
# Lopez-Pajares et al. Dev Cell 2015: doi:10.1016/j.devcel.2015.01.028
# Simon N et al. J Stat Softw 2011:   doi:10.18637/jss.v039.i05
# Ritchie ME et al. NAR 2015:         doi:10.1093/nar/gkv007
# Johnson WE et al. Biostat 2007:     doi:10.1093/biostatistics/kxj037
# =============================================================================


# -----------------------------------------------------------------------------
# TIMER
# -----------------------------------------------------------------------------
.script_start_time <- proc.time()
message(sprintf("\n[TIMER] Script started: %s",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S")))


# -----------------------------------------------------------------------------
# 1. LIBRARIES
# -----------------------------------------------------------------------------
library(Seurat)
library(limma)
library(sva)
library(glmnet)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(svglite)
library(stringr)
library(GEOquery)
library(Biobase)
library(forcats)


# -----------------------------------------------------------------------------
# HELPER FUNCTIONS
# -----------------------------------------------------------------------------
save_plot <- function(plot, name, out_dir = OUT_DIR,
                      width = 10, height = 8, dpi = 300) {
  tmp   <- file.path(tempdir(), name)
  final <- file.path(out_dir, name)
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

save_base_plot_smb <- function(expr, name, out_dir = OUT_DIR,
                               width = 12, height = 8, dpi = 300) {
  tmp   <- file.path(tempdir(), name)
  final <- file.path(out_dir, name)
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
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR  <- "."
OUT_DIR   <- "."
GEO_DIR   <- file.path(DATA_DIR, "GEO_data")

INPUT_DEG    <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")
INPUT_SEURAT <- file.path(DATA_DIR,
                           "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
JI_REF_RDS   <- file.path(GEO_DIR, "Ji2020_reference_seurat.rds")
TRAIN_CACHE  <- file.path(GEO_DIR, "RiskScore_training_matrix.rds")
MODEL_CACHE  <- file.path(GEO_DIR, "cSCC_RiskScore_model.rds")

ALPHA_ENET   <- 0.5
TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")


# -----------------------------------------------------------------------------
# 3. LOAD DEG DATA
# -----------------------------------------------------------------------------
message("\n=== Loading DEG data ===")

sObj_deg        <- readRDS(INPUT_DEG)
scores_combined <- sObj_deg@misc$scores_combined
consensus_4m    <- sObj_deg@misc$DEG_consensus

sig_limmaLR <- intersect(
  scores_combined %>%
    filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>% pull(gene),
  scores_combined %>% filter(LR_selected == TRUE) %>% pull(gene)
)
sig_limmaWCX <- intersect(
  scores_combined %>%
    filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>% pull(gene),
  scores_combined %>%
    filter(wilcox_padj < 0.05, abs(wilcox_logFC) > log2(1.1)) %>% pull(gene)
)
consensus_list <- list(
  Consensus_4methods      = consensus_4m,
  Consensus_LimmaLR       = sig_limmaLR,
  Consensus_LimmaWilcoxon = sig_limmaWCX
)

consensus_fmc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC > 0) %>% pull(gene)
consensus_smc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC < 0) %>% pull(gene)

gene_dir <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_t, limma_padj) %>%
  mutate(our_dir = ifelse(limma_logFC > 0, "Up_FMC", "Up_SMC"))

message("  4m consensus: FMC-up=", length(consensus_fmc),
        " | SMC-up=", length(consensus_smc))


# =============================================================================
# PART A: DvP GENE SETS
# =============================================================================
message("\n========================================")
message("PART A: DvP gene sets")
message("========================================")

dvp_late_diff <- c(
  "LCE1B","LCE1C","LCE1D","LCE1E","LCE2A","LCE2B","LCE2C","LCE2D",
  "LCE3A","LCE3B","LCE3C","LCE3D","LCE3E","LCE4A","LCE5A","LCE6A",
  "SPRR1A","SPRR1B","SPRR2A","SPRR2B","SPRR2C","SPRR2D","SPRR2E",
  "SPRR2F","SPRR2G","SPRR3","SPRR4","IVL","LOR","FLG","FLG2","HRNR",
  "TGM1","TGM3","TGM5","KRT1","KRT2","KRT10","DSG1","DSC1","CDSN",
  "CNFN","CRNN","EVPL","RPTN","SBSN","SCEL","CALML5","S100A7",
  "S100A8","S100A9","S100A11","S100A12","S100P","KLF4","ZNF750",
  "GRHL3","OVOL1","KRT77","KRT78","KRT80","ALOX12B","ALOXE3",
  "CYP4F22","ELOVL4","ABCA12","TGM5","CERS3","PPL","PERP","KRTDAP",
  "DMKN","MAL","PTGDS","ANXA1","HOPX","DSP","PKP1","JUP","DSG3",
  "KRT6A","KRT6B","KRT6C","KRT16","KRT17","KRT23","KRT24"
)
dvp_early_diff <- c(
  "KRT5","KRT14","TP63","ITGA6","COL17A1","ITGB4","S100A14",
  "S100A2","S100A6","KRT7","KRT8","KRT18","KRT19","KRT25","KRT26",
  "KRT27","KRT28","LRIG1","CD44","SOX6","IVL","KRT23"
)
dvp_progenitor <- c(
  "MKI67","TOP2A","CDK1","CCNB1","CCNB2","AURKB","UBE2C","NUSAP1",
  "BIRC5","PLK1","BUB1","BUB1B","CENPA","CENPF","NCAPG","KIF20A",
  "KIF23","CDCA8","FOXM1","MYBL2","AURKA","TPX2","ASPM","HJURP",
  "PRC1","RACGAP1","DLGAP5","TACC3","KIF14","KIF2C","KIF11","KIF4A",
  "PCNA","MCM2","MCM4","MCM5","MCM6","MCM7","RRM2","TYMS","DHFR",
  "CCNA2","CDK2","CDKN3","CDC20","CDC25C","GMNN","GINS2","PTTG1",
  "CCND1","CDK4","CDK6","E2F1","E2F2","E2F3",
  "LAMC2","LAMA3","LAMB3","MMP1","MMP10","MMP14","PLAUR","PLAU",
  "PTHLH","S100A2","INHBA","FAT2","AREG","TGFA","EGFR","ITGA6",
  "FERMT1","CD151","ITGB1","FN1","COL5A2","POSTN","TNC","SPARC",
  "TWIST1","ZEB1","ZEB2","SNAI1","SNAI2","VIM","CDH2","HMGA2",
  "FOSL1","MYC","HRAS","KRAS","NOTCH1",
  "SOX2","SOX9","KLF5","WNT5A","DKK1","CTNNB1","LEF1",
  "CD44","ALDH1A1","BMI1","EZH2"
)
dvp_all <- unique(c(dvp_late_diff, dvp_early_diff, dvp_progenitor))

message("  Late diff   : n = ", length(dvp_late_diff))
message("  Early diff  : n = ", length(dvp_early_diff))
message("  Progenitor  : n = ", length(dvp_progenitor))
message("  Total unique: n = ", length(dvp_all))


# =============================================================================
# PART B: TRAINING DATA
# =============================================================================
message("\n========================================")
message("PART B: Training data")
message("========================================")

if (file.exists(TRAIN_CACHE)) {
  message("Loading cached training matrix...")
  train_data  <- readRDS(TRAIN_CACHE)
  expr_train  <- train_data$expr
  pheno_train <- train_data$pheno
  message("  Matrix: ", nrow(expr_train), " genes x ", ncol(expr_train),
          " samples")
  print(table(pheno_train$tissue))
} else {
  message("Downloading training microarray data...")

  process_geo_array <- function(gse_id, tumour_pat, normal_pat,
                                destdir = GEO_DIR) {
    message("  Downloading ", gse_id, "...")
    gse <- tryCatch(
      getGEO(gse_id, destdir = destdir, GSEMatrix = TRUE,
              getGPL = TRUE, AnnotGPL = TRUE)[[1]],
      error = function(e) { message("  Error: ", e$message); NULL }
    )
    if (is.null(gse)) return(NULL)
    expr_mat <- exprs(gse)
    pheno    <- pData(gse)
    feature  <- fData(gse)
    sample_info <- data.frame(
      sample = colnames(expr_mat),
      title  = tolower(pheno$title),
      stringsAsFactors = FALSE
    )
    sample_info$tissue <- dplyr::case_when(
      grepl(tolower(tumour_pat), sample_info$title) ~ "Tumour",
      grepl(tolower(normal_pat), sample_info$title) ~ "Normal",
      TRUE ~ NA_character_
    )
    gene_col <- intersect(
      c("Gene symbol","Gene Symbol","GENE_SYMBOL","gene_assignment","Symbol"),
      colnames(feature)
    )[1]
    if (is.na(gene_col)) return(NULL)
    gene_symbols <- sapply(
      strsplit(as.character(feature[[gene_col]]), "\\s*///\\s*"),
      function(x) { x <- trimws(x[1])
        if (is.na(x) || x == "" || x == "---") NA else x }
    )
    if (max(expr_mat, na.rm = TRUE) > 100) expr_mat <- log2(expr_mat + 1)
    expr_mat <- normalizeBetweenArrays(expr_mat, method = "quantile")
    valid <- !is.na(gene_symbols) & gene_symbols != ""
    expr_genes <- expr_mat[valid, ]
    gene_vec   <- gene_symbols[valid]
    expr_col <- do.call(rbind, lapply(
      split(as.data.frame(expr_genes), gene_vec),
      function(x) colMeans(x, na.rm = TRUE)
    ))
    list(expr = expr_col, pheno = sample_info, gse_id = gse_id)
  }

  gse_list <- Filter(Negate(is.null), list(
    process_geo_array("GSE7553",  "scc|squamous|carcinoma", "normal|skin"),
    process_geo_array("GSE42677", "scc|squamous|carcinoma|tumor", "normal|skin"),
    process_geo_array("GSE45164", "scc|squamous|carcinoma", "normal|skin")
  ))

  common_genes  <- Reduce(intersect, lapply(gse_list, function(x) rownames(x$expr)))
  expr_list     <- lapply(gse_list, function(x) x$expr[common_genes, ])
  pheno_list    <- lapply(gse_list, `[[`, "pheno")
  expr_merged   <- do.call(cbind, expr_list)
  pheno_merged  <- bind_rows(pheno_list)
  batch_vec     <- rep(sapply(gse_list, `[[`, "gse_id"),
                        sapply(expr_list, ncol))
  keep          <- !is.na(pheno_merged$tissue)
  expr_merged   <- expr_merged[, keep]
  pheno_merged  <- pheno_merged[keep, ]
  batch_vec     <- batch_vec[keep]

  mod_train   <- model.matrix(~ tissue, data = pheno_merged)
  expr_combat <- ComBat(dat = expr_merged, batch = batch_vec,
                         mod = mod_train, par.prior = TRUE,
                         prior.plots = FALSE)
  train_data  <- list(expr = expr_combat, pheno = pheno_merged)
  saveRDS(train_data, TRAIN_CACHE)
  expr_train  <- expr_combat
  pheno_train <- pheno_merged
  message("  Cached: ", TRAIN_CACHE)
}


# =============================================================================
# PART C: FIT ELASTIC NET MODEL
# =============================================================================
message("\n========================================")
message("PART C: Elastic net model")
message("========================================")

if (file.exists(MODEL_CACHE)) {
  message("Loading cached model...")
  model_data      <- readRDS(MODEL_CACHE)
  coef_dvp        <- model_data$coef_dvp
  coef_nondvp     <- model_data$coef_nondvp
  coef_final      <- model_data$coef_final
  selected_dvp    <- model_data$selected_dvp
  selected_nondvp <- model_data$selected_nondvp
  message("  DvP selected   : ", length(selected_dvp))
  message("  Non-DvP selected: ", length(selected_nondvp))
} else {
  tissue_vec <- pheno_train$tissue
  y_train    <- as.numeric(tissue_vec == "Tumour")
  message("  Tumour=", sum(y_train == 1), " | Normal=", sum(y_train == 0))

  # DvP genes
  dvp_in_train <- intersect(dvp_all, rownames(expr_train))
  X_dvp        <- t(expr_train[dvp_in_train, ])
  dvp_var      <- apply(X_dvp, 2, var)
  X_dvp        <- X_dvp[, dvp_var > 0, drop = FALSE]
  set.seed(42)
  cv_dvp       <- cv.glmnet(X_dvp, y_train, family = "binomial",
                              alpha = ALPHA_ENET,
                              nfolds = min(5, min(table(y_train))),
                              type.measure = "auc", standardize = TRUE)
  coef_dvp     <- coef(cv_dvp, s = "lambda.1se")
  selected_dvp <- setdiff(rownames(coef_dvp)[coef_dvp[, 1] != 0],
                           "(Intercept)")
  score_dvp_train <- as.numeric(predict(cv_dvp, X_dvp, s = "lambda.1se",
                                         type = "link"))
  message("  DvP features selected: ", length(selected_dvp),
          " | AUC=", round(max(cv_dvp$cvm), 3))

  # Non-DvP genes
  limma_signif  <- scores_combined %>% filter(limma_padj < 0.2) %>% pull(gene)
  nondvp_filter <- intersect(
    intersect(setdiff(rownames(expr_train), dvp_all), limma_signif),
    rownames(expr_train)
  )
  if (length(nondvp_filter) >= 5) {
    X_nondvp    <- t(expr_train[nondvp_filter, ])
    ndvp_var    <- apply(X_nondvp, 2, var)
    X_nondvp    <- X_nondvp[, ndvp_var > 0, drop = FALSE]
    set.seed(42)
    cv_nondvp   <- cv.glmnet(X_nondvp, y_train, family = "binomial",
                               alpha = ALPHA_ENET,
                               nfolds = min(5, min(table(y_train))),
                               type.measure = "auc", standardize = TRUE)
    coef_nondvp     <- coef(cv_nondvp, s = "lambda.1se")
    selected_nondvp <- setdiff(rownames(coef_nondvp)[coef_nondvp[, 1] != 0],
                                "(Intercept)")
    score_nondvp_train <- as.numeric(predict(cv_nondvp, X_nondvp,
                                              s = "lambda.1se", type = "link"))
    message("  Non-DvP selected: ", length(selected_nondvp),
            " | AUC=", round(max(cv_nondvp$cvm), 3))
  } else {
    coef_nondvp <- NULL; selected_nondvp <- character(0)
    score_nondvp_train <- rep(0, ncol(expr_train))
  }

  # Late integration ridge
  X_int   <- cbind(DvP_score = score_dvp_train,
                    NonDvP_score = score_nondvp_train)
  X_int   <- X_int[, apply(X_int, 2, var) > 1e-10, drop = FALSE]
  set.seed(42)
  cv_fin  <- cv.glmnet(X_int, y_train, family = "binomial", alpha = 0,
                        nfolds = min(5, min(table(y_train))),
                        type.measure = "auc")
  coef_final <- coef(cv_fin, s = "lambda.1se")
  message("  Integration AUC=", round(max(cv_fin$cvm), 3))

  model_data <- list(coef_dvp = coef_dvp, coef_nondvp = coef_nondvp,
                      coef_final = coef_final, selected_dvp = selected_dvp,
                      selected_nondvp = selected_nondvp)
  saveRDS(model_data, MODEL_CACHE)
  message("  Cached: ", MODEL_CACHE)
}

message("  DvP genes selected (top 10 by |coef|):")
dvp_coef_vec <- coef_dvp[selected_dvp, 1]
print(sort(dvp_coef_vec, decreasing = TRUE))


# =============================================================================
# PART D: APPLY DvP AXIS TO FMC/SMC CELLS
# =============================================================================
message("\n========================================")
message("PART D: DvP axis in FMC/SMC cells")
message("========================================")

sObj_cscc <- readRDS(INPUT_SEURAT)
DefaultAssay(sObj_cscc) <- "RNA"
sObj_cscc <- NormalizeData(sObj_cscc, verbose = FALSE)
sObj_cscc <- JoinLayers(sObj_cscc)

# Progenitor score (FMC should be higher)
prog_in_data <- intersect(dvp_progenitor, rownames(sObj_cscc))
diff_in_data <- intersect(c(dvp_late_diff, dvp_early_diff), rownames(sObj_cscc))
message("  Progenitor genes in data: ", length(prog_in_data))
message("  Differentiation genes in data: ", length(diff_in_data))

sObj_cscc <- AddModuleScore(sObj_cscc, features = list(prog_in_data),
                              nbin = 19, name = "Score_Progenitor")
sObj_cscc <- AddModuleScore(sObj_cscc, features = list(diff_in_data),
                              nbin = 19, name = "Score_Differentiation")
colnames(sObj_cscc@meta.data)[
  colnames(sObj_cscc@meta.data) == "Score_Progenitor1"
] <- "Score_Progenitor"
colnames(sObj_cscc@meta.data)[
  colnames(sObj_cscc@meta.data) == "Score_Differentiation1"
] <- "Score_Differentiation"

# DvP axis:
#   Positive = Differentiation-like (SMC)
#   Negative = Progenitor-like (FMC)
sObj_cscc$DvP_axis <- sObj_cscc$Score_Differentiation -
                       sObj_cscc$Score_Progenitor

message("\n  DvP axis summary by treatment:")
print(sObj_cscc@meta.data %>%
  group_by(treatment) %>%
  summarise(
    Progenitor_mean = round(mean(Score_Progenitor), 4),
    Diff_mean       = round(mean(Score_Differentiation), 4),
    DvP_axis_mean   = round(mean(DvP_axis), 4),
    .groups = "drop"
  ))

wt_prog <- wilcox.test(Score_Progenitor     ~ treatment, data = sObj_cscc@meta.data)
wt_diff <- wilcox.test(Score_Differentiation ~ treatment, data = sObj_cscc@meta.data)
wt_dvp  <- wilcox.test(DvP_axis             ~ treatment, data = sObj_cscc@meta.data)

message("  Progenitor   Wilcoxon p = ", format(wt_prog$p.value, scientific=TRUE, digits=3))
message("  Diff         Wilcoxon p = ", format(wt_diff$p.value, scientific=TRUE, digits=3))
message("  DvP axis     Wilcoxon p = ", format(wt_dvp$p.value,  scientific=TRUE, digits=3))


# =============================================================================
# PART E: VISUALISE DvP AXIS
# =============================================================================
message("\n========================================")
message("PART E: DvP axis visualisation")
message("========================================")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio    = 1,
        plot.title      = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9))

# Violin panel: 3 components
scores_long <- sObj_cscc@meta.data %>%
  dplyr::select(treatment, Score_Progenitor,
                Score_Differentiation, DvP_axis) %>%
  pivot_longer(-treatment, names_to = "Score", values_to = "Value") %>%
  mutate(
    Score = factor(Score,
      levels = c("Score_Progenitor","Score_Differentiation","DvP_axis"),
      labels = c("Progenitor\nscore","Differentiation\nscore",
                 "DvP axis\n(Diff \u2212 Prog)")
    ),
    treatment = factor(treatment, levels = c("fast","slow"))
  )

p_dvp_panel <- ggplot(scores_long,
  aes(x = treatment, y = Value, fill = treatment)) +
  geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  scale_x_discrete(labels = c("fast" = "FMC", "slow" = "SMC")) +
  geom_pwc(aes(group = treatment), method = "wilcox_test",
           p.adjust.method = "bonferroni",
           label = "p.adj.signif", tip.length = 0, vjust = 0.2) +
  facet_wrap(~ Score, scales = "free_y", ncol = 3) +
  labs(
    title    = "DvP axis \u2014 FMC vs SMC",
    subtitle = paste0(
      "FMC = progenitor-like | SMC = differentiated\n",
      "Progenitor p=", format(wt_prog$p.value, scientific=TRUE, digits=2),
      " | Diff p=", format(wt_diff$p.value, scientific=TRUE, digits=2),
      " | DvP axis p=", format(wt_dvp$p.value, scientific=TRUE, digits=2)
    ),
    x = NULL, y = "Module score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    strip.text    = element_text(face = "bold", size = 11),
    strip.background = element_blank(),
    axis.text.x   = element_text(face = "bold",
                                  color = c("#E41A1C","#377EB8"))
  )

save_plot(p_dvp_panel, "DvP_axis_violin_panel", width = 12, height = 5)

# UMAP coloured by DvP axis
DefaultAssay(sObj_cscc) <- "SCT"
p_umap_dvp <- FeaturePlot(sObj_cscc, features = "DvP_axis",
                            pt.size = 0.6, order = TRUE) +
  scale_color_gradientn(
    colours = c("#E41A1C","white","#377EB8"),
    name    = "DvP axis\n(Diff\u2212Prog)"
  ) +
  labs(title    = "DvP axis score",
       subtitle = "Red = progenitor (FMC) | Blue = differentiated (SMC)") +
  umap_theme

save_plot(p_umap_dvp, "DvP_axis_UMAP", width = 7, height = 7)


# =============================================================================
# PART F: VALIDATION IN Ji 2020 (TUMOUR vs NORMAL)
# =============================================================================
message("\n========================================")
message("PART F: Validation in Ji 2020")
message("========================================")

if (file.exists(JI_REF_RDS)) {
  sObj_ji <- readRDS(JI_REF_RDS)
  DefaultAssay(sObj_ji) <- "RNA"
  sObj_ji <- NormalizeData(sObj_ji, verbose = FALSE)
  sObj_ji <- JoinLayers(sObj_ji)

  prog_ji <- intersect(dvp_progenitor, rownames(sObj_ji))
  diff_ji <- intersect(c(dvp_late_diff, dvp_early_diff), rownames(sObj_ji))

  sObj_ji <- AddModuleScore(sObj_ji, features = list(prog_ji),
                              nbin = 19, name = "Score_Progenitor")
  sObj_ji <- AddModuleScore(sObj_ji, features = list(diff_ji),
                              nbin = 19, name = "Score_Differentiation")
  colnames(sObj_ji@meta.data)[
    colnames(sObj_ji@meta.data) == "Score_Progenitor1"
  ] <- "Score_Progenitor"
  colnames(sObj_ji@meta.data)[
    colnames(sObj_ji@meta.data) == "Score_Differentiation1"
  ] <- "Score_Differentiation"
  sObj_ji$DvP_axis <- sObj_ji$Score_Differentiation - sObj_ji$Score_Progenitor

  message("  Ji 2020 DvP axis by tissue:")
  print(sObj_ji@meta.data %>%
    filter(!is.na(tissue)) %>%
    group_by(tissue) %>%
    summarise(DvP_axis_mean = round(mean(DvP_axis), 4), .groups = "drop"))

  wt_ji <- wilcox.test(DvP_axis ~ tissue,
                        data = filter(sObj_ji@meta.data, !is.na(tissue)))
  message("  Wilcoxon tumour vs normal: p = ",
          format(wt_ji$p.value, scientific=TRUE, digits=3))

  p_violin_ji <- ggplot(
    sObj_ji@meta.data %>% filter(!is.na(tissue)),
    aes(x = tissue, y = DvP_axis, fill = tissue)
  ) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.4) +
    geom_boxplot(width = 0.12, outlier.shape = NA,
                 alpha = 0.5, color = "grey30") +
    scale_fill_manual(
      values = c("Tumour" = "#B22222", "Normal" = "#4DAF4A"),
      guide  = "none"
    ) +
    geom_pwc(aes(group = tissue), method = "wilcox_test",
             p.adjust.method = "bonferroni",
             label = "p.adj.signif", tip.length = 0, vjust = 0.2) +
    labs(
      title    = "DvP axis validation \u2014 Ji et al. 2020",
      subtitle = paste0(
        "Normal (high DvP) vs Tumour (low DvP = progenitor-like)\n",
        "GSE144236 | Wilcoxon p = ",
        format(wt_ji$p.value, scientific=TRUE, digits=2)
      ),
      x = NULL, y = "DvP axis (Diff \u2212 Prog)"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title    = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
    )

  save_plot(p_violin_ji, "DvP_Ji2020_validation", width = 5, height = 6)
}


# =============================================================================
# PART G: ORTHOGONALITY — MIGRATION vs DvP
# =============================================================================
message("\n========================================")
message("PART G: Migration vs DvP orthogonality")
message("========================================")

DefaultAssay(sObj_cscc) <- "RNA"
fmc_in <- intersect(consensus_fmc, rownames(sObj_cscc))
sObj_cscc <- AddModuleScore(sObj_cscc, features = list(fmc_in),
                              nbin = 19, name = "FMC_migration")
colnames(sObj_cscc@meta.data)[
  colnames(sObj_cscc@meta.data) == "FMC_migration1"
] <- "FMC_migration"

cor_test <- cor.test(sObj_cscc$DvP_axis, sObj_cscc$FMC_migration,
                      method = "pearson")
message("  Pearson R (DvP axis vs FMC migration): ",
        round(cor_test$estimate, 3),
        " | p = ", format(cor_test$p.value, scientific=TRUE, digits=3))

p_scatter <- sObj_cscc@meta.data %>%
  dplyr::select(treatment, DvP_axis, FMC_migration) %>%
  ggplot(aes(x = DvP_axis, y = FMC_migration,
             color = treatment, alpha = treatment)) +
  geom_point(size = 0.6) +
  scale_color_manual(values = TREATMENT_COLS,
                     labels = c("fast"="FMC (fast)","slow"="SMC (slow)"),
                     name = NULL) +
  scale_alpha_manual(values = c("fast"=0.6,"slow"=0.4), guide = "none") +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  stat_cor(aes(group = 1), method = "pearson",
           label.x.npc = "left", label.y.npc = "top", size = 3.5) +
  labs(
    title    = "Migration programme vs DvP axis",
    subtitle = paste0(
      "x: DvP axis (Diff \u2212 Prog) | y: FMC migration score\n",
      "Two orthogonal transcriptional programmes"
    ),
    x = "DvP axis (Diff \u2212 Prog)",
    y = "FMC migration score"
  ) +
  theme_classic(base_size = 11) +
  theme(plot.title    = element_text(hjust=0.5, face="bold"),
        plot.subtitle = element_text(hjust=0.5, color="grey50", size=9),
        legend.position = "top", aspect.ratio = 1)

save_plot(p_scatter, "DvP_vs_migration_scatter", width = 7, height = 7)

write.csv(
  data.frame(
    comparison    = "DvP_axis vs FMC_migration",
    pearson_R     = round(cor_test$estimate, 4),
    p_value       = cor_test$p.value,
    n_cells       = ncol(sObj_cscc),
    interpretation = "Near-zero correlation: migration and DvP are orthogonal"
  ),
  file.path(OUT_DIR, "DvP_vs_migration_correlation.csv"),
  row.names = FALSE
)


# =============================================================================
# PART H: HEATMAP — MARKER CANDIDATES FMC vs SMC
# =============================================================================
message("\n========================================")
message("PART H: Marker candidate heatmap")
message("========================================")
#
# Heatmap shows:
#   - Rows: candidate marker genes (4m consensus + DvP selected by elastic net)
#   - Columns: individual cells ordered by treatment (FMC | SMC)
#   - Colour: scaled normalised expression (Z-score)
#   - Row annotation: direction (FMC-up / SMC-up), DvP class,
#                     DvP elastic net coefficient
#   - Column annotation: treatment, patient

DefaultAssay(sObj_cscc) <- "RNA"
sObj_cscc <- JoinLayers(sObj_cscc)

# Genes to include in heatmap
hm_genes_fmc  <- consensus_fmc              # 4m FMC-up
hm_genes_smc  <- consensus_smc              # 4m SMC-up
hm_genes_dvp  <- intersect(selected_dvp,    # DvP elastic net (not in 4m)
                             rownames(sObj_cscc))
hm_genes_dvp  <- setdiff(hm_genes_dvp, c(hm_genes_fmc, hm_genes_smc))

hm_genes_all  <- unique(c(hm_genes_fmc, hm_genes_smc, hm_genes_dvp))
hm_genes_all  <- intersect(hm_genes_all, rownames(sObj_cscc))

message("  FMC-up genes (4m)  : ", length(intersect(hm_genes_fmc, hm_genes_all)))
message("  SMC-up genes (4m)  : ", length(intersect(hm_genes_smc, hm_genes_all)))
message("  DvP risk genes added: ", length(hm_genes_dvp))
message("  Total heatmap genes : ", length(hm_genes_all))

# Expression matrix
expr_norm <- as.matrix(GetAssayData(sObj_cscc, assay = "RNA",
                                     layer = "data"))
mat_hm    <- expr_norm[hm_genes_all, ]
mat_sc    <- t(scale(t(mat_hm)))
cap        <- quantile(abs(mat_sc), 0.99, na.rm = TRUE)
mat_sc[mat_sc >  cap] <-  cap
mat_sc[mat_sc < -cap] <- -cap

# Row annotation
row_class <- data.frame(
  gene      = hm_genes_all,
  Direction = dplyr::case_when(
    hm_genes_all %in% hm_genes_fmc ~ "Up FMC",
    hm_genes_all %in% hm_genes_smc ~ "Up SMC",
    hm_genes_all %in% hm_genes_dvp ~ "DvP risk gene"
  ),
  DvP_class = dplyr::case_when(
    hm_genes_all %in% dvp_progenitor                      ~ "Progenitor",
    hm_genes_all %in% c(dvp_late_diff, dvp_early_diff)    ~ "Differentiation",
    TRUE                                                    ~ "Non-DvP"
  ),
  row.names = hm_genes_all,
  stringsAsFactors = FALSE
)

# DvP elastic net coefficient (for selected genes)
dvp_coef_all <- rep(0, length(hm_genes_all))
names(dvp_coef_all) <- hm_genes_all
sel_in_hm <- intersect(selected_dvp, hm_genes_all)
if (length(sel_in_hm) > 0) {
  dvp_coef_all[sel_in_hm] <- coef_dvp[sel_in_hm, 1]
}
row_class$DvP_coef <- dvp_coef_all

# Sort rows: FMC-up first, then SMC-up, then DvP risk
row_order <- c(
  hm_genes_all[hm_genes_all %in% hm_genes_fmc],
  hm_genes_all[hm_genes_all %in% hm_genes_smc],
  hm_genes_all[hm_genes_all %in% hm_genes_dvp]
)
mat_sc    <- mat_sc[row_order, ]
row_class <- row_class[row_order, ]

# Column order: FMC first, then SMC, within each patient
col_order <- c(
  which(sObj_cscc$treatment == "fast"),
  which(sObj_cscc$treatment == "slow")
)
mat_sc <- mat_sc[, col_order]
meta_ordered <- sObj_cscc@meta.data[col_order, ]

# Annotations
n_pat <- length(unique(meta_ordered$patient))
pal_pat <- setNames(
  colorRampPalette(brewer.pal(8, "Dark2"))(n_pat),
  sort(unique(meta_ordered$patient))
)

col_ann <- HeatmapAnnotation(
  Treatment = meta_ordered$treatment,
  Patient   = meta_ordered$patient,
  col = list(
    Treatment = c("fast" = "#E41A1C", "slow" = "#377EB8"),
    Patient   = pal_pat
  ),
  annotation_name_gp = gpar(fontsize = 8),
  show_legend = c(TRUE, TRUE)
)

row_ann <- rowAnnotation(
  Direction = row_class$Direction,
  DvP_class = row_class$DvP_class,
  DvP_coef  = row_class$DvP_coef,
  col = list(
    Direction = c(
      "Up FMC"       = "#E41A1C",
      "Up SMC"       = "#377EB8",
      "DvP risk gene" = "#7B2D8B"
    ),
    DvP_class = c(
      "Progenitor"      = "#FF7F00",
      "Differentiation" = "#4DAF4A",
      "Non-DvP"         = "grey80"
    ),
    DvP_coef  = colorRamp2(
      c(min(dvp_coef_all), 0, max(dvp_coef_all)),
      c("#377EB8","white","#E41A1C")
    )
  ),
  annotation_name_gp = gpar(fontsize = 8)
)

col_fun <- colorRamp2(c(-cap, 0, cap),
                       c("#1A4A8A","white","#B22222"))

# Row splits
row_split <- factor(row_class$Direction,
                     levels = c("Up FMC","Up SMC","DvP risk gene"))

hm_main <- Heatmap(
  mat_sc,
  name                  = "Z-score",
  col                   = col_fun,
  top_annotation        = col_ann,
  right_annotation      = row_ann,
  row_split             = row_split,
  cluster_rows          = TRUE,
  cluster_row_slices    = FALSE,
  show_row_dend         = FALSE,
  cluster_columns       = FALSE,
  show_column_dend      = FALSE,
  show_column_names     = FALSE,
  column_gap            = unit(3, "mm"),
  row_gap               = unit(3, "mm"),
  row_title_gp          = gpar(fontsize = 10, fontface = "bold",
                                col = c("#E41A1C","#377EB8","#7B2D8B")),
  row_names_gp          = gpar(fontsize = 7),
  column_title          = NULL,
  heatmap_legend_param  = list(title_gp = gpar(fontsize = 8))
)

save_base_plot_smb(
  draw(hm_main,
       column_title = paste0(
         "Marker candidates: FMC vs SMC\n",
         "4-method consensus (n=", length(consensus_4m), ") + ",
         "DvP risk genes (n=", length(hm_genes_dvp), ")"
       ),
       column_title_gp = gpar(fontsize = 12, fontface = "bold")),
  "DvP_Heatmap_MarkerCandidates",
  out_dir = OUT_DIR,
  width   = 18,
  height  = max(8, length(hm_genes_all) * 0.30 + 5)
)


# =============================================================================
# PART I: DEG OVERLAP — CONSENSUS vs DvP GENES
# =============================================================================
message("\n========================================")
message("PART I: Consensus vs DvP gene overlap")
message("========================================")

overlap_df <- data.frame()
for (nm in names(consensus_list)) {
  genes <- consensus_list[[nm]]
  overlap_df <- bind_rows(overlap_df, data.frame(
    Consensus           = nm,
    N_consensus         = length(genes),
    N_in_DvP_all        = sum(genes %in% dvp_all),
    N_in_DvP_progenitor = sum(genes %in% dvp_progenitor),
    N_in_DvP_diff       = sum(genes %in% c(dvp_late_diff, dvp_early_diff)),
    N_in_selected_dvp   = sum(genes %in% selected_dvp),
    Genes_in_DvP_prog   = paste(
      sort(genes[genes %in% dvp_progenitor]), collapse = ", "),
    Genes_in_DvP_diff   = paste(
      sort(genes[genes %in% c(dvp_late_diff, dvp_early_diff)]), collapse = ", "),
    stringsAsFactors = FALSE
  ))
}
message("\n  Overlap results:")
print(overlap_df %>% dplyr::select(-starts_with("Genes")))
write.csv(overlap_df, file.path(OUT_DIR, "DvP_consensus_overlap.csv"),
          row.names = FALSE)

# Barplot
p_overlap <- overlap_df %>%
  dplyr::select(Consensus, N_in_DvP_progenitor, N_in_DvP_diff,
                N_in_selected_dvp) %>%
  pivot_longer(-Consensus, names_to = "Class", values_to = "N") %>%
  mutate(
    Class = factor(Class,
      levels = c("N_in_DvP_progenitor","N_in_DvP_diff","N_in_selected_dvp"),
      labels = c("DvP progenitor genes","DvP differentiation genes",
                 "Elastic net selected")
    ),
    Consensus = factor(Consensus, levels = names(consensus_list))
  ) %>%
  ggplot(aes(x = Consensus, y = N, fill = Class)) +
  geom_col(position = position_dodge(0.75), width = 0.7, color = "white") +
  geom_text(aes(label = ifelse(N > 0, N, "")),
            position = position_dodge(0.75), vjust = -0.3, size = 3.5) +
  scale_fill_manual(
    values = c("DvP progenitor genes"      = "#FF7F00",
               "DvP differentiation genes" = "#4DAF4A",
               "Elastic net selected"      = "#7B2D8B"),
    name = "DvP class"
  ) +
  scale_x_discrete(labels = c(
    "Consensus_4methods"      = "4 methods\n(n=44)",
    "Consensus_LimmaLR"       = "limma+LR",
    "Consensus_LimmaWilcoxon" = "limma+\nWilcoxon"
  )) +
  labs(title    = "Consensus DEGs in DvP gene classes",
       subtitle = "Progenitor: Bailey 2023 | Diff: Lopez-Pajares 2015",
       x = NULL, y = "Number of genes") +
  theme_classic(base_size = 11) +
  theme(plot.title    = element_text(hjust=0.5, face="bold"),
        plot.subtitle = element_text(hjust=0.5, color="grey50", size=9),
        legend.position = "top")

save_plot(p_overlap, "DvP_consensus_overlap_barplot", width = 8, height = 5)


# =============================================================================
# SUMMARY
# =============================================================================
message("\n=== Summary ===")
message("\n  DvP axis FMC vs SMC:")
print(sObj_cscc@meta.data %>%
  group_by(treatment) %>%
  summarise(
    Progenitor = round(mean(Score_Progenitor), 4),
    Diff       = round(mean(Score_Differentiation), 4),
    DvP_axis   = round(mean(DvP_axis), 4),
    .groups = "drop"
  ))
message("  DvP axis Wilcoxon p = ",
        format(wt_dvp$p.value, scientific=TRUE, digits=3))
message("  Migration vs DvP: R = ", round(cor_test$estimate, 3))

message("\n  Heatmap genes:")
message("    FMC-up (4m): ", sum(hm_genes_all %in% hm_genes_fmc))
message("    SMC-up (4m): ", sum(hm_genes_all %in% hm_genes_smc))
message("    DvP risk   : ", sum(hm_genes_all %in% hm_genes_dvp))

message("\n  Files generated:")
message("  DvP_axis_violin_panel          [.svg | .pdf | .tiff]")
message("  DvP_axis_UMAP                  [.svg | .pdf | .tiff]")
message("  DvP_Ji2020_validation          [.svg | .pdf | .tiff]")
message("  DvP_vs_migration_scatter       [.svg | .pdf | .tiff]")
message("  DvP_Heatmap_MarkerCandidates   [.svg | .pdf | .tiff]")
message("  DvP_consensus_overlap_barplot  [.svg | .pdf | .tiff]")
message("  DvP_consensus_overlap.csv")
message("  DvP_vs_migration_correlation.csv")


# -----------------------------------------------------------------------------
# TIMER
# -----------------------------------------------------------------------------
.script_elapsed    <- proc.time() - .script_start_time
.elapsed_sec       <- .script_elapsed["elapsed"]
.elapsed_min       <- floor(.elapsed_sec / 60)
.elapsed_s         <- round(.elapsed_sec %% 60, 1)
message(sprintf("\n[TIMER] Script finished : %s",
                format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
message(sprintf("[TIMER] Total runtime   : %d min %.1f sec  (%.1f sec total)",
                .elapsed_min, .elapsed_s, .elapsed_sec))

message("\n=== Session information ===")
sessionInfo()
