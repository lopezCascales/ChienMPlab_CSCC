# =============================================================================
# Script 10C: CSCC scRNA-seq — scMalignantFinder Results Analysis
#             Malignancy status in FMCs vs SMCs
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            scMalignantFinder_results.csv (Script 10B)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# We test three key questions:
#
#   Q1. What fraction of FMCs vs SMCs are classified as malignant by
#       scMalignantFinder? A higher malignancy rate in FMCs would support
#       the hypothesis that fast migration is a hallmark of tumour cell
#       invasiveness, not a general keratinocyte behaviour.
#
#   Q2. Does malignancy probability (continuous score) differ significantly
#       between FMCs and SMCs? A higher probability in FMCs suggests
#       a more aggressive transcriptional programme.
#
#   Q3. How does scMalignantFinder prediction agree with our SingleR
#       cell type annotation? High agreement validates both methods.
#
# OUTPUTS
# -------
#   - UMAP coloured by malignancy prediction and probability
#   - Violin: malignancy probability FMC vs SMC (per patient)
#   - Stacked barplot: % malignant per patient × treatment
#   - Pairwise agreement heatmap: scMalignantFinder vs SingleR
#   - DEG analysis: malignant FMC vs malignant SMC (confirmed tumour cells only)
#   - Contingency tables and statistical tests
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
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(svglite)
library(stringr)


# -----------------------------------------------------------------------------
# HELPER FUNCTIONS
# -----------------------------------------------------------------------------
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
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR      <- "."
OUT_DIR       <- "."
INPUT_RDS     <- file.path(DATA_DIR,
                            "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
SMF_RESULTS   <- file.path(DATA_DIR, "scMalignantFinder_results.csv")
OUTPUT_RDS    <- file.path(OUT_DIR,
                            "CSCC_6pat_MT10_scMalignantFinder_v5.rds")


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT AND IMPORT scMalignantFinder RESULTS
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 02 first.")
}
sObj <- readRDS(INPUT_RDS)
message("  Cells: ", ncol(sObj))

# Import scMalignantFinder results
if (!file.exists(SMF_RESULTS)) {
  stop("scMalignantFinder results not found: ", SMF_RESULTS,
       "\nRun Scripts 10A and 10B first.")
}

message("\n=== Importing scMalignantFinder results ===")
smf_res <- read.csv(SMF_RESULTS, row.names = 1)

message("  Cells in results : ", nrow(smf_res))
message("  Prediction distribution:")
print(table(smf_res$scMalignantFinder_prediction))

# Add to Seurat object
sObj <- AddMetaData(sObj, smf_res)

message("\n  Added columns: scMalignantFinder_prediction, malignancy_probability")


# -----------------------------------------------------------------------------
# 4. SUMMARY TABLES
# -----------------------------------------------------------------------------
message("\n=== Summary tables ===")

# Q1: Malignancy rate per treatment
message("\n  Q1 — Malignancy rate per treatment:")
tab_treatment <- sObj@meta.data %>%
  group_by(treatment, scMalignantFinder_prediction) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(treatment) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  arrange(treatment, desc(pct))
print(tab_treatment)

# Per patient × treatment
tab_patient <- sObj@meta.data %>%
  group_by(patient, treatment, scMalignantFinder_prediction) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient, treatment) %>%
  mutate(pct = round(100 * n / sum(n), 1))

# Cross-tab: SingleR vs scMalignantFinder
message("\n  Agreement: SingleR (blueprint_main) vs scMalignantFinder:")
tab_agreement <- table(
  SingleR    = sObj$singleR_blueprint_main,
  scMalignant = sObj$scMalignantFinder_prediction
)
print(tab_agreement)

# Save tables
write.csv(tab_treatment,
          file.path(OUT_DIR, "SMF_malignancy_byTreatment.csv"),
          row.names = FALSE)
write.csv(tab_patient,
          file.path(OUT_DIR, "SMF_malignancy_byPatient_treatment.csv"),
          row.names = FALSE)
write.csv(as.data.frame.matrix(tab_agreement),
          file.path(OUT_DIR, "SMF_agreement_SingleR_vs_scMalignantFinder.csv"))
message("  Tables saved.")


# -----------------------------------------------------------------------------
# 5. STATISTICAL TEST: MALIGNANCY RATE FMC vs SMC
# -----------------------------------------------------------------------------
message("\n=== Statistical tests ===")

# Fisher's exact test per patient (paired)
contingency_global <- table(
  treatment  = sObj$treatment,
  malignant  = sObj$scMalignantFinder_prediction == "Malignant"
)
fisher_global <- fisher.test(contingency_global)
message("\n  Global Fisher's test (FMC vs SMC malignancy rate):")
message("  p-value = ", round(fisher_global$p.value, 4))
message("  Odds ratio = ", round(fisher_global$estimate, 3))
print(contingency_global)

# Wilcoxon on malignancy_probability
wt <- wilcox.test(
  malignancy_probability ~ treatment,
  data = sObj@meta.data
)
message("\n  Wilcoxon test (malignancy probability FMC vs SMC):")
message("  p-value = ", format(wt$p.value, scientific = TRUE, digits = 3))

# Per-patient Wilcoxon (more conservative, accounts for patient effect)
message("\n  Per-patient Wilcoxon tests:")
pat_tests <- sObj@meta.data %>%
  group_by(patient) %>%
  summarise(
    p_value   = tryCatch(
      wilcox.test(malignancy_probability ~ treatment)$p.value,
      error = function(e) NA_real_
    ),
    median_fast = median(malignancy_probability[treatment == "fast"],
                         na.rm = TRUE),
    median_slow = median(malignancy_probability[treatment == "slow"],
                         na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))
print(pat_tests)

write.csv(pat_tests,
          file.path(OUT_DIR, "SMF_wilcoxon_perPatient.csv"),
          row.names = FALSE)


# -----------------------------------------------------------------------------
# 6. UMAP — COLOURED BY MALIGNANCY
# -----------------------------------------------------------------------------
message("\n=== UMAP plots ===")

DefaultAssay(sObj) <- "SCT"

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio    = 1,
        plot.title      = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9))

# Binary prediction
p_umap_pred <- DimPlot(
  sObj,
  group.by  = "scMalignantFinder_prediction",
  cols      = c("Malignant" = "#B22222", "Normal" = "#377EB8"),
  pt.size   = 0.6,
  reduction = "umap"
) +
  labs(title    = "scMalignantFinder prediction",
       subtitle = paste0("Malignant: ",
                         sum(sObj$scMalignantFinder_prediction == "Malignant",
                             na.rm = TRUE),
                         " | Normal: ",
                         sum(sObj$scMalignantFinder_prediction == "Normal",
                             na.rm = TRUE))) +
  umap_theme

# Continuous probability score
p_umap_prob <- FeaturePlot(
  sObj,
  features  = "malignancy_probability",
  reduction = "umap",
  pt.size   = 0.6,
  order     = TRUE
) +
  scale_color_gradientn(
    colours = c("#377EB8","white","#B22222"),
    name    = "Malignancy\nprobability"
  ) +
  labs(title    = "Malignancy probability",
       subtitle = "scMalignantFinder score per cell") +
  umap_theme

# Split by treatment
p_umap_split <- DimPlot(
  sObj,
  group.by   = "scMalignantFinder_prediction",
  split.by   = "treatment",
  cols       = c("Malignant" = "#B22222", "Normal" = "#377EB8"),
  pt.size    = 0.6,
  reduction  = "umap"
) +
  labs(title = "Malignancy prediction by treatment") +
  umap_theme

umap_panel <- (p_umap_pred | p_umap_prob) / p_umap_split
save_plot(umap_panel, "SMF_UMAP_malignancy", width = 16, height = 14)


# -----------------------------------------------------------------------------
# 7. VIOLIN — MALIGNANCY PROBABILITY FMC vs SMC
# -----------------------------------------------------------------------------
message("\n=== Violin plots ===")

p_violin_global <- ggplot(
  sObj@meta.data,
  aes(x = treatment, y = malignancy_probability, fill = treatment)
) +
  geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.4) +
  geom_boxplot(width = 0.15, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(
    values = c("fast" = "#E41A1C", "slow" = "#377EB8"),
    labels = c("fast" = "FMC", "slow" = "SMC"),
    guide  = "none"
  ) +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)", "slow" = "SMCs\n(slow)")) +
  geom_pwc(
    aes(group = treatment),
    method          = "wilcox_test",
    p.adjust.method = "bonferroni",
    label           = "p.adj.signif",
    tip.length      = 0,
    vjust           = 0.2
  ) +
  labs(
    title    = "Malignancy probability — FMC vs SMC",
    subtitle = paste0("scMalignantFinder | Wilcoxon test\n",
                      "p = ", format(wt$p.value, scientific = TRUE, digits = 3)),
    x = NULL,
    y = "Malignancy probability"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    axis.text.x   = element_text(face = "bold", size = 11,
                                  color = c("#E41A1C","#377EB8"))
  )

# Per patient, split by treatment
p_violin_patient <- ggplot(
  sObj@meta.data,
  aes(x = patient, y = malignancy_probability, fill = treatment)
) +
  geom_violin(alpha = 0.75, position = position_dodge(0.8),
              trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.5,
               position = position_dodge(0.8), color = "grey30") +
  scale_fill_manual(
    values  = c("fast" = "#E41A1C", "slow" = "#377EB8"),
    labels  = c("fast" = "FMC", "slow" = "SMC"),
    name    = NULL
  ) +
  labs(
    title    = "Malignancy probability per patient",
    subtitle = "scMalignantFinder | FMC (red) vs SMC (blue)",
    x = NULL, y = "Malignancy probability"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    axis.text.x   = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

save_plot(p_violin_global / p_violin_patient,
          "SMF_violin_malignancyProbability",
          width = 8, height = 12)


# -----------------------------------------------------------------------------
# 8. STACKED BARPLOT — % MALIGNANT PER PATIENT × TREATMENT
# -----------------------------------------------------------------------------
message("\n=== Stacked barplot ===")

p_bar_patient <- tab_patient %>%
  mutate(
    x_label = paste0(patient, "\n(", treatment, ")"),
    fill_col = scMalignantFinder_prediction
  ) %>%
  ggplot(aes(x = x_label, y = pct,
             fill = fill_col)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = ifelse(pct > 5, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(
    values = c("Malignant" = "#B22222", "Normal" = "#377EB8"),
    name   = "scMalignantFinder"
  ) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 101)) +
  facet_wrap(~ treatment, scales = "free_x",
             labeller = labeller(treatment = c(
               "fast" = "FMCs (fast)", "slow" = "SMCs (slow)"
             ))) +
  labs(
    title    = "Malignancy classification per patient",
    subtitle = "scMalignantFinder | % Malignant vs Normal per cell group",
    x = NULL, y = "Cells (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    axis.text.x   = element_text(angle = 30, hjust = 1, size = 9),
    strip.text    = element_text(face = "bold"),
    strip.background = element_blank(),
    legend.position  = "top"
  )

save_plot(p_bar_patient, "SMF_barplot_malignancy_perPatient",
          width = 10, height = 6)


# -----------------------------------------------------------------------------
# 9. PAIRWISE AGREEMENT HEATMAP: SingleR vs scMalignantFinder
# -----------------------------------------------------------------------------
message("\n=== Pairwise agreement heatmap ===")

comp_methods <- c(
  "singleR_blueprint_main",
  "singleR_hpca_main",
  "scMalignantFinder_prediction"
)
comp_methods <- intersect(comp_methods, colnames(sObj@meta.data))

# Build agreement matrix (% cells where both methods agree)
agree_mat <- matrix(
  NA_real_,
  nrow = length(comp_methods), ncol = length(comp_methods),
  dimnames = list(comp_methods, comp_methods)
)
for (i in comp_methods) {
  for (j in comp_methods) {
    agree_mat[i, j] <- mean(
      as.character(sObj@meta.data[[i]]) ==
      as.character(sObj@meta.data[[j]]),
      na.rm = TRUE
    ) * 100
  }
}

clean_labels <- gsub("singleR_|_main|scMalignantFinder_", "", comp_methods) %>%
  gsub("_", "\n", .)

hm_agree <- Heatmap(
  agree_mat,
  name            = "% agreement",
  col             = colorRamp2(c(0, 50, 100),
                                c("#377EB8","white","#B22222")),
  cluster_rows    = FALSE,
  cluster_columns = FALSE,
  row_labels      = clean_labels,
  column_labels   = clean_labels,
  row_names_gp    = gpar(fontsize = 9),
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 30,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sprintf("%.0f%%", agree_mat[i, j]), x, y,
              gp = gpar(fontsize = 10, fontface = "bold"))
  }
)

save_base_plot_smb(
  draw(hm_agree,
       column_title = "Pairwise agreement — SingleR vs scMalignantFinder",
       column_title_gp = gpar(fontsize = 11, fontface = "bold")),
  "SMF_agreement_heatmap",
  out_dir = OUT_DIR, width = 8, height = 7
)


# -----------------------------------------------------------------------------
# 10. SUBSET TO CONFIRMED MALIGNANT CELLS — DEG ANALYSIS
# -----------------------------------------------------------------------------
# The most biologically rigorous comparison: FMC vs SMC restricted to
# cells classified as malignant by scMalignantFinder.
# This removes putative non-malignant contaminants from the DEG analysis.

message("\n=== DEG analysis: Malignant FMC vs Malignant SMC ===")

sObj_mal <- subset(
  sObj,
  subset = scMalignantFinder_prediction == "Malignant"
)

message("  Malignant cells: ", ncol(sObj_mal),
        " / ", ncol(sObj), " total")
message("  Malignant FMC: ",
        sum(sObj_mal$treatment == "fast"))
message("  Malignant SMC: ",
        sum(sObj_mal$treatment == "slow"))

# Quick DEG comparison on malignant cells only (Wilcoxon, for speed)
DefaultAssay(sObj_mal) <- "RNA"
Idents(sObj_mal)       <- "treatment"

# FindMarkers requires at least 3 cells per group
if (sum(sObj_mal$treatment == "fast") >= 3 &
    sum(sObj_mal$treatment == "slow") >= 3) {

  deg_malignant <- FindMarkers(
    sObj_mal,
    ident.1    = "fast",
    ident.2    = "slow",
    test.use   = "wilcox",
    min.pct    = 0.1,
    logfc.threshold = log(1.1)
  ) %>%
    rownames_to_column("gene") %>%
    arrange(p_val_adj)

  n_sig_mal <- nrow(filter(deg_malignant, p_val_adj < 0.05))
  message("  DEGs in malignant cells (padj<0.05): ", n_sig_mal)

  write.csv(deg_malignant,
            file.path(OUT_DIR, "SMF_DEGs_malignantFMC_vs_malignantSMC.csv"),
            row.names = FALSE)
  message("  Saved: SMF_DEGs_malignantFMC_vs_malignantSMC.csv")

  # Volcano of malignant-only DEGs
  p_volcano_mal <- deg_malignant %>%
    mutate(
      sig      = p_val_adj < 0.05 & abs(avg_log2FC) > log2(1.1),
      direction = case_when(
        sig & avg_log2FC > 0 ~ "Up in Malignant FMC",
        sig & avg_log2FC < 0 ~ "Up in Malignant SMC",
        TRUE ~ "NS"
      ),
      label = ifelse(sig & abs(avg_log2FC) > quantile(
        abs(avg_log2FC[sig]), 0.85, na.rm = TRUE),
        gene, "")
    ) %>%
    ggplot(aes(x = avg_log2FC, y = -log10(p_val),
               color = direction, label = label)) +
    geom_point(aes(
      size  = ifelse(direction != "NS", 1.5, 0.4),
      alpha = ifelse(direction != "NS", 0.8, 0.15)
    )) +
    ggrepel::geom_text_repel(
      size = 2.6, color = "black", max.overlaps = 40,
      segment.size = 0.2, box.padding = 0.35
    ) +
    scale_color_manual(
      values = c("Up in Malignant FMC" = "#E41A1C",
                 "Up in Malignant SMC" = "#377EB8",
                 "NS"                  = "grey80"),
      name = NULL
    ) +
    scale_size_identity() +
    scale_alpha_identity() +
    geom_vline(xintercept = c(-log2(1.1), log2(1.1)),
               linetype = "dashed", color = "grey40", linewidth = 0.35) +
    geom_hline(yintercept = -log10(0.05),
               linetype = "dashed", color = "grey40", linewidth = 0.35) +
    labs(
      title    = "DEGs: Malignant FMC vs Malignant SMC",
      subtitle = paste0(
        "scMalignantFinder-confirmed malignant cells only\n",
        "Wilcoxon | n=", sum(sObj_mal$treatment == "fast"),
        " FMC | n=", sum(sObj_mal$treatment == "slow"), " SMC"
      ),
      x = "log2FC (fast − slow)",
      y = "-log10(p-value)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title    = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
      legend.position = "top",
      aspect.ratio    = 1
    )

  save_plot(p_volcano_mal, "SMF_volcano_malignantFMC_vs_malignantSMC",
            width = 8, height = 8)
}


# -----------------------------------------------------------------------------
# 11. SAVE UPDATED SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Saving updated Seurat object ===")
sObj@misc$SMF_summary        <- tab_treatment
sObj@misc$SMF_fisher_test    <- fisher_global
sObj@misc$SMF_wilcoxon_test  <- wt
sObj@misc$SMF_per_patient    <- pat_tests

saveRDS(sObj, OUTPUT_RDS)
message("  Saved: ", OUTPUT_RDS)


# -----------------------------------------------------------------------------
# 12. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("\n  scMalignantFinder results:")
print(table(sObj$treatment, sObj$scMalignantFinder_prediction))

message("\n  Fisher's test (malignancy rate FMC vs SMC):")
message("  p = ", round(fisher_global$p.value, 4),
        " | OR = ", round(fisher_global$estimate, 3))

message("\n  Wilcoxon (malignancy probability FMC vs SMC):")
message("  p = ", format(wt$p.value, scientific = TRUE, digits = 3))

message("\n  Files generated:")
message("  SMF_UMAP_malignancy                      [.svg | .pdf | .tiff]")
message("  SMF_violin_malignancyProbability         [.svg | .pdf | .tiff]")
message("  SMF_barplot_malignancy_perPatient        [.svg | .pdf | .tiff]")
message("  SMF_agreement_heatmap                    [.svg | .pdf | .tiff]")
message("  SMF_volcano_malignantFMC_vs_malignantSMC [.svg | .pdf | .tiff]")
message("  SMF_malignancy_byTreatment.csv")
message("  SMF_malignancy_byPatient_treatment.csv")
message("  SMF_agreement_SingleR_vs_scMalignantFinder.csv")
message("  SMF_wilcoxon_perPatient.csv")
message("  SMF_DEGs_malignantFMC_vs_malignantSMC.csv")
message("  CSCC_6pat_MT10_scMalignantFinder_v5.rds")


# -----------------------------------------------------------------------------
# TIMER — end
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
