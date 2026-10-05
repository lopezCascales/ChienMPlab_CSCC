# =============================================================================
# Script 11: CSCC scRNA-seq — Cell Cycle Analysis
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# Cell cycle state is a critical confound in scRNA-seq analysis, but also
# a biologically meaningful readout of tumour cell behaviour. In cSCC:
#
#   - FMCs (fast migrating cells) are hypothesised to be more proliferative,
#     as fast migration and high proliferation are both hallmarks of invasive
#     tumour cells.
#   - SMCs (slow migrating cells) may be in a more quiescent G1 state,
#     consistent with a "go or grow" tumour cell dichotomy.
#
# Cell cycle phases were assigned in Script 01 using CellCycleScoring()
# with Macosko et al. 2015 gene sets. Cell cycle effects were REGRESSED OUT
# (CCDifference) before DEG analysis in Scripts 03-06, so what we examine
# here is the DISTRIBUTION of phases BEFORE regression — i.e., the natural
# cell cycle state of FMCs vs SMCs.
#
# ANALYSES
# --------
#   1. Phase proportion barplot (stacked) — overall FMC vs SMC
#   2. Phase proportion grouped barplot + statistics — per patient
#   3. Proliferation score violin (AddModuleScore, 29-gene signature)
#   4. S + G2M combined score (cycling cells fraction)
#   5. Per-patient cycling cell % + Wilcoxon test
#   6. UMAP coloured by phase and S/G2M scores
#   7. Combined panel figure
#
# KEY REFERENCES
# --------------
# - Cell cycle scoring: Macosko EZ et al. Cell. 2015;161(5):1202-1214.
#                       doi:10.1016/j.cell.2015.05.002
# - "Go or grow" dichotomy: Hatzikirou H et al. Math Med Biol. 2012;29:49-65.
#                            doi:10.1093/imammb/dqq011
# - AddModuleScore: Tirosh I et al. Science. 2016;352(6282):189-196.
#                   doi:10.1126/science.aad0501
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
library(tidyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(patchwork)
library(RColorBrewer)
library(svglite)
library(ComplexHeatmap)
library(circlize)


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
DATA_DIR  <- "."
OUT_DIR   <- "."
INPUT_RDS <- file.path(DATA_DIR,
                        "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")

# Color palettes
PHASE_COLS     <- c("G1" = "#AEC6E8", "S" = "#FDBE85", "G2M" = "#A1D99B")
TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 02 first.")
}

sObj <- readRDS(INPUT_RDS)
message("  Cells: ", ncol(sObj))

# Verify cell cycle columns exist
required_cc <- c("Phase","S.Score","G2M.Score","CCDifference")
missing_cc  <- setdiff(required_cc, colnames(sObj@meta.data))
if (length(missing_cc) > 0) {
  stop("Missing cell cycle columns: ", paste(missing_cc, collapse = ", "),
       "\nCell cycle scoring should have been run in Script 01.")
}

message("  Cell cycle phase distribution:")
print(table(sObj$Phase, sObj$treatment))


# -----------------------------------------------------------------------------
# 4. PHASE PROPORTION TABLE
# -----------------------------------------------------------------------------
message("\n=== Computing phase proportions ===")

# Overall proportions (for stacked barplot)
cc_table <- table(sObj$Phase, sObj$treatment) %>%
  prop.table(margin = 2) %>%
  as.data.frame() %>%
  dplyr::rename(Phase = Var1, Treatment = Var2, Proportion = Freq) %>%
  mutate(
    Percentage = Proportion * 100,
    Phase      = factor(Phase, levels = c("G1","S","G2M")),
    Treatment  = factor(Treatment, levels = c("fast","slow"))
  )

cc_counts <- table(sObj$Phase, sObj$treatment) %>%
  as.data.frame() %>%
  dplyr::rename(Phase = Var1, Treatment = Var2, N = Freq)

cc_full <- left_join(cc_table, cc_counts, by = c("Phase","Treatment"))

message("\n  Phase proportions (%):")
print(cc_full %>% dplyr::select(Phase, Treatment, Percentage, N))

write.csv(cc_full,
          file.path(OUT_DIR, "CC_phase_proportions.csv"),
          row.names = FALSE)

# Per-patient proportions (for grouped barplot + statistics)
cc_patient <- sObj@meta.data %>%
  group_by(patient, treatment, Phase) %>%
  summarise(N = n(), .groups = "drop") %>%
  group_by(patient, treatment) %>%
  mutate(
    Proportion = N / sum(N) * 100,
    Phase      = factor(Phase, levels = c("G1","S","G2M")),
    Treatment  = factor(treatment, levels = c("fast","slow"))
  ) %>%
  ungroup()

write.csv(cc_patient,
          file.path(OUT_DIR, "CC_phase_proportions_perPatient.csv"),
          row.names = FALSE)


# -----------------------------------------------------------------------------
# 5. STACKED BARPLOT — OVERALL PHASE DISTRIBUTION
# -----------------------------------------------------------------------------
message("\n=== Plot 1: Stacked barplot ===")

p_stack <- ggplot(cc_full,
                  aes(x = Treatment, y = Percentage, fill = Phase)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", Percentage)),
            position = position_stack(vjust = 0.5),
            size = 3.8, color = "grey20", fontface = "bold") +
  scale_fill_manual(values = PHASE_COLS, name = "Cell cycle\nphase") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)",
                               "slow" = "SMCs\n(slow)")) +
  labs(title    = "Cell cycle phase distribution",
       subtitle = "Proportion of cells per treatment group",
       x = NULL, y = "Cells (%)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey50"),
    legend.position = "right",
    axis.text.x   = element_text(size = 11, face = "bold",
                                  color = c("#E41A1C","#377EB8"))
  )

save_plot(p_stack, "CC_stacked_barplot", width = 5, height = 6)


# -----------------------------------------------------------------------------
# 6. GROUPED BARPLOT + STATISTICS — PER PATIENT
# -----------------------------------------------------------------------------
message("\n=== Plot 2: Grouped barplot per patient ===")

# Summary stats across patients
cc_stats <- cc_patient %>%
  group_by(Phase, Treatment) %>%
  summarise(
    mean_pct = mean(Proportion),
    se_pct   = sd(Proportion) / sqrt(n()),
    .groups  = "drop"
  )

# Wilcoxon test per phase
phase_tests <- cc_patient %>%
  group_by(Phase) %>%
  summarise(
    p_value = tryCatch(
      wilcox.test(Proportion ~ treatment)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  ) %>%
  mutate(
    p_adj   = p.adjust(p_value, method = "BH"),
    signif  = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

message("\n  Phase tests (FMC vs SMC per patient):")
print(phase_tests)

p_grouped <- ggplot(cc_stats,
                    aes(x = Phase, y = mean_pct,
                        fill = Treatment, group = Treatment)) +
  geom_col(position = position_dodge(0.7), width = 0.65,
           color = "white", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean_pct - se_pct,
                    ymax = mean_pct + se_pct),
                position = position_dodge(0.7),
                width = 0.25, linewidth = 0.6, color = "grey30") +
  geom_point(data  = cc_patient,
             aes(x = Phase, y = Proportion, color = Treatment),
             position = position_jitterdodge(dodge.width = 0.7,
                                              jitter.width = 0.1),
             size = 2, alpha = 0.65, shape = 16) +
  # Add significance labels
  geom_text(data = phase_tests,
            aes(x = Phase, y = 52, label = signif,
                group = NULL, fill = NULL),
            size = 5, color = "grey20", inherit.aes = FALSE) +
  scale_fill_manual(values  = TREATMENT_COLS,
                    labels  = c("fast" = "FMCs (fast)",
                                "slow" = "SMCs (slow)"),
                    name    = NULL) +
  scale_color_manual(values = c("fast" = "#C0392B", "slow" = "#2980B9"),
                     guide  = "none") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 58)) +
  labs(title    = "Cell cycle phases — FMCs vs SMCs",
       subtitle = "Mean ± SE across 6 patients | dots = individual patients | Wilcoxon BH-adjusted",
       x = "Cell cycle phase", y = "Cells (%)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, size = 9, color = "grey50"),
    legend.position = "top",
    axis.text.x     = element_text(size = 12, face = "bold")
  )

save_plot(p_grouped, "CC_grouped_barplot_perPatient", width = 7, height = 6)


# -----------------------------------------------------------------------------
# 7. PROLIFERATION SCORE
# -----------------------------------------------------------------------------
# 29-gene proliferation signature based on canonical cell cycle markers.
# Genes cover S-phase (PCNA, MCM family), G2/M (CCNB1/2, CDK1, PLK1),
# and pan-cycling markers (MKI67, TOP2A, AURKA/B, FOXM1).

message("\n=== Computing proliferation score ===")

prolif_genes <- list(c(
  "MKI67","TOP2A","PCNA","MCM2","MCM4","MCM5","MCM6","MCM7",
  "CCNA2","CCNB1","CCNB2","CDK1","CDK2","AURKA","AURKB",
  "PLK1","BUB1","BUB1B","FOXM1","MYBL2","RRM2","TYMS",
  "UBE2C","BIRC5","HMMR","NUSAP1","CDCA8","KIF23","KIF20A"
))

# Check how many genes are in data
DefaultAssay(sObj) <- "RNA"
prolif_in_data <- intersect(prolif_genes[[1]], rownames(sObj))
message("  Proliferation genes in data: ",
        length(prolif_in_data), " / ", length(prolif_genes[[1]]))

sObj <- AddModuleScore(sObj,
  features = list(prolif_in_data),
  nbin     = 19,
  name     = "Prolif_score"
)

# Rename column
colnames(sObj@meta.data)[
  colnames(sObj@meta.data) == "Prolif_score1"
] <- "Prolif_score"

# Wilcoxon test
wt_prolif <- wilcox.test(Prolif_score ~ treatment, data = sObj@meta.data)
message("  Proliferation score Wilcoxon p = ",
        format(wt_prolif$p.value, scientific = TRUE, digits = 3))

p_prolif <- ggplot(sObj@meta.data,
                   aes(x = treatment, y = Prolif_score, fill = treatment)) +
  geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.4) +
  geom_boxplot(width = 0.15, alpha = 0.5, outlier.shape = NA,
               color = "grey30") +
  geom_jitter(size = 0.3, alpha = 0.1,
              position = position_jitter(0.1), color = "grey40") +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)",
                               "slow" = "SMCs\n(slow)")) +
  geom_pwc(
    aes(group = treatment),
    method          = "wilcox_test",
    p.adjust.method = "bonferroni",
    label           = "p.adj.signif",
    tip.length      = 0, vjust = 0.2
  ) +
  labs(title    = "Proliferation score",
       subtitle = "29-gene signature | AddModuleScore",
       x = NULL, y = "Score") +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey50"),
    axis.text.x   = element_text(size = 11, face = "bold",
                                  color = c("#E41A1C","#377EB8"))
  )

save_plot(p_prolif, "CC_proliferation_score_violin", width = 4, height = 5)


# -----------------------------------------------------------------------------
# 8. CYCLING CELLS (S + G2M) FRACTION
# -----------------------------------------------------------------------------
message("\n=== Cycling cells analysis ===")

sObj@meta.data <- sObj@meta.data %>%
  mutate(
    cycling     = Phase %in% c("S","G2M"),
    S_G2M_score = S.Score + G2M.Score
  )

# Per-patient cycling fraction
cycling_patient <- sObj@meta.data %>%
  group_by(patient, treatment) %>%
  summarise(
    pct_cycling  = mean(cycling) * 100,
    mean_S_G2M   = mean(S_G2M_score),
    n_cells      = n(),
    .groups      = "drop"
  )

# Summary
message("\n  Cycling cells summary:")
cycling_patient %>%
  group_by(treatment) %>%
  summarise(
    mean_pct = round(mean(pct_cycling), 1),
    sd_pct   = round(sd(pct_cycling), 1),
    .groups  = "drop"
  ) %>%
  print()

# Wilcoxon test (per patient)
wt_cycling <- wilcox.test(pct_cycling ~ treatment, data = cycling_patient)
message("  Cycling fraction Wilcoxon p = ",
        round(wt_cycling$p.value, 4))

write.csv(cycling_patient,
          file.path(OUT_DIR, "CC_cycling_cells_perPatient.csv"),
          row.names = FALSE)

# Summary barplot with patient dots
cycling_summary <- cycling_patient %>%
  group_by(treatment) %>%
  summarise(mean_pct = mean(pct_cycling), .groups = "drop")

p_cycling <- ggplot(cycling_summary,
                    aes(x = treatment, y = mean_pct, fill = treatment)) +
  geom_col(width = 0.5, alpha = 0.75, color = "white") +
  geom_jitter(data = cycling_patient,
              aes(x = treatment, y = pct_cycling,
                  fill = treatment, color = treatment),
              size = 3.5, width = 0.08, shape = 21,
              stroke = 1.2, fill = "white") +
  scale_fill_manual(values  = TREATMENT_COLS, guide = "none") +
  scale_color_manual(values = c("fast" = "#C0392B", "slow" = "#2980B9"),
                     guide  = "none") +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)",
                               "slow" = "SMCs\n(slow)")) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, max(cycling_patient$pct_cycling) * 1.3)) +
  geom_pwc(
    data            = cycling_patient,
    aes(x = treatment, y = pct_cycling, group = treatment),
    method          = "wilcox_test",
    p.adjust.method = "bonferroni",
    label           = "p.adj.signif",
    tip.length      = 0, vjust = 0.2
  ) +
  labs(title    = "% Cycling cells (S + G2M)",
       subtitle = "Dots = individual patients (n=6)",
       x = NULL, y = "Cycling cells (%)") +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey50"),
    axis.text.x   = element_text(size = 11, face = "bold",
                                  color = c("#E41A1C","#377EB8"))
  )

save_plot(p_cycling, "CC_cycling_cells_pct", width = 4, height = 5)


# -----------------------------------------------------------------------------
# 9. S.SCORE AND G2M.SCORE VIOLIN PER TREATMENT
# -----------------------------------------------------------------------------
message("\n=== S.Score and G2M.Score violins ===")

scores_long <- sObj@meta.data %>%
  dplyr::select(treatment, S.Score, G2M.Score, CCDifference) %>%
  pivot_longer(cols = c(S.Score, G2M.Score, CCDifference),
               names_to = "score_type", values_to = "score") %>%
  mutate(score_type = factor(score_type,
                              levels = c("S.Score","G2M.Score","CCDifference")))

p_scores <- ggplot(scores_long,
                   aes(x = treatment, y = score, fill = treatment)) +
  geom_violin(alpha = 0.8, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  scale_x_discrete(labels = c("fast" = "FMC", "slow" = "SMC")) +
  geom_pwc(
    aes(group = treatment),
    method          = "wilcox_test",
    p.adjust.method = "BH",
    label           = "p.adj.signif",
    tip.length      = 0, vjust = 0.2, size = 3
  ) +
  facet_wrap(~ score_type, scales = "free_y", ncol = 3) +
  labs(
    title    = "Cell cycle scores — FMC vs SMC",
    subtitle = "Macosko et al. 2015 gene sets | Wilcoxon BH-adjusted",
    x = NULL, y = "Score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle   = element_text(hjust = 0.5, size = 9, color = "grey50"),
    strip.text      = element_text(face = "bold"),
    strip.background = element_blank(),
    axis.text.x     = element_text(face = "bold",
                                    color = c("#E41A1C","#377EB8"))
  )

save_plot(p_scores, "CC_SG2M_scores_violin", width = 10, height = 5)


# -----------------------------------------------------------------------------
# 10. UMAP COLOURED BY CELL CYCLE
# -----------------------------------------------------------------------------
message("\n=== UMAP coloured by cell cycle ===")

DefaultAssay(sObj) <- "SCT"

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio    = 1,
        plot.title      = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9))

p_umap_phase <- DimPlot(sObj, group.by = "Phase",
                         cols = PHASE_COLS, pt.size = 0.6) +
  labs(title = "Cell cycle phase") + umap_theme

p_umap_sscore <- FeaturePlot(sObj, features = "S.Score",
                              pt.size = 0.5, order = TRUE) +
  scale_color_gradientn(colours = c("grey90","#FDBE85","#E6550D"),
                        name = "S.Score") +
  labs(title = "S phase score") + umap_theme

p_umap_g2m <- FeaturePlot(sObj, features = "G2M.Score",
                            pt.size = 0.5, order = TRUE) +
  scale_color_gradientn(colours = c("grey90","#A1D99B","#31A354"),
                        name = "G2M.Score") +
  labs(title = "G2M phase score") + umap_theme

p_umap_prolif <- FeaturePlot(sObj, features = "Prolif_score",
                              pt.size = 0.5, order = TRUE) +
  scale_color_gradientn(colours = c("grey90","#FCAE91","#B22222"),
                        name = "Prolif.\nscore") +
  labs(title = "Proliferation score") + umap_theme

p_umap_phase_split <- DimPlot(sObj, group.by = "Phase",
                               split.by = "treatment",
                               cols = PHASE_COLS, pt.size = 0.5) +
  labs(title = "Cell cycle phase by treatment") + umap_theme

umap_cc_panel <- (p_umap_phase | p_umap_sscore |
                  p_umap_g2m   | p_umap_prolif) /
                 p_umap_phase_split

save_plot(umap_cc_panel, "CC_UMAP_cellcycle", width = 18, height = 14)


# -----------------------------------------------------------------------------
# 11. COMBINED PANEL FIGURE
# -----------------------------------------------------------------------------
message("\n=== Combined panel ===")

p_panel <- (p_stack | p_prolif | p_cycling) /
           p_grouped +
  plot_layout(heights = c(1, 1.2)) +
  plot_annotation(
    title    = "Cell cycle analysis — FMCs (fast) vs SMCs (slow) | cSCC",
    subtitle = paste0("6 patients | ",
                      ncol(sObj), " cells | ",
                      "Cell cycle scored with Macosko et al. 2015 gene sets"),
    theme = theme(
      plot.title    = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "grey50")
    )
  )

save_plot(p_panel, "CC_combined_panel", width = 16, height = 12)


# -----------------------------------------------------------------------------
# 12. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")

# Phase distribution
message("\n  Phase distribution (%):")
print(cc_full %>%
        dplyr::select(Phase, Treatment, Percentage) %>%
        pivot_wider(names_from = Treatment, values_from = Percentage))

# Cycling cells
message("\n  Cycling cells (S + G2M):")
cycling_patient %>%
  group_by(treatment) %>%
  summarise(
    mean_pct = round(mean(pct_cycling), 1),
    sd_pct   = round(sd(pct_cycling), 1)
  ) %>%
  print()
message("  Wilcoxon p = ", round(wt_cycling$p.value, 4))

# Phase tests
message("\n  Phase Wilcoxon tests (BH-adjusted):")
print(phase_tests)

message("\n  Files generated:")
message("  CC_stacked_barplot               [.svg | .pdf | .tiff]")
message("  CC_grouped_barplot_perPatient    [.svg | .pdf | .tiff]")
message("  CC_proliferation_score_violin    [.svg | .pdf | .tiff]")
message("  CC_cycling_cells_pct             [.svg | .pdf | .tiff]")
message("  CC_SG2M_scores_violin            [.svg | .pdf | .tiff]")
message("  CC_UMAP_cellcycle                [.svg | .pdf | .tiff]")
message("  CC_combined_panel                [.svg | .pdf | .tiff]")
message("  CC_phase_proportions.csv")
message("  CC_phase_proportions_perPatient.csv")
message("  CC_cycling_cells_perPatient.csv")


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
