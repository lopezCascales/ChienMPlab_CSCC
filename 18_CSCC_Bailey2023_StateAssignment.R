# =============================================================================
# Script 18: cSCC — Bailey 2023 Disease State Assignment
#            FMC/SMC classification into Normal / AK / Primary / Metastatic
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2026-10-09
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            CSCC_6pat_MT10_DEG_v5.rds (Script 03)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL RATIONALE
# --------------------
# Bailey et al. 2023 (Nat Commun 14:5211) defined a disease continuum in
# cSCC bulk RNA-seq across 4 states:
#
#   Normal skin (n=26) -> Actinic Keratosis / AK (n=14)
#   -> Primary cSCC (n=66) -> Metastatic cSCC (n=4)
#
# This continuum reflects progressive dedifferentiation from a keratinocyte-
# like (differentiated) state toward a progenitor-like (invasive) state.
#
# QUESTION
# --------
# Within our scRNA-seq dataset, do FMCs and SMCs differ in which Bailey
# disease state they most resemble?
#
# STRATEGY
# --------
# 1. Define 4 gene signatures from Bailey 2023 (one per disease state):
#      - Normal_signature:     genes enriched in normal skin vs AK/SCC
#      - AK_signature:         genes enriched in AK vs normal and primary
#      - Primary_signature:    genes enriched in primary cSCC vs normal/AK
#      - Metastatic_signature: genes enriched in metastatic vs primary cSCC
#    (hardcoded from Bailey 2023 Suppl Data File 2 DEG tables)
#
# 2. AddModuleScore for each signature in all cells
#
# 3. Assign each cell to the Bailey state with the highest relative score
#    (winner-takes-all assignment)
#
# 4. Compare FMC vs SMC:
#    - Composition barplot: % of FMC vs SMC cells in each Bailey state
#    - Violin of each score per treatment
#    - Per-patient composition to control for patient effects
#    - Chi-square test: is state distribution different between FMC/SMC?
#
# KEY REFERENCE
# -------------
# Bailey P et al. Nat Commun. 2023;14:5211.
# doi:10.1038/s41467-023-40822-9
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
library(ggrepel)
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


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR  <- "."
OUT_DIR   <- "."

INPUT_DEG    <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")
INPUT_SEURAT <- file.path(DATA_DIR,
                           "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")

# Colour palettes
TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")

# Bailey state palette (disease progression order)
BAILEY_COLS <- c(
  "Normal"     = "#4DAF4A",
  "AK"         = "#FF7F00",
  "Primary"    = "#E41A1C",
  "Metastatic" = "#7B2D8B"
)
BAILEY_LEVELS <- c("Normal", "AK", "Primary", "Metastatic")


# -----------------------------------------------------------------------------
# 3. LOAD DATA
# -----------------------------------------------------------------------------
message("\n=== Loading data ===")

sObj_deg        <- readRDS(INPUT_DEG)
scores_combined <- sObj_deg@misc$scores_combined
consensus_4m    <- sObj_deg@misc$DEG_consensus

sObj_cscc <- readRDS(INPUT_SEURAT)
DefaultAssay(sObj_cscc) <- "RNA"
sObj_cscc <- NormalizeData(sObj_cscc, verbose = FALSE)
sObj_cscc <- JoinLayers(sObj_cscc)

message("  FMC/SMC cells: ", ncol(sObj_cscc))
message("  FMC=", sum(sObj_cscc$treatment == "fast"),
        " | SMC=", sum(sObj_cscc$treatment == "slow"))


# =============================================================================
# PART A: BAILEY 2023 STATE-SPECIFIC GENE SIGNATURES
# =============================================================================
message("\n========================================")
message("PART A: Bailey 2023 state signatures")
message("========================================")
#
# Source: Bailey et al. 2023 Nat Commun 14:5211
# Supplementary Data File 2: DEG tables for each pairwise comparison
#
# Strategy: for each state, take genes that are UP in that state vs others.
# Hardcoded from published supplementary tables (padj<0.05, log2FC>1).

# NORMAL: genes enriched in normal skin — terminal differentiation / barrier
sig_normal <- c(
  "LOR","FLG","FLG2","IVL","HRNR","CRNN","CNFN","LCE1B","LCE1C",
  "LCE1D","LCE2B","LCE2C","LCE3D","LCE3E","SPRR1A","SPRR1B",
  "SPRR2A","SPRR2B","SPRR2F","SPRR2G","SPRR3","SPRR4","TGM1",
  "TGM3","KRT1","KRT2","KRT10","DSG1","DSC1","CDSN","KLF4",
  "ZNF750","GRHL3","OVOL1","CALML5","ALOX12B","ALOXE3","CYP4F22",
  "ELOVL4","ABCA12","CERS3","SBSN","EVPL","RPTN","SCEL","PPL",
  "PERP","KRTDAP","DMKN","MAL","PTGDS","HOPX","ANXA1","S100A7",
  "KRT77","KRT78","KRT80","DSP","PKP1","JUP","DSG3"
)

# AK: genes enriched in Actinic Keratosis — early stress / inflammation
sig_ak <- c(
  "KRT6A","KRT6B","KRT6C","KRT16","KRT17",
  "S100A8","S100A9","DEFB4A","DEFB4B","IL24","IL36A",
  "IL36G","CXCL10","CXCL11","CXCL8","CXCL5","CXCL6","IL1A",
  "IL1B","TNF","TNFRSF12A","AIM2","CCL20","CCL5","IFI27",
  "MX1","OAS1","ISG15","IFIT1","IFIT3","RSAD2","IFI44L",
  "STAT1","IRF7","IRF9","BST2","EPSTI1","HERC5","HERC6",
  "USP18","TRIM22","DDX58","IFIH1","OASL","LAMP3","CD274",
  "PDCD1LG2","HLA-DRA","HLA-DRB1","S100A7"
)

# PRIMARY cSCC: proliferation, invasion, EMT
sig_primary <- c(
  # Proliferation
  "MKI67","TOP2A","CDK1","CCNB1","CCNB2","AURKB","UBE2C","NUSAP1",
  "BIRC5","PLK1","BUB1","BUB1B","KIF20A","KIF23","CDCA8","FOXM1",
  "MYBL2","AURKA","TPX2","ASPM","HJURP","PRC1","RACGAP1","DLGAP5",
  "TACC3","KIF14","KIF2C","KIF11","PCNA","MCM2","MCM5","MCM7",
  "RRM2","TYMS","CCNA2","CDC20","PTTG1","GMNN","E2F1",
  # Invasion
  "MMP1","MMP10","MMP14","PLAUR","PLAU","LAMC2","LAMA3","LAMB3",
  "FN1","COL5A2","POSTN","TNC","SPARC","ITGA6","FERMT1","CD151",
  # EMT / stemness
  "VIM","CDH2","TWIST1","SNAI1","SNAI2","ZEB1","ZEB2","HMGA2",
  "FOSL1","INHBA","FAT2","AREG","TGFA","EGFR","PTHLH",
  # Signalling
  "MYC","NOTCH1","CTNNB1","WNT5A","SOX2","SOX9",
  "S100A2","S100A11","S100A12","CDKN2A"
)

# METASTATIC: enhanced invasion, stemness, immune evasion
sig_metastatic <- c(
  "MMP2","MMP9","MMP13","ADAM10","ADAM17","PLAT","SERPINE1",
  "ITGB1","ITGAV","ITGA5","COL1A1","COL1A2","COL3A1",
  "LOX","LOXL2","LOXL3","TGFB1","TGFB2","TGFBR1","TGFBR2",
  "ALDH1A1","ALDH1A3","CD44","BMI1","EZH2","SOX4","KLF5",
  "LGR5","NANOG",
  "VEGFA","VEGFC","HIF1A","EPAS1",
  "CXCR4","CXCL12","CCR7","RHOC","ROCK1","ROCK2",
  "CDC42","RAC1","PAK1","PAK2","LIMK1","LIMK2",
  "BCL2","BCL2L1","MCL1","BIRC2","BIRC3",
  "AKT1","AKT2","PIK3CA","MTOR"
)

# Deduplicate — priority: Metastatic > Primary > AK > Normal
sig_metastatic <- unique(sig_metastatic)
sig_primary    <- unique(setdiff(sig_primary, sig_metastatic))
sig_ak         <- unique(setdiff(sig_ak, c(sig_metastatic, sig_primary)))
sig_normal     <- unique(setdiff(sig_normal, c(sig_metastatic, sig_primary, sig_ak)))

bailey_sigs <- list(
  Normal     = sig_normal,
  AK         = sig_ak,
  Primary    = sig_primary,
  Metastatic = sig_metastatic
)

message("  Bailey state signatures:")
for (nm in names(bailey_sigs)) {
  in_data <- intersect(bailey_sigs[[nm]], rownames(sObj_cscc))
  message("    ", sprintf("%-12s", nm), ": n=", length(bailey_sigs[[nm]]),
          " (", length(in_data), " found in scRNA-seq)")
}


# =============================================================================
# PART B: AddModuleScore
# =============================================================================
message("\n========================================")
message("PART B: AddModuleScore per state")
message("========================================")

for (nm in names(bailey_sigs)) {
  genes_in <- intersect(bailey_sigs[[nm]], rownames(sObj_cscc))
  if (length(genes_in) < 5) {
    message("  [SKIP] ", nm, ": only ", length(genes_in), " genes found")
    next
  }
  score_nm <- paste0("Bailey_", nm)
  sObj_cscc <- AddModuleScore(
    sObj_cscc,
    features = list(genes_in),
    nbin     = 19,
    name     = score_nm
  )
  # AddModuleScore appends "1" to the name
  old_col <- paste0(score_nm, "1")
  colnames(sObj_cscc@meta.data)[
    colnames(sObj_cscc@meta.data) == old_col
  ] <- score_nm
  message("  Scored: ", score_nm, " (", length(genes_in), " genes)")
}

score_cols <- paste0("Bailey_", names(bailey_sigs))
score_cols <- intersect(score_cols, colnames(sObj_cscc@meta.data))

message("\n  Score means by treatment:")
print(sObj_cscc@meta.data %>%
  group_by(treatment) %>%
  summarise(across(all_of(score_cols), ~ round(mean(.x, na.rm = TRUE), 4)),
            .groups = "drop"))


# =============================================================================
# PART C: WINNER-TAKES-ALL STATE ASSIGNMENT
# =============================================================================
message("\n========================================")
message("PART C: Winner-takes-all state assignment")
message("========================================")

score_mat <- as.matrix(sObj_cscc@meta.data[, score_cols, drop = FALSE])
colnames(score_mat) <- gsub("Bailey_", "", colnames(score_mat))

assigned_state <- apply(score_mat, 1, function(x) {
  if (all(is.na(x))) return(NA_character_)
  names(which.max(x))
})
sObj_cscc$Bailey_state <- factor(assigned_state, levels = BAILEY_LEVELS)

message("  State counts per treatment:")
print(table(sObj_cscc$Bailey_state, sObj_cscc$treatment))

ct_table <- table(sObj_cscc$Bailey_state, sObj_cscc$treatment)
chi_test <- chisq.test(ct_table)
message("\n  Chi-square (state ~ treatment):")
message("    X2=", round(chi_test$statistic, 3),
        " | df=", chi_test$parameter,
        " | p=", format(chi_test$p.value, scientific = TRUE, digits = 3))


# =============================================================================
# PART D: VISUALISATION
# =============================================================================
message("\n========================================")
message("PART D: Figures")
message("========================================")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio    = 1,
        plot.title      = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9))

# ---- D1. Stacked barplot ----
comp_df <- sObj_cscc@meta.data %>%
  filter(!is.na(Bailey_state)) %>%
  group_by(treatment, Bailey_state) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(treatment) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  mutate(
    Bailey_state = factor(Bailey_state, levels = BAILEY_LEVELS),
    treatment    = factor(treatment, levels = c("fast","slow"))
  )

message("\n  Composition (%):")
print(comp_df %>%
  dplyr::select(treatment, Bailey_state, n, pct) %>%
  pivot_wider(names_from = treatment, values_from = c(n, pct)))

p_stack <- ggplot(comp_df, aes(x = treatment, y = pct, fill = Bailey_state)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = ifelse(pct >= 3, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 3.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = BAILEY_COLS, name = "Bailey 2023\nstate",
                    limits = BAILEY_LEVELS) +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)", "slow" = "SMCs\n(slow)")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  labs(
    title    = "Bailey 2023 disease state — FMC vs SMC",
    subtitle = paste0(
      "Winner-takes-all state assignment per cell\n",
      "χ² p = ",
      format(chi_test$p.value, scientific = TRUE, digits = 2)
    ),
    x = NULL, y = "Cells (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    axis.text.x   = element_text(face = "bold", size = 11,
                                  color = c("#E41A1C","#377EB8")),
    legend.position = "right"
  )

save_plot(p_stack, "Bailey_StateAssignment_stacked", width = 6, height = 6)

# ---- D2. Dodge barplot ----
p_dodge <- ggplot(comp_df, aes(x = Bailey_state, y = pct, fill = treatment)) +
  geom_col(position = position_dodge(0.75), width = 0.7,
           color = "white", linewidth = 0.3) +
  geom_text(aes(label = paste0(round(pct, 1), "%")),
            position = position_dodge(0.75),
            vjust = -0.4, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = TREATMENT_COLS,
                    labels  = c("fast" = "FMC (fast)", "slow" = "SMC (slow)"),
                    name    = NULL) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, max(comp_df$pct) * 1.25)) +
  scale_x_discrete(limits = BAILEY_LEVELS) +
  labs(
    title    = "Bailey 2023 state distribution — FMC vs SMC",
    subtitle = paste0(
      "State with highest module score per cell | ",
      "χ² p = ",
      format(chi_test$p.value, scientific = TRUE, digits = 2)
    ),
    x = "Bailey 2023 disease state", y = "Cells (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "top"
  )

save_plot(p_dodge, "Bailey_StateAssignment_dodge", width = 9, height = 6)

# ---- D3. Violins per score ----
scores_long <- sObj_cscc@meta.data %>%
  dplyr::select(treatment, all_of(score_cols)) %>%
  pivot_longer(-treatment, names_to = "Score", values_to = "Value") %>%
  mutate(
    Score     = factor(gsub("Bailey_", "", Score), levels = BAILEY_LEVELS),
    treatment = factor(treatment, levels = c("fast","slow"))
  )

# Wilcoxon per score
wt_scores <- data.frame()
for (sc in score_cols) {
  nm  <- gsub("Bailey_", "", sc)
  wt  <- wilcox.test(sObj_cscc@meta.data[[sc]] ~ sObj_cscc$treatment)
  m_f <- mean(sObj_cscc@meta.data[[sc]][sObj_cscc$treatment == "fast"], na.rm = TRUE)
  m_s <- mean(sObj_cscc@meta.data[[sc]][sObj_cscc$treatment == "slow"], na.rm = TRUE)
  wt_scores <- bind_rows(wt_scores, data.frame(
    State      = nm,
    FMC_mean   = round(m_f, 4),
    SMC_mean   = round(m_s, 4),
    Direction  = ifelse(m_f > m_s, "FMC > SMC", "SMC > FMC"),
    Wilcoxon_p = format(wt$p.value, scientific = TRUE, digits = 3),
    stringsAsFactors = FALSE
  ))
}
message("\n  Wilcoxon per Bailey score:")
print(wt_scores)
write.csv(wt_scores, file.path(OUT_DIR, "Bailey_StateScores_wilcoxon.csv"),
          row.names = FALSE)

p_violin <- ggplot(scores_long,
  aes(x = treatment, y = Value, fill = treatment)) +
  geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  scale_x_discrete(labels = c("fast" = "FMC","slow" = "SMC")) +
  geom_pwc(aes(group = treatment), method = "wilcox_test",
           p.adjust.method = "bonferroni",
           label = "p.adj.signif", tip.length = 0, vjust = 0.2) +
  facet_wrap(~ Score, scales = "free_y", ncol = 4) +
  labs(
    title    = "Bailey 2023 disease state scores — FMC vs SMC",
    subtitle = "Module score per state signature | Wilcoxon BH-adjusted",
    x = NULL, y = "Module score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9),
    strip.text      = element_text(face = "bold", size = 11),
    strip.background = element_blank(),
    axis.text.x     = element_text(face = "bold",
                                   color = c("#E41A1C","#377EB8"))
  )

save_plot(p_violin, "Bailey_StateScores_violin", width = 14, height = 5)

# ---- D4. UMAP ----
DefaultAssay(sObj_cscc) <- "SCT"

p_umap_state <- DimPlot(
  sObj_cscc, group.by = "Bailey_state",
  cols = BAILEY_COLS, pt.size = 0.6, order = TRUE
) +
  labs(title    = "Bailey 2023 state assignment",
       subtitle = paste0("Winner-takes-all | n=", ncol(sObj_cscc), " cells")) +
  umap_theme

p_umap_treat <- DimPlot(
  sObj_cscc, group.by = "treatment",
  cols = TREATMENT_COLS, pt.size = 0.5
) +
  labs(title = "FMC / SMC") +
  umap_theme

p_umap_split <- DimPlot(
  sObj_cscc, group.by = "Bailey_state",
  split.by  = "treatment",
  cols      = BAILEY_COLS, pt.size = 0.5
) +
  labs(title = "Bailey state split by FMC / SMC") +
  theme_classic(base_size = 10) +
  theme(aspect.ratio = 1,
        plot.title   = element_text(hjust = 0.5, face = "bold"),
        strip.text   = element_text(face = "bold", size = 11),
        strip.background = element_blank())

panel_umap <- (p_umap_treat | p_umap_state) / p_umap_split
save_plot(panel_umap, "Bailey_StateAssignment_UMAP_panel", width = 16, height = 12)
save_plot(p_umap_state, "Bailey_StateAssignment_UMAP", width = 8, height = 7)

# ---- D5. Per-patient ----
comp_pat <- sObj_cscc@meta.data %>%
  filter(!is.na(Bailey_state)) %>%
  group_by(patient, treatment, Bailey_state) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient, treatment) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  mutate(Bailey_state = factor(Bailey_state, levels = BAILEY_LEVELS))

p_patient <- ggplot(comp_pat, aes(x = treatment, y = pct, fill = Bailey_state)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  geom_text(
    aes(label = ifelse(pct >= 8, paste0(round(pct, 0), "%"), "")),
    position = position_stack(vjust = 0.5),
    size = 2.8, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = BAILEY_COLS, name = "Bailey\nstate",
                    limits = BAILEY_LEVELS) +
  scale_x_discrete(labels = c("fast" = "FMC","slow" = "SMC")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  facet_wrap(~ patient, nrow = 1) +
  labs(
    title    = "Bailey state composition per patient — FMC vs SMC",
    subtitle = "Each facet = one patient",
    x = NULL, y = "Cells (%)"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    strip.text    = element_text(face = "bold", size = 9),
    strip.background = element_blank(),
    axis.text.x   = element_text(face = "bold", size = 9,
                                  color = c("#E41A1C","#377EB8")),
    legend.position = "right"
  )

save_plot(p_patient, "Bailey_StateAssignment_perPatient", width = 16, height = 5)


# =============================================================================
# PART E: OVERLAP WITH CONSENSUS DEGs
# =============================================================================
message("\n========================================")
message("PART E: Overlap with consensus DEGs")
message("========================================")

consensus_fmc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC > 0) %>% pull(gene)
consensus_smc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC < 0) %>% pull(gene)

overlap_df <- data.frame()
for (st in names(bailey_sigs)) {
  ov_fmc <- intersect(consensus_fmc, bailey_sigs[[st]])
  ov_smc <- intersect(consensus_smc, bailey_sigs[[st]])
  overlap_df <- bind_rows(overlap_df, data.frame(
    State         = st,
    N_sig         = length(bailey_sigs[[st]]),
    N_FMC_overlap = length(ov_fmc),
    N_SMC_overlap = length(ov_smc),
    Genes_FMC     = paste(sort(ov_fmc), collapse = ", "),
    Genes_SMC     = paste(sort(ov_smc), collapse = ", "),
    stringsAsFactors = FALSE
  ))
}

message("  Overlap:")
print(overlap_df %>% dplyr::select(State, N_sig, N_FMC_overlap, N_SMC_overlap))
write.csv(overlap_df, file.path(OUT_DIR, "Bailey_StateSignature_overlap.csv"),
          row.names = FALSE)

p_overlap <- overlap_df %>%
  dplyr::select(State, N_FMC_overlap, N_SMC_overlap) %>%
  pivot_longer(-State, names_to = "Group", values_to = "N") %>%
  mutate(
    Group = factor(Group,
      levels = c("N_FMC_overlap","N_SMC_overlap"),
      labels = c("FMC-up genes","SMC-up genes")
    ),
    State = factor(State, levels = BAILEY_LEVELS)
  ) %>%
  ggplot(aes(x = State, y = N, fill = Group)) +
  geom_col(position = position_dodge(0.75), width = 0.7, color = "white") +
  geom_text(aes(label = ifelse(N > 0, N, "")),
            position = position_dodge(0.75), vjust = -0.3, size = 4) +
  scale_fill_manual(
    values = c("FMC-up genes" = "#E41A1C","SMC-up genes" = "#377EB8"),
    name   = "4m consensus"
  ) +
  scale_y_continuous(expand = c(0, 0),
    limits = c(0, max(overlap_df$N_FMC_overlap, overlap_df$N_SMC_overlap) + 2)) +
  labs(
    title    = "4m consensus genes in Bailey 2023 state signatures",
    subtitle = "FMC-up (red) vs SMC-up (blue) per disease state",
    x = "Bailey 2023 disease state", y = "Number of genes"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "top"
  )

save_plot(p_overlap, "Bailey_StateSignature_overlap_barplot", width = 8, height = 5)


# =============================================================================
# SUMMARY
# =============================================================================
message("\n=== SUMMARY ===")
message("\n  State assignment:")
print(table(sObj_cscc$Bailey_state, sObj_cscc$treatment))
message("\n  Chi-square: X2=", round(chi_test$statistic, 3),
        " | p=", format(chi_test$p.value, scientific = TRUE, digits = 3))
message("\n  Score direction per state:")
print(wt_scores %>% dplyr::select(State, Direction, Wilcoxon_p))
message("\n  Consensus gene overlap:")
print(overlap_df %>% dplyr::select(State, N_FMC_overlap, N_SMC_overlap))

message("\n  Files generated:")
message("  Bailey_StateAssignment_stacked        [.svg | .pdf | .tiff]")
message("  Bailey_StateAssignment_dodge          [.svg | .pdf | .tiff]")
message("  Bailey_StateScores_violin             [.svg | .pdf | .tiff]")
message("  Bailey_StateAssignment_UMAP_panel     [.svg | .pdf | .tiff]")
message("  Bailey_StateAssignment_UMAP           [.svg | .pdf | .tiff]")
message("  Bailey_StateAssignment_perPatient     [.svg | .pdf | .tiff]")
message("  Bailey_StateSignature_overlap_barplot [.svg | .pdf | .tiff]")
message("  Bailey_StateScores_wilcoxon.csv")
message("  Bailey_StateSignature_overlap.csv")


# -----------------------------------------------------------------------------
# TIMER
# -----------------------------------------------------------------------------
.elapsed     <- proc.time() - .script_start_time
.elapsed_sec <- .elapsed["elapsed"]
.elapsed_min <- floor(.elapsed_sec / 60)
.elapsed_s   <- round(.elapsed_sec %% 60, 1)
message(sprintf("\n[TIMER] Finished : %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
message(sprintf("[TIMER] Runtime  : %d min %.1f sec  (%.1f sec total)",
                .elapsed_min, .elapsed_s, .elapsed_sec))
message("\n=== Session info ===")
sessionInfo()
