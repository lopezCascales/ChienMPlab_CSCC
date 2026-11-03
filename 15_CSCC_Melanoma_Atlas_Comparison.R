# =============================================================================
# Script 15: cSCC vs Melanoma — Dual Atlas Projection + Programme Comparison
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2026-10-07
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            CSCC_6pat_MT10_DEG_v5.rds (Script 03)
#            GEO_data/Ji2020_KC_reference_seurat.rds (Script 12)
#            GEO_data/melanoma/GSE72056_melanoma_single_cell_revised_v2.txt.gz
# -----------------------------------------------------------------------------
#
# STRATEGY (revised)
# ------------------
# Instead of a combined cSCC+melanoma UMAP (which is dominated by the larger
# Ji2020 dataset and creates artefactual mixing), we use TWO SEPARATE
# projections + a direct transcriptional comparison:
#
#   PART A — cSCC projection (Script 12 revisited, KC-only reference)
#             Confirms FMC/SMC position within the cSCC keratinocyte hierarchy
#             (Basal_TK > Differentiating > TSK)
#
#   PART B — Melanoma projection
#             Project FMC/SMC onto the melanoma reference (GSE72056)
#             Does our cells map to MITF-high (differentiated) or
#             AXL-high (mesenchymal/invasive) melanoma states?
#
#   PART C — Transcriptional programme comparison
#             Score FMC/SMC cells with melanoma programmes (MITF, AXL,
#             proliferation) and compare to scores in melanoma cells
#             directly. No integration needed.
#
#   PART D — DEG overlap
#             Which of our consensus genes are shared with melanoma DEGs?
#             Direction concordance analysis.
#
# This two-UMAP strategy is used in Prakrithi et al. 2025 (skincanceratlas.com)
# and avoids batch-driven artefacts from size-imbalanced integration.
#
# REFERENCES
# ----------
# Ji et al. Cell 2020:          doi:10.1016/j.cell.2020.05.039
# Tirosh et al. Science 2016:   doi:10.1126/science.aad0501
# Prakrithi et al. 2025:        doi:10.1101/2025.07.25.666708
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
library(ggnewscale)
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
GEO_DIR   <- file.path(DATA_DIR, "GEO_data")
MELAN_DIR <- file.path(GEO_DIR, "melanoma")

INPUT_SEURAT <- file.path(DATA_DIR,
                           "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
INPUT_DEG    <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")

# Ji 2020 KC reference (built in Script 12)
JI_KC_RDS    <- file.path(GEO_DIR, "Ji2020_KC_reference_seurat.rds")

# Melanoma files
MELAN_72056  <- file.path(MELAN_DIR,
  "GSE72056_melanoma_single_cell_revised_v2.txt.gz")
MEL72_CACHE  <- file.path(GEO_DIR, "Melanoma_GSE72056_seurat.rds")
MEL72_REF_CACHE <- file.path(GEO_DIR, "Melanoma_GSE72056_reference.rds")

# Query cache files
CSCC_MAPPED  <- file.path(DATA_DIR,
                            "CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds")
MEL_MAPPED   <- file.path(DATA_DIR,
                            "CSCC_6pat_MT10_MelanomaGSE72056_mapped_v5.rds")

dir.create(MELAN_DIR, showWarnings = FALSE)

# Colour palettes
TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")

# cSCC KC cell type palette (from Script 12)
PAL_KC <- c(
  "Basal_TK"         = "#E41A1C",
  "TSK"              = "#7B2D8B",
  "Cycling_TK"       = "#FF69B4",
  "Differentiating"   = "#FF7F00",
  "Melanocytes"      = "#984EA3",
  "Fibroblasts"      = "#A6CEE3",
  "Unknown"          = "grey70"
)

# Melanoma cell type palette
PAL_MEL <- c(
  "Malignant_Mel" = "#8B4513",
  "T.cell"        = "#1F78B4",
  "B.cell"        = "#33A02C",
  "Macrophage"    = "#006400",
  "Endothelial"   = "#17BECF",
  "CAF"           = "#9467BD",
  "NK"            = "#00CED1",
  "Unknown"       = "grey70"
)


# -----------------------------------------------------------------------------
# 3. LOAD QUERY DATA AND DEG RESULTS
# -----------------------------------------------------------------------------
message("\n=== Loading FMC/SMC query data ===")

sObj_query <- readRDS(INPUT_SEURAT)
sObj_deg   <- readRDS(INPUT_DEG)
scores_combined <- sObj_deg@misc$scores_combined

# Consensus gene sets
consensus_4m  <- sObj_deg@misc$DEG_consensus
consensus_fmc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC > 0) %>% pull(gene)
consensus_smc <- scores_combined %>%
  filter(gene %in% consensus_4m, limma_logFC < 0) %>% pull(gene)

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

DefaultAssay(sObj_query) <- "RNA"
sObj_query <- NormalizeData(sObj_query, verbose = FALSE)
sObj_query <- JoinLayers(sObj_query)

message("  Query: ", ncol(sObj_query), " cells | FMC=",
        sum(sObj_query$treatment == "fast"),
        " | SMC=", sum(sObj_query$treatment == "slow"))


# =============================================================================
# PART A: cSCC PROJECTION (Ji 2020 KC reference — from Script 12)
# =============================================================================
message("\n========================================")
message("PART A: cSCC projection (Ji 2020 KC)")
message("========================================")

# Load already-mapped object from Script 12 if available
if (file.exists(CSCC_MAPPED)) {
  message("Loading cached cSCC-mapped query: ", CSCC_MAPPED)
  sObj_cscc_mapped <- readRDS(CSCC_MAPPED)
  message("  Cells: ", ncol(sObj_cscc_mapped))
  message("  Predicted cell types:")
  print(table(sObj_cscc_mapped$predicted.celltype_ji, sObj_cscc_mapped$treatment))

} else {
  message("Running cSCC MapQuery (replicating Script 12)...")

  if (!file.exists(JI_KC_RDS)) {
    stop("Ji2020 KC reference not found: ", JI_KC_RDS, "\nRun Script 12 first.")
  }

  sObj_ji_kc <- readRDS(JI_KC_RDS)
  message("  Ji2020 KC reference: ", ncol(sObj_ji_kc), " cells")

  DefaultAssay(sObj_ji_kc) <- "RNA"

  # Ensure UMAP model is available
  if (!"umap" %in% names(sObj_ji_kc@reductions) ||
      is.null(sObj_ji_kc@reductions$umap@misc$model)) {
    message("  Re-running UMAP with return.model = TRUE...")
    sObj_ji_kc <- NormalizeData(sObj_ji_kc, verbose = FALSE) %>%
      FindVariableFeatures(nfeatures = 3000, verbose = FALSE) %>%
      ScaleData(verbose = FALSE) %>%
      RunPCA(npcs = 50, verbose = FALSE) %>%
      RunUMAP(dims = 1:30, verbose = FALSE, return.model = TRUE)
  }

  common_g <- intersect(rownames(sObj_ji_kc), rownames(sObj_query))
  sObj_ji_kc_sub <- sObj_ji_kc[common_g, ]
  sObj_q_sub     <- sObj_query[common_g, ]

  anchors_kc <- FindTransferAnchors(
    reference            = sObj_ji_kc_sub,
    query                = sObj_q_sub,
    dims                 = 1:30,
    reference.reduction  = "pca",
    reduction            = "rpca",
    normalization.method = "LogNormalize",
    verbose              = FALSE
  )
  message("  KC anchors: ", nrow(anchors_kc@anchors))

  sObj_cscc_mapped <- MapQuery(
    anchorset           = anchors_kc,
    query               = sObj_q_sub,
    reference           = sObj_ji_kc_sub,
    refdata             = list(celltype_ji = "celltype_ji"),
    reference.reduction = "pca",
    reduction.model     = "umap",
    verbose             = FALSE
  )
  saveRDS(sObj_cscc_mapped, CSCC_MAPPED)
  message("  Saved: ", CSCC_MAPPED)
  print(table(sObj_cscc_mapped$predicted.celltype_ji,
              sObj_cscc_mapped$treatment))
}

# Load Ji KC reference for background
sObj_ji_kc_ref <- readRDS(JI_KC_RDS)

# Ji KC UMAP coordinates
ji_umap <- as.data.frame(Embeddings(sObj_ji_kc_ref, "umap")) %>%
  rownames_to_column("cell") %>%
  mutate(celltype = sObj_ji_kc_ref$celltype_ji)

# Query on Ji KC UMAP
cscc_proj <- as.data.frame(Embeddings(sObj_cscc_mapped, "ref.umap")) %>%
  rownames_to_column("cell") %>%
  mutate(treatment    = sObj_cscc_mapped$treatment,
         predicted_ct = sObj_cscc_mapped$predicted.celltype_ji,
         pred_score   = sObj_cscc_mapped$predicted.celltype_ji.score)

# Extend palette for any extra cell types
extra_kc <- setdiff(unique(c(ji_umap$celltype, cscc_proj$predicted_ct)),
                     names(PAL_KC))
extra_kc <- extra_kc[!is.na(extra_kc)]
if (length(extra_kc) > 0) {
  PAL_KC[extra_kc] <- colorRampPalette(c("#BCBD22","#E7BA52"))(length(extra_kc))
}

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title   = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9))

# A1. Ji KC reference UMAP
p_kc_ref <- ggplot() +
  geom_point(data = ji_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.3, alpha = 0.5) +
  scale_color_manual(values = PAL_KC, name = "Ji 2020\ncell type",
                     guide = guide_legend(
                       override.aes = list(size = 3, alpha = 1))) +
  labs(title    = "Ji et al. 2020 - Keratinocyte reference",
       subtitle = paste0("n=", nrow(ji_umap), " cells | KC-only")) +
  umap_theme

# A2. FMC/SMC on Ji KC UMAP — by treatment
p_kc_treatment <- ggplot() +
  geom_point(data = ji_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.25, alpha = 0.12) +
  scale_color_manual(values = PAL_KC, name = "Ji 2020 KC",
                     guide = guide_legend(
                       override.aes = list(size = 3, alpha = 0.6))) +
  new_scale_color() +
  geom_point(data = cscc_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape = 21, size = 2.0, color = "black",
             stroke = 0.4, alpha = 0.9) +
  scale_fill_manual(values = TREATMENT_COLS,
                    labels = c("fast" = "FMC (fast)", "slow" = "SMC (slow)"),
                    name   = "Our cells",
                    guide  = guide_legend(
                      override.aes = list(size = 4, shape = 21, stroke = 0.5))) +
  labs(title    = "FMC/SMC on Ji 2020 KC UMAP",
       subtitle = paste0("rpca | n=", nrow(cscc_proj))) +
  umap_theme

# A3. Split by treatment
p_kc_split <- ggplot() +
  geom_point(data = ji_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.2, alpha = 0.1) +
  scale_color_manual(values = PAL_KC, guide = "none") +
  geom_point(data = cscc_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape = 21, size = 1.8, color = "black", stroke = 0.4) +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  facet_wrap(~ treatment,
             labeller = labeller(treatment = c(
               "fast" = paste0("FMC  n=",
                                sum(cscc_proj$treatment == "fast")),
               "slow" = paste0("SMC  n=",
                                sum(cscc_proj$treatment == "slow"))
             ))) +
  labs(title = "FMC vs SMC on Ji 2020 KC UMAP",
       subtitle = "KC reference (coloured) | rpca") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title   = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
        strip.text   = element_text(face = "bold", size = 11),
        strip.background = element_blank())

# A4. Predicted cell type
p_kc_ct <- ggplot() +
  geom_point(data = ji_umap,
             aes(x = umap_1, y = umap_2),
             color = "grey85", size = 0.2, alpha = 0.25) +
  geom_point(data = cscc_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = predicted_ct),
             shape = 21, size = 2.0, color = "black", stroke = 0.4) +
  scale_fill_manual(values = PAL_KC, name = "Predicted\ncell type",
                    guide = guide_legend(
                      override.aes = list(size = 4, shape = 21))) +
  labs(title = "FMC/SMC - predicted Ji 2020 cell type",
       subtitle = "Label transfer from KC reference") +
  umap_theme

# Save Part A plots
save_plot(p_kc_ref,       "Atlas15A_Ji2020KC_reference",  width = 8, height = 7)
save_plot(p_kc_treatment, "Atlas15A_Ji2020KC_FMC_SMC",   width = 8, height = 7)
save_plot(p_kc_split,     "Atlas15A_Ji2020KC_split",      width = 13, height = 6)
save_plot(p_kc_ct,        "Atlas15A_Ji2020KC_celltype",   width = 8, height = 7)

panel_A <- (p_kc_ref | p_kc_treatment) / (p_kc_split)
save_plot(panel_A, "Atlas15A_Ji2020KC_panel", width = 16, height = 12)


# =============================================================================
# PART B: MELANOMA PROJECTION (GSE72056 — Tirosh 2016)
# =============================================================================
message("\n========================================")
message("PART B: Melanoma projection (GSE72056)")
message("========================================")

# B1. Load / build melanoma Seurat object
if (file.exists(MEL72_CACHE)) {
  message("Loading cached GSE72056 Seurat object...")
  sObj_mel72 <- readRDS(MEL72_CACHE)
} else if (file.exists(MELAN_72056) &&
           file.info(MELAN_72056)$size > 1e6) {

  message("Parsing GSE72056 count matrix...")
  raw <- read.table(gzfile(MELAN_72056), header = TRUE, sep = "\t",
                     check.names = FALSE, stringsAsFactors = FALSE)
  gene_names <- make.unique(as.character(raw[, 1]))
  rownames(raw) <- gene_names
  raw <- raw[, -1]

  meta_rows <- c("tumor",
                  "malignant(1=no,2=yes,0=unresolved)",
                  "non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)")

  meta_mel72 <- data.frame(
    cell         = colnames(raw),
    tumor        = as.character(unlist(raw["tumor", ])),
    malignant    = as.integer(unlist(
      raw["malignant(1=no,2=yes,0=unresolved)", ])),
    celltype_num = as.integer(unlist(
      raw["non-malignant cell type (1=T,2=B,3=Macro.4=Endo.,5=CAF;6=NK)", ])),
    stringsAsFactors = FALSE
  ) %>%
    mutate(celltype = case_when(
      malignant == 2    ~ "Malignant_Mel",
      celltype_num == 1 ~ "T.cell",
      celltype_num == 2 ~ "B.cell",
      celltype_num == 3 ~ "Macrophage",
      celltype_num == 4 ~ "Endothelial",
      celltype_num == 5 ~ "CAF",
      celltype_num == 6 ~ "NK",
      TRUE              ~ "Unknown"
    ))
  rownames(meta_mel72) <- meta_mel72$cell

  counts_mel72 <- as.matrix(raw[!rownames(raw) %in% meta_rows, ])
  storage.mode(counts_mel72) <- "numeric"

  sObj_mel72 <- CreateSeuratObject(
    counts = counts_mel72, meta.data = meta_mel72,
    project = "GSE72056", min.cells = 3, min.features = 200
  )
  saveRDS(sObj_mel72, MEL72_CACHE)
  message("  Cached: ", MEL72_CACHE)

} else {
  stop("GSE72056 not found: ", MELAN_72056,
       "\nDownload from: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72056")
}

message("  GSE72056: ", ncol(sObj_mel72), " cells")
print(table(sObj_mel72$celltype))

# B2. Build melanoma reference (MALIGNANT cells only — cleaner reference)
#     We project onto malignant melanoma cells to compare transcriptional states
if (file.exists(MEL72_REF_CACHE)) {
  message("Loading cached melanoma reference...")
  sObj_mel_ref <- readRDS(MEL72_REF_CACHE)
} else {
  message("Building malignant melanoma reference...")
  # Use ALL cells (malignant + microenvironment) for a complete reference
  sObj_mel_ref <- sObj_mel72
  DefaultAssay(sObj_mel_ref) <- "RNA"
  sObj_mel_ref <- NormalizeData(sObj_mel_ref, verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 3000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 50, verbose = FALSE) %>%
    FindNeighbors(dims = 1:20, verbose = FALSE) %>%
    FindClusters(resolution = 0.5, verbose = FALSE) %>%
    RunUMAP(dims = 1:20, verbose = FALSE, return.model = TRUE)

  saveRDS(sObj_mel_ref, MEL72_REF_CACHE)
  message("  Cached: ", MEL72_REF_CACHE)
}

# B3. MapQuery: project FMC/SMC onto melanoma reference
if (file.exists(MEL_MAPPED)) {
  message("Loading cached melanoma-mapped query...")
  sObj_mel_mapped <- readRDS(MEL_MAPPED)
  message("  Predicted labels:")
  print(table(sObj_mel_mapped$predicted.celltype_mel,
              sObj_mel_mapped$treatment))

} else {
  message("Running MapQuery onto melanoma reference...")

  common_g_mel <- intersect(rownames(sObj_mel_ref), rownames(sObj_query))
  message("  Common genes: ", length(common_g_mel))

  sObj_mel_ref_sub <- sObj_mel_ref[common_g_mel, ]
  sObj_q_mel       <- sObj_query[common_g_mel, ]

  # Re-run PCA on subset with return.model
  sObj_mel_ref_sub <- FindVariableFeatures(sObj_mel_ref_sub, nfeatures = 3000,
                                             verbose = FALSE)
  sObj_mel_ref_sub <- ScaleData(sObj_mel_ref_sub, verbose = FALSE)
  sObj_mel_ref_sub <- RunPCA(sObj_mel_ref_sub, npcs = 50, verbose = FALSE)
  sObj_mel_ref_sub <- RunUMAP(sObj_mel_ref_sub, dims = 1:20,
                                verbose = FALSE, return.model = TRUE)

  anchors_mel <- FindTransferAnchors(
    reference            = sObj_mel_ref_sub,
    query                = sObj_q_mel,
    dims                 = 1:20,
    reference.reduction  = "pca",
    reduction            = "rpca",
    normalization.method = "LogNormalize",
    verbose              = FALSE
  )
  message("  Melanoma anchors: ", nrow(anchors_mel@anchors))

  sObj_mel_mapped <- MapQuery(
    anchorset           = anchors_mel,
    query               = sObj_q_mel,
    reference           = sObj_mel_ref_sub,
    refdata             = list(celltype_mel = "celltype"),
    reference.reduction = "pca",
    reduction.model     = "umap",
    verbose             = FALSE
  )

  saveRDS(sObj_mel_mapped, MEL_MAPPED)
  message("  Saved: ", MEL_MAPPED)
  print(table(sObj_mel_mapped$predicted.celltype_mel,
              sObj_mel_mapped$treatment))
}

# B4. Melanoma projection plots
mel_umap <- as.data.frame(Embeddings(sObj_mel_ref, "umap")) %>%
  rownames_to_column("cell") %>%
  mutate(celltype = sObj_mel_ref$celltype,
         tumor    = sObj_mel_ref$tumor)

mel_proj <- as.data.frame(Embeddings(sObj_mel_mapped, "ref.umap")) %>%
  rownames_to_column("cell") %>%
  mutate(treatment    = sObj_mel_mapped$treatment,
         predicted_ct = sObj_mel_mapped$predicted.celltype_mel,
         pred_score   = sObj_mel_mapped$predicted.celltype_mel.score)

# Extra palette entries
extra_mel <- setdiff(unique(c(mel_umap$celltype, mel_proj$predicted_ct)),
                      names(PAL_MEL))
extra_mel <- extra_mel[!is.na(extra_mel)]
if (length(extra_mel) > 0) {
  PAL_MEL[extra_mel] <- colorRampPalette(c("grey60","grey40"))(length(extra_mel))
}

# B4a. Melanoma reference UMAP by cell type
p_mel_ref <- ggplot() +
  geom_point(data = mel_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.4, alpha = 0.6) +
  scale_color_manual(values = PAL_MEL, name = "Cell type",
                     guide = guide_legend(
                       override.aes = list(size = 3, alpha = 1))) +
  labs(title    = "GSE72056 - Melanoma reference (Tirosh 2016)",
       subtitle = paste0("n=", nrow(mel_umap), " cells | 19 patients")) +
  umap_theme

# B4b. FMC/SMC on melanoma UMAP — by treatment
p_mel_treatment <- ggplot() +
  geom_point(data = mel_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.25, alpha = 0.12) +
  scale_color_manual(values = PAL_MEL, name = "Melanoma\ncell type",
                     guide = guide_legend(
                       override.aes = list(size = 3, alpha = 0.6))) +
  new_scale_color() +
  geom_point(data = mel_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape = 21, size = 2.0, color = "black",
             stroke = 0.4, alpha = 0.9) +
  scale_fill_manual(values = TREATMENT_COLS,
                    labels = c("fast" = "FMC (fast)", "slow" = "SMC (slow)"),
                    name   = "Our cells",
                    guide  = guide_legend(
                      override.aes = list(size = 4, shape = 21, stroke = 0.5))) +
  labs(title    = "FMC/SMC on Melanoma UMAP (GSE72056)",
       subtitle = paste0("rpca | n=", nrow(mel_proj))) +
  umap_theme

# B4c. Split by treatment
p_mel_split <- ggplot() +
  geom_point(data = mel_umap,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.2, alpha = 0.1) +
  scale_color_manual(values = PAL_MEL, guide = "none") +
  geom_point(data = mel_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape = 21, size = 1.8, color = "black", stroke = 0.4) +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  facet_wrap(~ treatment,
             labeller = labeller(treatment = c(
               "fast" = paste0("FMC  n=",
                                sum(mel_proj$treatment == "fast")),
               "slow" = paste0("SMC  n=",
                                sum(mel_proj$treatment == "slow"))
             ))) +
  labs(title = "FMC vs SMC on Melanoma UMAP",
       subtitle = "Melanoma reference (coloured) | rpca") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title   = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
        strip.text   = element_text(face = "bold", size = 11),
        strip.background = element_blank())

# B4d. Predicted cell type on melanoma UMAP
p_mel_ct <- ggplot() +
  geom_point(data = mel_umap,
             aes(x = umap_1, y = umap_2),
             color = "grey85", size = 0.2, alpha = 0.25) +
  geom_point(data = mel_proj,
             aes(x = refUMAP_1, y = refUMAP_2, fill = predicted_ct),
             shape = 21, size = 2.0, color = "black", stroke = 0.4) +
  scale_fill_manual(values = PAL_MEL, name = "Predicted\ncell type",
                    guide = guide_legend(
                      override.aes = list(size = 4, shape = 21))) +
  labs(title = "FMC/SMC - predicted melanoma cell type",
       subtitle = "Label transfer from melanoma reference") +
  umap_theme

# Save Part B plots
save_plot(p_mel_ref,       "Atlas15B_Melanoma_reference",  width = 8, height = 7)
save_plot(p_mel_treatment, "Atlas15B_Melanoma_FMC_SMC",   width = 8, height = 7)
save_plot(p_mel_split,     "Atlas15B_Melanoma_split",      width = 13, height = 6)
save_plot(p_mel_ct,        "Atlas15B_Melanoma_celltype",   width = 8, height = 7)

panel_B <- (p_mel_ref | p_mel_treatment) / p_mel_split
save_plot(panel_B, "Atlas15B_Melanoma_panel", width = 16, height = 12)


# =============================================================================
# PART C: TRANSCRIPTIONAL PROGRAMME COMPARISON
# =============================================================================
message("\n========================================")
message("PART C: Transcriptional programme scores")
message("========================================")

# Melanoma transcriptional programmes (Tirosh 2016)
# MITF-high = differentiated melanoma (pigmentation, melanogenesis)
# AXL-high  = mesenchymal/invasive melanoma (EMT, drug resistance)
mitf_genes <- c(
  "MITF","MLANA","PMEL","TYRP1","DCT","SILV","EDNRB","SOX10",
  "PAX3","TFAP2A","KIT","MC1R","OCA2","TRPM1","GPR143","CDH19"
)
axl_genes <- c(
  "AXL","VEGFA","EGFR","FN1","VIM","SERPINE1","CDH2","ZEB1","ZEB2",
  "TWIST1","SNAI1","WNT5A","MMP2","MMP14","SPARC","TNC","POSTN",
  "LOXL2","COL5A2","PDGFRB","WNT5B","SFRP1"
)

programmes <- list(
  MITF_programme   = mitf_genes,
  AXL_programme    = axl_genes,
  FMC_4m_consensus = consensus_fmc,
  SMC_4m_consensus = consensus_smc
)

# Score our FMC/SMC cells
DefaultAssay(sObj_query) <- "RNA"
for (nm in names(programmes)) {
  genes_in <- intersect(programmes[[nm]], rownames(sObj_query))
  message("  Scoring ", nm, ": ", length(genes_in),
          " / ", length(programmes[[nm]]), " genes in query")
  if (length(genes_in) < 3) next
  sObj_query <- AddModuleScore(sObj_query, features = list(genes_in),
                                nbin = 19, name = nm)
  old_nm <- paste0(nm, "1")
  colnames(sObj_query@meta.data)[
    colnames(sObj_query@meta.data) == old_nm
  ] <- nm
}

# Score melanoma malignant cells (for comparison)
sObj_mel_mal <- subset(sObj_mel_ref, subset = celltype == "Malignant_Mel")
DefaultAssay(sObj_mel_mal) <- "RNA"
sObj_mel_mal <- NormalizeData(sObj_mel_mal, verbose = FALSE)

for (nm in names(programmes)) {
  genes_in <- intersect(programmes[[nm]], rownames(sObj_mel_mal))
  if (length(genes_in) < 3) next
  sObj_mel_mal <- AddModuleScore(sObj_mel_mal, features = list(genes_in),
                                  nbin = 19, name = nm)
  old_nm <- paste0(nm, "1")
  colnames(sObj_mel_mal@meta.data)[
    colnames(sObj_mel_mal@meta.data) == old_nm
  ] <- nm
}

# Build long dataframe for comparison
score_cols <- intersect(names(programmes),
                         colnames(sObj_query@meta.data))

# FMC cells
fmc_scores <- sObj_query@meta.data %>%
  filter(treatment == "fast") %>%
  dplyr::select(all_of(score_cols)) %>%
  mutate(group = "FMC (fast)")

# SMC cells
smc_scores <- sObj_query@meta.data %>%
  filter(treatment == "slow") %>%
  dplyr::select(all_of(score_cols)) %>%
  mutate(group = "SMC (slow)")

# Melanoma malignant cells
mel_score_cols <- intersect(score_cols, colnames(sObj_mel_mal@meta.data))
mel_scores <- sObj_mel_mal@meta.data %>%
  dplyr::select(all_of(mel_score_cols)) %>%
  mutate(group = "Melanoma (malignant)")
# Add missing columns as NA
for (col in setdiff(score_cols, mel_score_cols)) {
  mel_scores[[col]] <- NA_real_
}

# Combine
all_scores <- bind_rows(fmc_scores, smc_scores, mel_scores) %>%
  mutate(group = factor(group,
                         levels = c("FMC (fast)","SMC (slow)",
                                    "Melanoma (malignant)"))) %>%
  pivot_longer(all_of(score_cols),
               names_to = "Programme", values_to = "Score") %>%
  mutate(Programme = gsub("_", " ", Programme))

pal_group3 <- c(
  "FMC (fast)"           = "#E41A1C",
  "SMC (slow)"           = "#377EB8",
  "Melanoma (malignant)" = "#8B4513"
)

p_violin_comp <- ggplot(all_scores %>% filter(!is.na(Score)),
  aes(x = group, y = Score, fill = group)) +
  geom_violin(alpha = 0.8, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = pal_group3, guide = "none") +
  scale_x_discrete(labels = c(
    "FMC (fast)"           = "FMC",
    "SMC (slow)"           = "SMC",
    "Melanoma (malignant)" = "Melanoma"
  )) +
  geom_pwc(aes(group = group), method = "wilcox_test",
           p.adjust.method = "BH", label = "p.adj.signif",
           tip.length = 0, vjust = 0.2, size = 2.5) +
  facet_wrap(~ Programme, scales = "free_y", ncol = 2) +
  labs(
    title    = "Transcriptional programme scores: FMC vs SMC vs Melanoma",
    subtitle = paste0(
      "MITF: differentiated melanoma | AXL: invasive melanoma\n",
      "FMC/SMC consensus: our 4-method genes | Wilcoxon BH-adjusted"
    ),
    x = NULL, y = "Module score"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    strip.text    = element_text(face = "bold", size = 9),
    strip.background = element_blank(),
    axis.text.x   = element_text(face = "bold",
                                  color = c("#E41A1C","#377EB8","#8B4513"))
  )

save_plot(p_violin_comp, "Atlas15C_violin_FMC_SMC_Melanoma",
          width = 11, height = 9)


# =============================================================================
# PART D: DEG OVERLAP
# =============================================================================
message("\n========================================")
message("PART D: DEG overlap")
message("========================================")

# Tirosh 2016 melanoma programme genes (MITF vs AXL)
overlap_df <- data.frame()
for (cn in names(consensus_list)) {
  for (prog_nm in c("MITF_programme","AXL_programme")) {
    prog_genes <- programmes[[prog_nm]]
    ov <- intersect(consensus_list[[cn]], prog_genes)
    overlap_df <- bind_rows(overlap_df, data.frame(
      Consensus   = cn,
      Programme   = prog_nm,
      N_consensus = length(consensus_list[[cn]]),
      N_programme = length(prog_genes),
      N_overlap   = length(ov),
      Pct_consensus = round(100 * length(ov) / length(consensus_list[[cn]]), 1),
      Genes       = paste(sort(ov), collapse = ", "),
      stringsAsFactors = FALSE
    ))
  }
}

message("\n  DEG overlap with melanoma programmes:")
print(overlap_df %>% dplyr::select(-Genes))
write.csv(overlap_df,
          file.path(OUT_DIR, "Atlas15D_DEG_overlap_melanoma.csv"),
          row.names = FALSE)

# Overlap barplot
p_overlap <- overlap_df %>%
  mutate(
    Programme = gsub("_programme", "", gsub("_", " ", Programme)),
    Consensus = factor(Consensus, levels = names(consensus_list))
  ) %>%
  ggplot(aes(x = Programme, y = N_overlap, fill = Consensus)) +
  geom_col(position = position_dodge(0.75), width = 0.7,
           color = "white") +
  geom_text(aes(label = ifelse(N_overlap > 0, N_overlap, "")),
            position = position_dodge(0.75),
            vjust = -0.3, size = 4) +
  scale_fill_manual(
    values = c(
      "Consensus_4methods"      = "#B22222",
      "Consensus_LimmaLR"       = "#FF7F00",
      "Consensus_LimmaWilcoxon" = "#377EB8"
    ),
    labels = c(
      "Consensus_4methods"      = "4 methods (n=44)",
      "Consensus_LimmaLR"       = "limma+LR",
      "Consensus_LimmaWilcoxon" = "limma+Wilcoxon"
    ),
    name = "Our consensus"
  ) +
  scale_y_continuous(expand = c(0, 0),
                     limits = c(0, max(overlap_df$N_overlap) * 1.3)) +
  labs(
    title    = "cSCC consensus DEGs vs Melanoma programmes",
    subtitle = "MITF = differentiated | AXL = invasive/mesenchymal",
    x = NULL, y = "Number of overlapping genes"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "top"
  )

save_plot(p_overlap, "Atlas15D_overlap_barplot", width = 7, height = 5)


# =============================================================================
# SUMMARY
# =============================================================================
message("\n=== Summary ===")
message("\n  PART A — cSCC KC projection:")
print(table(sObj_cscc_mapped$predicted.celltype_ji, sObj_cscc_mapped$treatment))

message("\n  PART B — Melanoma projection:")
print(table(sObj_mel_mapped$predicted.celltype_mel, sObj_mel_mapped$treatment))

message("\n  PART D — DEG overlap:")
print(overlap_df %>% dplyr::select(Consensus, Programme, N_overlap, Genes))

message("\n  Files generated:")
message("  Atlas15A_Ji2020KC_reference         [.svg | .pdf | .tiff]")
message("  Atlas15A_Ji2020KC_FMC_SMC           [.svg | .pdf | .tiff]")
message("  Atlas15A_Ji2020KC_split             [.svg | .pdf | .tiff]")
message("  Atlas15A_Ji2020KC_celltype          [.svg | .pdf | .tiff]")
message("  Atlas15A_Ji2020KC_panel             [.svg | .pdf | .tiff]")
message("  Atlas15B_Melanoma_reference         [.svg | .pdf | .tiff]")
message("  Atlas15B_Melanoma_FMC_SMC           [.svg | .pdf | .tiff]")
message("  Atlas15B_Melanoma_split             [.svg | .pdf | .tiff]")
message("  Atlas15B_Melanoma_celltype          [.svg | .pdf | .tiff]")
message("  Atlas15B_Melanoma_panel             [.svg | .pdf | .tiff]")
message("  Atlas15C_violin_FMC_SMC_Melanoma    [.svg | .pdf | .tiff]")
message("  Atlas15D_overlap_barplot            [.svg | .pdf | .tiff]")
message("  Atlas15D_DEG_overlap_melanoma.csv")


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
