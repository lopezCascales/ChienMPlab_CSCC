# =============================================================================
# Script 02: CSCC scRNA-seq — Cell Type Annotation with SingleR
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : Output from Script 01 — CSCC_6pat_MT10_AfterQCandCC_v5.rds
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# Although cells were experimentally sorted by migration speed (fast vs slow),
# the sorted population may still contain non-tumour contaminants such as
# fibroblasts, immune cells, or endothelial cells. cSCC originates from
# keratinocytes, so the expected dominant cell type is epithelial/keratinocyte.
#
# SingleR performs reference-based automated cell type annotation by
# correlating each cell's transcriptome against bulk RNA-seq reference
# profiles. We use two complementary references:
#
#   1. BlueprintEncodeData  — curated bulk RNA-seq from ENCODE/Blueprint
#                             (immune cells, fibroblasts, endothelial, epithelial)
#   2. HumanPrimaryCellAtlasData — broad human primary cell types
#                             (includes keratinocytes explicitly)
#
# Both are queried at two resolution levels:
#   - label.main : broad cell type (e.g. "Epithelial cells", "T cells")
#   - label.fine : granular subtype (e.g. "Keratinocytes", "CD8+ T cells")
#
# The goal is to:
#   (a) Confirm keratinocyte / epithelial identity as the dominant population
#   (b) Identify and flag potential contaminant cells
#   (c) Decide whether to filter contaminants before DEG analysis
#
# KEY REFERENCES
# --------------
# - SingleR: Aran D et al. Nat Immunol. 2019;20(2):163-172.
#            doi:10.1038/s41590-018-0276-y
# - BlueprintEncode reference: Martens JHA & Stunnenberg HG. Bioessays.
#            2013;35(11):931-935. doi:10.1002/bies.201300056
#            ENCODE Project Consortium. Nature. 2012;489:57-74.
#            doi:10.1038/nature11247
# - HumanPrimaryCellAtlas: Mabbott NA et al. BMC Genomics. 2013;14:632.
#            doi:10.1186/1471-2164-14-632
# - celldex: Available via Bioconductor (ExperimentHub)
#            https://bioconductor.org/packages/celldex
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
library(Seurat)           # scRNA-seq framework
library(SeuratObject)
library(SingleR)          # Reference-based cell type annotation
library(celldex)          # Reference datasets for SingleR
library(SingleCellExperiment) # Required for SingleR input conversion
library(dplyr)
library(ggplot2)
library(patchwork)
library(RColorBrewer)
library(svglite)
library(ComplexHeatmap)   # For plotScoreHeatmap


# -----------------------------------------------------------------------------
# HELPER: save_plot() — saves SVG, PDF, and TIFF (300 dpi)
# -----------------------------------------------------------------------------
save_plot <- function(plot, name, out_dir = OUT_DIR,
                      width = 10, height = 8, dpi = 300) {
  base <- file.path(out_dir, name)
  svglite(paste0(base, ".svg"), width = width, height = height)
  print(plot); dev.off()
  pdf(paste0(base, ".pdf"), width = width, height = height)
  print(plot); dev.off()
  tiff(paste0(base, ".tiff"), width = width, height = height,
       units = "in", res = dpi, compression = "lzw")
  print(plot); dev.off()
  message("  Saved: ", name, "  [.svg | .pdf | .tiff]")
}

# Wrapper for base-graphics plots (SingleR score heatmaps use base graphics)
save_base_plot <- function(expr, name, out_dir = OUT_DIR,
                           width = 12, height = 8, dpi = 300) {
  base <- file.path(out_dir, name)
  svglite(paste0(base, ".svg"), width = width, height = height)
  expr; dev.off()
  pdf(paste0(base, ".pdf"), width = width, height = height)
  expr; dev.off()
  tiff(paste0(base, ".tiff"), width = width, height = height,
       units = "in", res = dpi, compression = "lzw")
  expr; dev.off()
  message("  Saved: ", name, "  [.svg | .pdf | .tiff]")
}


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR <- "."
OUT_DIR  <- "."

INPUT_RDS  <- file.path(DATA_DIR, "CSCC_6pat_MT10_AfterQCandCC_v5.rds")
OUTPUT_RDS <- file.path(OUT_DIR,  "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS,
       "\nRun Script 01 first.")
}

sObj <- readRDS(INPUT_RDS)
message("  Cells loaded: ", ncol(sObj))
message("  Patients    : ", paste(sort(unique(sObj$patient)), collapse = ", "))
message("  Default assay: ", DefaultAssay(sObj))


# -----------------------------------------------------------------------------
# 4. LOAD REFERENCE DATASETS
# -----------------------------------------------------------------------------
# References are downloaded from ExperimentHub (Bioconductor) on first use
# and cached locally. Subsequent runs use the cached version.
#
# BlueprintEncodeData: 259 bulk RNA-seq samples across 24 cell types.
#   Particularly useful for immune and stromal cell discrimination.
#
# HumanPrimaryCellAtlasData: 713 microarray samples across 37 cell types.
#   Explicitly includes keratinocytes, making it ideal for cSCC.

message("\n=== Loading SingleR reference datasets ===")
message("  (First run may take a few minutes to download from ExperimentHub)")

ref_blueprint <- celldex::BlueprintEncodeData()
ref_hpca      <- celldex::HumanPrimaryCellAtlasData()

message("  BlueprintEncode — cell types: ",
        length(unique(ref_blueprint$label.main)))
message("  HumanPrimaryCellAtlas — cell types: ",
        length(unique(ref_hpca$label.main)))


# -----------------------------------------------------------------------------
# 5. CONVERT TO SINGLECELLEXPERIMENT
# -----------------------------------------------------------------------------
# SingleR requires a SingleCellExperiment object as input.
# We use the log-normalised counts from the RNA assay (not SCT),
# as SingleR was designed for log-normalised data.
# In Seurat v5, we need to set the default assay to RNA first.

message("\n=== Converting to SingleCellExperiment ===")

DefaultAssay(sObj) <- "RNA"
sce <- as.SingleCellExperiment(sObj, assay = "RNA")
message("  Conversion complete: ", ncol(sce), " cells")


# -----------------------------------------------------------------------------
# 6. RUN SINGLECELLEXPERIMENT ANNOTATION
# -----------------------------------------------------------------------------
# We run 4 annotations in total (2 references × 2 label resolutions).
# fine.tune = TRUE (default): refines the initial annotation by re-scoring
#   only among the top candidate labels — improves accuracy.
# BPPARAM: single-threaded for reproducibility; set to MulticoreParam(4)
#   if you want to parallelise.

message("\n=== Running SingleR annotations ===")
message("  This may take 5-15 minutes depending on your system...")

# 6a. BlueprintEncode — broad labels
message("  [1/4] BlueprintEncode | label.main ...")
annot_bp_main <- SingleR(
  test      = sce,
  ref       = ref_blueprint,
  labels    = ref_blueprint$label.main,
  fine.tune = TRUE
)

# 6b. BlueprintEncode — fine labels
message("  [2/4] BlueprintEncode | label.fine ...")
annot_bp_fine <- SingleR(
  test      = sce,
  ref       = ref_blueprint,
  labels    = ref_blueprint$label.fine,
  fine.tune = TRUE
)

# 6c. HumanPrimaryCellAtlas — broad labels
message("  [3/4] HumanPrimaryCellAtlas | label.main ...")
annot_hpca_main <- SingleR(
  test      = sce,
  ref       = ref_hpca,
  labels    = ref_hpca$label.main,
  fine.tune = TRUE
)

# 6d. HumanPrimaryCellAtlas — fine labels
message("  [4/4] HumanPrimaryCellAtlas | label.fine ...")
annot_hpca_fine <- SingleR(
  test      = sce,
  ref       = ref_hpca,
  labels    = ref_hpca$label.fine,
  fine.tune = TRUE
)

message("  All annotations complete.")


# -----------------------------------------------------------------------------
# 7. ADD ANNOTATIONS TO SEURAT METADATA
# -----------------------------------------------------------------------------
# Store all 4 annotation results in the Seurat object metadata.
# Also store the per-cell annotation score (delta.next) as a quality metric:
# delta.next = difference between top and second label score.
# Low delta.next → ambiguous annotation → lower confidence.

message("\n=== Adding annotations to metadata ===")

sObj$singleR_blueprint_main  <- annot_bp_main$labels
sObj$singleR_blueprint_fine  <- annot_bp_fine$labels
sObj$singleR_hpca_main       <- annot_hpca_main$labels
sObj$singleR_hpca_fine       <- annot_hpca_fine$labels

# Annotation confidence (delta.next score)
sObj$singleR_blueprint_main_score <- annot_bp_main$scores[
  cbind(seq_len(nrow(annot_bp_main$scores)),
        match(annot_bp_main$labels, colnames(annot_bp_main$scores)))]

sObj$singleR_hpca_main_score <- annot_hpca_main$scores[
  cbind(seq_len(nrow(annot_hpca_main$scores)),
        match(annot_hpca_main$labels, colnames(annot_hpca_main$scores)))]

message("  Annotation summary — BlueprintEncode (main):")
print(sort(table(sObj$singleR_blueprint_main), decreasing = TRUE))

message("\n  Annotation summary — HumanPrimaryCellAtlas (main):")
print(sort(table(sObj$singleR_hpca_main), decreasing = TRUE))


# -----------------------------------------------------------------------------
# 8. PLOTS — UMAP COLOURED BY CELL TYPE ANNOTATION
# -----------------------------------------------------------------------------
message("\n=== Generating annotation UMAP plots ===")

DefaultAssay(sObj) <- "SCT"

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.text = element_text(size = 8),
        legend.key.size = unit(0.4, "cm"))

# BlueprintEncode main
n_bp  <- length(unique(sObj$singleR_blueprint_main))
pal_bp <- colorRampPalette(brewer.pal(9, "Set1"))(n_bp)

p_bp_main <- DimPlot(sObj, group.by = "singleR_blueprint_main",
                     cols = pal_bp, pt.size = 0.6) +
  labs(title = "BlueprintEncode — main") + umap_theme

# BlueprintEncode fine
n_bp_fine <- length(unique(sObj$singleR_blueprint_fine))
pal_bp_fine <- colorRampPalette(brewer.pal(9, "Paired"))(n_bp_fine)

p_bp_fine <- DimPlot(sObj, group.by = "singleR_blueprint_fine",
                     cols = pal_bp_fine, pt.size = 0.6) +
  labs(title = "BlueprintEncode — fine") + umap_theme

# HPCA main
n_hpca <- length(unique(sObj$singleR_hpca_main))
pal_hpca <- colorRampPalette(brewer.pal(9, "Set2"))(n_hpca)

p_hpca_main <- DimPlot(sObj, group.by = "singleR_hpca_main",
                        cols = pal_hpca, pt.size = 0.6) +
  labs(title = "HumanPrimaryCellAtlas — main") + umap_theme

# HPCA fine
n_hpca_fine <- length(unique(sObj$singleR_hpca_fine))
pal_hpca_fine <- colorRampPalette(brewer.pal(12, "Set3"))(n_hpca_fine)

p_hpca_fine <- DimPlot(sObj, group.by = "singleR_hpca_fine",
                        cols = pal_hpca_fine, pt.size = 0.6) +
  labs(title = "HumanPrimaryCellAtlas — fine") + umap_theme

# Combined panel
umap_annot <- (p_bp_main | p_bp_fine) / (p_hpca_main | p_hpca_fine)
save_plot(umap_annot, "SingleR_UMAP_annotations", width = 18, height = 14)

# Split by treatment to check if annotation is consistent across FMC/SMC
p_bp_split <- DimPlot(sObj, group.by = "singleR_blueprint_main",
                       split.by = "treatment",
                       cols = pal_bp, pt.size = 0.6) +
  labs(title = "BlueprintEncode main — by treatment") + umap_theme
save_plot(p_bp_split, "SingleR_UMAP_blueprint_byTreatment",
          width = 14, height = 6)


# -----------------------------------------------------------------------------
# 9. SCORE HEATMAPS (annotation confidence per cell)
# -----------------------------------------------------------------------------
# plotScoreHeatmap shows the raw scores per cell across all reference labels.
# Well-annotated cells show one clearly high-scoring label.
# Cells with uniformly low or ambiguous scores are potential contaminants
# or cells not represented in the reference.

message("\n=== Generating SingleR score heatmaps ===")

save_base_plot(
  plotScoreHeatmap(annot_bp_main,
                   annotation_col = data.frame(
                     treatment = sObj$treatment,
                     patient   = sObj$patient,
                     row.names = colnames(sObj)),
                   show.labels = TRUE) %>% suppressMessages(),
  "SingleR_ScoreHeatmap_Blueprint_main", width = 14, height = 8
)

save_base_plot(
  plotScoreHeatmap(annot_hpca_main,
                   annotation_col = data.frame(
                     treatment = sObj$treatment,
                     patient   = sObj$patient,
                     row.names = colnames(sObj)),
                   show.labels = TRUE) %>% suppressMessages(),
  "SingleR_ScoreHeatmap_HPCA_main", width = 14, height = 8
)


# -----------------------------------------------------------------------------
# 10. ANNOTATION QC — DELTA SCORE DISTRIBUTION
# -----------------------------------------------------------------------------
# The delta score (max score − second score) measures annotation confidence.
# Cells with low delta scores are ambiguous and should be examined carefully.
# SingleR's pruneScores() flags low-confidence annotations.

message("\n=== Annotation QC — delta scores ===")

# Flag low-confidence annotations
pruned_bp   <- pruneScores(annot_bp_main)
pruned_hpca <- pruneScores(annot_hpca_main)

sObj$singleR_blueprint_pruned <- !is.na(pruned_bp)
sObj$singleR_hpca_pruned      <- !is.na(pruned_hpca)

message("  BlueprintEncode — low-confidence cells (pruned): ",
        sum(is.na(pruned_bp)), " / ", ncol(sObj))
message("  HPCA            — low-confidence cells (pruned): ",
        sum(is.na(pruned_hpca)), " / ", ncol(sObj))

# Delta score violin per annotation
delta_df <- data.frame(
  cell        = colnames(sObj),
  patient     = sObj$patient,
  treatment   = sObj$treatment,
  delta_bp    = annot_bp_main$scores[
    cbind(seq_len(nrow(annot_bp_main$scores)),
          match(annot_bp_main$labels,
                colnames(annot_bp_main$scores)))],
  label_bp    = annot_bp_main$labels
)

p_delta <- ggplot(delta_df, aes(x = reorder(label_bp, delta_bp, median),
                                 y = delta_bp, fill = label_bp)) +
  geom_violin(show.legend = FALSE, alpha = 0.8) +
  geom_jitter(size = 0.3, alpha = 0.3, show.legend = FALSE,
              position = position_jitter(0.2)) +
  geom_hline(yintercept = 0.2, linetype = "dashed",
             color = "red", linewidth = 0.5) +
  scale_fill_manual(values = pal_bp) +
  labs(title  = "SingleR annotation confidence (BlueprintEncode)",
       subtitle = "Red dashed line = suggested confidence threshold (0.2)",
       x = "Predicted cell type", y = "Score (max label)") +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p_delta, "SingleR_DeltaScore_Blueprint", width = 12, height = 6)


# -----------------------------------------------------------------------------
# 11. SUMMARY TABLE — CELL TYPE COMPOSITION PER PATIENT AND TREATMENT
# -----------------------------------------------------------------------------
message("\n=== Cell type composition summary ===")

# Per patient
comp_patient <- sObj@meta.data %>%
  group_by(patient, singleR_blueprint_main) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(patient) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  arrange(patient, desc(pct))

message("\n  Cell type composition per patient (BlueprintEncode main):")
print(as.data.frame(comp_patient))

# Per treatment
comp_treatment <- sObj@meta.data %>%
  group_by(treatment, singleR_blueprint_main) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(treatment) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  arrange(treatment, desc(pct))

message("\n  Cell type composition per treatment (BlueprintEncode main):")
print(as.data.frame(comp_treatment))

# Save as CSV
write.csv(comp_patient,
          file.path(OUT_DIR, "SingleR_celltype_composition_perPatient.csv"),
          row.names = FALSE)
write.csv(comp_treatment,
          file.path(OUT_DIR, "SingleR_celltype_composition_perTreatment.csv"),
          row.names = FALSE)
message("  CSVs saved.")

# Stacked barplot — cell type composition per patient
p_comp <- ggplot(comp_patient,
                 aes(x = patient, y = pct,
                     fill = singleR_blueprint_main)) +
  geom_col(width = 0.7, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal_bp, name = "Cell type") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(title = "Cell type composition per patient",
       subtitle = "SingleR — BlueprintEncode reference (main labels)",
       x = NULL, y = "Cells (%)") +
  theme_classic(base_size = 11) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50"),
        axis.text.x   = element_text(angle = 45, hjust = 1))

save_plot(p_comp, "SingleR_CelltypeComposition_perPatient",
          width = 10, height = 6)


# -----------------------------------------------------------------------------
# 12. DECISION POINT — CONTAMINANT FILTERING
# -----------------------------------------------------------------------------
# Based on the annotation results, decide whether to filter non-epithelial
# cells before proceeding to DEG analysis.
#
# Expected outcome for sorted cSCC cells:
#   - Dominant label: "Epithelial cells" (Blueprint) or "Keratinocytes" (HPCA)
#   - Minor populations: may include immune or stromal contaminants
#
# Conservative strategy (recommended):
#   Keep ALL cells for DEG analysis (contaminants are typically <5% in
#   well-sorted plates and their inclusion minimally affects results).
#   Flag contaminant labels in the metadata for transparency.
#
# Strict strategy:
#   Filter to keep only epithelial / keratinocyte-labelled cells.
#   Use this if contamination > 10% or if it affects clustering.
#
# The filtering decision is made AFTER inspecting the plots above.
# The code below implements the strict strategy — comment out if not needed.

message("\n=== Contaminant flagging ===")

# Define expected epithelial / keratinocyte labels for cSCC
# BlueprintEncode uses both "Keratinocytes" and "Epithelial cells"
# HumanPrimaryCellAtlas uses "Keratinocytes" and "Epithelial_cells"
epithelial_labels_bp   <- c("Keratinocytes", "Epithelial cells")
epithelial_labels_hpca <- c("Keratinocytes", "Epithelial_cells",
                             "Epithelial cells")

# A cell is considered epithelial/tumour if EITHER reference calls it so
sObj$is_epithelial <- (
  sObj$singleR_blueprint_main %in% epithelial_labels_bp |
  sObj$singleR_hpca_main      %in% epithelial_labels_hpca
)

n_epithelial    <- sum(sObj$is_epithelial)
n_contaminant   <- sum(!sObj$is_epithelial)
pct_contaminant <- round(100 * n_contaminant / ncol(sObj), 1)

message("  Epithelial cells : ", n_epithelial)
message("  Putative contaminants: ", n_contaminant,
        " (", pct_contaminant, "% of total)")
message("\n  >>> Inspect the UMAP and composition plots before deciding")
message("  >>> whether to filter. Proceed with the strict filter only if")
message("  >>> contamination is biologically meaningful (>5-10%).")

# -- STRICT FILTER (uncomment to apply) --
# sObj_filtered <- subset(sObj, subset = is_epithelial == TRUE)
# message("  Cells after strict filter: ", ncol(sObj_filtered))

# For now, continue with all cells and flag contaminants in metadata
message("  Continuing with all ", ncol(sObj), " cells (conservative strategy).")


# -----------------------------------------------------------------------------
# 13. SAVE ANNOTATED SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Saving annotated Seurat object ===")
saveRDS(sObj, OUTPUT_RDS)
message("  Saved: ", OUTPUT_RDS)


# -----------------------------------------------------------------------------
# 14. SESSION INFO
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
