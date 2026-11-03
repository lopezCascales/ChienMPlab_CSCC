# =============================================================================
# Script 12: CSCC scRNA-seq — Reference Mapping onto Ji et al. 2020
#            Project FMC/SMC cells onto published cSCC UMAP
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2026-10-03
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            GSE144236_cSCC_counts.txt.gz (Ji et al. Cell 2020)
#            OR: GEO_data/GSE144236/ directory from Script 09B
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# Ji et al. (Cell 2020) generated a comprehensive scRNA-seq atlas of cSCC
# from 10 patients using 10x Genomics, identifying major tumour keratinocyte
# subpopulations:
#   - TSK (tumour-specific keratinocytes) — invasive front, high EMT
#   - Cycling tumour keratinocytes — proliferative
#   - Differentiating tumour keratinocytes — cornification
#   - Basal tumour keratinocytes — stem-like
#
# Reference mapping (Seurat MapQuery) projects our FMC/SMC cells onto
# the Ji 2020 reference UMAP, allowing us to ask:
#   Q1. Where do FMCs and SMCs fall in the Ji 2020 tumour landscape?
#   Q2. Do FMCs preferentially map to TSK (invasive) subpopulations?
#   Q3. Do SMCs map to more basal/stem-like states?
#
# This contextualises our migration-speed biology within the known
# cSCC tumour keratinocyte hierarchy.
#
# METHODS
# -------
# We use Seurat's MapQuery() workflow (Hao et al. 2021):
#   1. Build Ji 2020 reference (normalise, PCA, UMAP)
#   2. Find transfer anchors between reference and query (our cells)
#   3. Transfer cell type labels and UMAP coordinates
#   4. Visualise FMC/SMC distribution on reference UMAP
#
# KEY REFERENCES
# --------------
# - Ji et al. Cell 2020: doi:10.1016/j.cell.2020.05.039
# - Seurat MapQuery: Hao Y et al. Cell. 2021;184(13):3573-3587.
#                   doi:10.1016/j.cell.2021.04.048
# - Seurat v5: Hao Y et al. Nat Methods. 2024;21:153-163.
#              doi:10.1038/s41592-023-01979-x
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
library(SeuratObject)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)
library(patchwork)
library(RColorBrewer)
library(svglite)
library(GEOquery)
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


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR    <- "."
OUT_DIR     <- "."
GEO_DIR     <- file.path(DATA_DIR, "GEO_data")

INPUT_RDS   <- file.path(DATA_DIR,
                          "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")

# Ji et al. 2020 count matrix — expected location
JI_COUNT_FILE <- file.path(GEO_DIR, "GSE144236",
                             "GSE144236_cSCC_counts.txt.gz")

# Reference RDS cache (saves time on re-runs)
JI_REF_RDS <- file.path(GEO_DIR, "Ji2020_reference_seurat.rds")

TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")


# -----------------------------------------------------------------------------
# 3. LOAD QUERY (OUR FMC/SMC DATA)
# -----------------------------------------------------------------------------
message("\n=== Loading query Seurat object (FMC/SMC) ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 02 first.")
}

sObj_query <- readRDS(INPUT_RDS)
message("  Query cells: ", ncol(sObj_query))
message("  FMC: ", sum(sObj_query$treatment == "fast"),
        " | SMC: ", sum(sObj_query$treatment == "slow"))


# -----------------------------------------------------------------------------
# 4. LOAD / BUILD JI 2020 REFERENCE
# -----------------------------------------------------------------------------
message("\n=== Loading Ji et al. 2020 reference ===")

if (file.exists(JI_REF_RDS)) {
  # Use cached reference to save time
  message("  Using cached reference: ", JI_REF_RDS)
  sObj_ref <- readRDS(JI_REF_RDS)
  message("  Reference cells: ", ncol(sObj_ref))

} else if (file.exists(JI_COUNT_FILE)) {
  # Build reference from raw counts
  message("  Building reference from: ", JI_COUNT_FILE)
  message("  (This will take 10-20 minutes — cached afterwards)")

  # Load count matrix
  message("  Loading count matrix...")
  counts_ji <- read.table(gzfile(JI_COUNT_FILE),
                           header = TRUE, row.names = 1,
                           sep    = "\t", check.names = FALSE)
  counts_ji <- as.matrix(counts_ji)
  message("  Raw matrix: ", nrow(counts_ji), " x ", ncol(counts_ji))

  # Create Seurat object
  sObj_ref <- CreateSeuratObject(
    counts       = counts_ji,
    project      = "Ji2020_cSCC",
    min.cells    = 3,
    min.features = 200
  )

  # Add tissue type from barcode naming convention
  # Ji et al. barcodes: P#_Tumor_BARCODE or P#_Normal_BARCODE
  sObj_ref$tissue  <- ifelse(
    grepl("Tumor|tumor|SCC", colnames(sObj_ref), ignore.case = TRUE),
    "Tumour", "Normal"
  )
  sObj_ref$patient_ji <- str_extract(colnames(sObj_ref), "^P[0-9]+")

  message("  Tissue distribution:")
  print(table(sObj_ref$tissue))

  # Add QC metrics
  sObj_ref[["percentMT"]] <- PercentageFeatureSet(sObj_ref,
                                                    pattern = "^MT[-\\.]")

  # Filter to tumour keratinocytes (main population of interest)
  # QC: standard 10x thresholds
  sObj_ref <- subset(sObj_ref,
    subset = nFeature_RNA > 200  &
             nFeature_RNA < 8000 &
             nCount_RNA   > 500  &
             percentMT    < 25
  )
  message("  Cells after QC: ", ncol(sObj_ref))

  # Normalise and find variable features
  sObj_ref <- NormalizeData(sObj_ref, verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 3000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    RunPCA(npcs = 50, verbose = FALSE) %>%
    FindNeighbors(dims = 1:30, verbose = FALSE) %>%
    FindClusters(resolution = 0.5, verbose = FALSE) %>%
    RunUMAP(dims = 1:30, verbose = FALSE,
            return.model = TRUE)   # return.model = TRUE required for MapQuery

  message("  Reference clusters: ",
          length(unique(sObj_ref$seurat_clusters)))

  # Annotate clusters with Ji 2020 cell type labels
  # Based on Ji et al. Figure 1 marker genes:
  #   TSK: INHBA, LAMC2, PTHLH, MMP10, FAT2
  #   Cycling: TOP2A, MKI67, CDK1, CCNB1
  #   Differentiating: KRT1, KRT10, LOR, FLG, IVL
  #   Basal: KRT5, KRT14, TP63, ITGA6, COL17A1
  #   Fibroblasts: COL1A1, COL1A2, LUM, DCN
  #   Immune: PTPRC, CD3D, CD68, MS4A1
  #   Endothelial: PECAM1, CDH5, VWF, CLDN5
  #   Melanocytes: MLANA, DCT, PMEL, TYRP1

  ji_markers <- list(
    TSK             = c("INHBA","LAMC2","PTHLH","MMP10","FAT2",
                         "S100A2","AREG","TGFBI"),
    Cycling_TK      = c("TOP2A","MKI67","CDK1","CCNB1","CCNB2",
                         "AURKB","UBE2C","NUSAP1"),
    Differentiating = c("KRT1","KRT10","LOR","FLG","IVL",
                         "SBSN","TGM1","CDSN"),
    Basal_TK        = c("KRT5","KRT14","TP63","ITGA6","COL17A1",
                         "ITGB4","S100A14"),
    Fibroblasts     = c("COL1A1","COL1A2","LUM","DCN","FAP","POSTN"),
    Immune          = c("PTPRC","CD3D","CD68","MS4A1","LYZ","NKG7"),
    Endothelial     = c("PECAM1","CDH5","VWF","CLDN5","TFF3"),
    Melanocytes     = c("MLANA","DCT","PMEL","TYRP1","MITF")
  )

  # Score each cluster for each cell type
  for (nm in names(ji_markers)) {
    genes_in <- intersect(ji_markers[[nm]], rownames(sObj_ref))
    if (length(genes_in) >= 3) {
      sObj_ref <- AddModuleScore(sObj_ref,
        features = list(genes_in), nbin = 19,
        name     = paste0("Score_", nm)
      )
    }
  }

  # Assign cell type to each cluster based on highest score
  score_cols <- paste0("Score_", names(ji_markers), "1")
  score_cols <- score_cols[score_cols %in% colnames(sObj_ref@meta.data)]

  cluster_celltype <- sObj_ref@meta.data %>%
    group_by(seurat_clusters) %>%
    summarise(across(all_of(score_cols), mean), .groups = "drop") %>%
    rowwise() %>%
    mutate(
      best_score    = max(c_across(all_of(score_cols))),
      best_celltype = names(ji_markers)[
        which.max(c_across(all_of(score_cols)))
      ]
    ) %>%
    dplyr::select(seurat_clusters, best_celltype)

  cluster_map <- setNames(
    cluster_celltype$best_celltype,
    cluster_celltype$seurat_clusters
  )
  sObj_ref$celltype_ji <- cluster_map[as.character(sObj_ref$seurat_clusters)]

  message("  Cell type distribution (Ji annotation):")
  print(table(sObj_ref$celltype_ji))

  # Cache reference
  saveRDS(sObj_ref, JI_REF_RDS)
  message("  Reference cached: ", JI_REF_RDS)

} else {
  message("\n  [WARNING] Ji et al. 2020 count matrix not found.")
  message("  Expected: ", JI_COUNT_FILE)
  message("\n  Download with:")
  message("  mkdir -p ", file.path(GEO_DIR, "GSE144236"))
  message("  wget 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/",
          "GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz' \\")
  message("       -O ", JI_COUNT_FILE)
  message("\n  Then re-run this script.")
  stop("Ji 2020 count matrix required for reference mapping.")
}


# -----------------------------------------------------------------------------
# 5. FIND TRANSFER ANCHORS
# -----------------------------------------------------------------------------
# FindTransferAnchors identifies shared cell states between reference
# and query using canonical correlation analysis (CCA).
# We use the top 3000 variable features from the reference.

message("\n=== Finding transfer anchors ===")
message("  Reference: Ji 2020 (", ncol(sObj_ref), " cells)")
message("  Query    : Our FMC/SMC (", ncol(sObj_query), " cells)")
message("  This may take 5-15 minutes...")

DefaultAssay(sObj_ref)   <- "RNA"
DefaultAssay(sObj_query) <- "RNA"

# Normalise query if not already (need RNA normalised)
sObj_query <- NormalizeData(sObj_query, verbose = FALSE)

anchors <- FindTransferAnchors(
  reference    = sObj_ref,
  query        = sObj_query,
  dims         = 1:30,
  reference.reduction = "pca",
  verbose      = FALSE
)

message("  Anchors found: ", nrow(anchors@anchors))


# -----------------------------------------------------------------------------
# 6. MAP QUERY ONTO REFERENCE UMAP
# -----------------------------------------------------------------------------
message("\n=== Mapping query onto reference UMAP ===")

# Transfer cell type labels from reference to query
sObj_query <- MapQuery(
  anchorset          = anchors,
  query              = sObj_query,
  reference          = sObj_ref,
  refdata            = list(
    celltype_ji = "celltype_ji",
    cluster_ji  = "seurat_clusters"
  ),
  reference.reduction = "pca",
  reduction.model    = "umap",
  verbose            = FALSE
)

message("  Mapping complete.")
message("  Transferred labels (predicted.celltype_ji):")
print(table(sObj_query$predicted.celltype_ji))

message("\n  Prediction scores summary:")
print(summary(sObj_query$predicted.celltype_ji.score))


# -----------------------------------------------------------------------------
# 7. PLOTS ON REFERENCE UMAP
# -----------------------------------------------------------------------------
message("\n=== Generating reference mapping plots ===")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio    = 1,
        plot.title      = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9))

# Colours for Ji cell types
n_ct        <- length(unique(sObj_ref$celltype_ji))
pal_celltype <- setNames(
  colorRampPalette(brewer.pal(9, "Set1"))(n_ct),
  sort(unique(sObj_ref$celltype_ji))
)

# 7A. Reference UMAP coloured by Ji cell type
p_ref_celltype <- DimPlot(
  sObj_ref,
  group.by  = "celltype_ji",
  cols      = pal_celltype,
  pt.size   = 0.4,
  reduction = "umap"
) +
  labs(title    = "Ji et al. 2020 — Reference UMAP",
       subtitle = paste0("n=", ncol(sObj_ref), " cells | cell type annotation")) +
  umap_theme

# 7B. Query cells projected onto reference UMAP, coloured by treatment
p_query_treatment <- DimPlot(
  sObj_query,
  group.by  = "treatment",
  cols      = TREATMENT_COLS,
  pt.size   = 0.6,
  reduction = "ref.umap"
) +
  labs(title    = "Our FMC/SMC cells — projected onto Ji 2020 UMAP",
       subtitle = "Red = FMC (fast) | Blue = SMC (slow)") +
  umap_theme

# 7C. Query cells coloured by predicted Ji cell type
p_query_celltype <- DimPlot(
  sObj_query,
  group.by  = "predicted.celltype_ji",
  cols      = pal_celltype,
  pt.size   = 0.6,
  reduction = "ref.umap"
) +
  labs(title    = "FMC/SMC — predicted Ji 2020 cell type",
       subtitle = "Label transferred from Ji 2020 reference") +
  umap_theme

# 7D. Query split by treatment
p_query_split <- DimPlot(
  sObj_query,
  group.by  = "treatment",
  split.by  = "treatment",
  cols      = TREATMENT_COLS,
  pt.size   = 0.5,
  reduction = "ref.umap"
) +
  labs(title = "FMC vs SMC on reference UMAP") +
  umap_theme

# 7E. Prediction score (confidence of mapping)
p_pred_score <- FeaturePlot(
  sObj_query,
  features  = "predicted.celltype_ji.score",
  reduction = "ref.umap",
  pt.size   = 0.5,
  order     = TRUE
) +
  scale_color_gradientn(
    colours = c("grey90","#FCAE91","#B22222"),
    name    = "Prediction\nscore"
  ) +
  labs(title    = "Label transfer confidence",
       subtitle = "Higher = more confident mapping") +
  umap_theme

# Combined panel
panel_ref <- (p_ref_celltype | p_query_celltype) /
             (p_query_treatment | p_pred_score)

save_plot(panel_ref, "RefMap_Ji2020_panel", width = 16, height = 14)
save_plot(p_ref_celltype,    "RefMap_Ji2020_reference_celltype",   width = 8, height = 7)
save_plot(p_query_treatment, "RefMap_Ji2020_query_byTreatment",    width = 8, height = 7)
save_plot(p_query_celltype,  "RefMap_Ji2020_query_predictedLabel", width = 8, height = 7)
save_plot(p_query_split,     "RefMap_Ji2020_query_split",          width = 12, height = 6)


# -----------------------------------------------------------------------------
# 8. QUANTIFY FMC vs SMC DISTRIBUTION ACROSS JI CELL TYPES
# -----------------------------------------------------------------------------
message("\n=== FMC vs SMC distribution across Ji cell types ===")

# Proportion of FMC and SMC in each predicted cell type
celltype_treatment <- sObj_query@meta.data %>%
  group_by(predicted.celltype_ji, treatment) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(treatment) %>%
  mutate(pct_of_treatment = round(100 * n / sum(n), 1)) %>%
  ungroup()

message("  Distribution:")
print(celltype_treatment %>%
        pivot_wider(names_from = treatment,
                    values_from = c(n, pct_of_treatment),
                    values_fill = 0))

write.csv(celltype_treatment,
          file.path(OUT_DIR, "RefMap_Ji2020_celltype_byTreatment.csv"),
          row.names = FALSE)

# Stacked barplot: Ji cell type composition of FMC vs SMC
p_comp_bar <- celltype_treatment %>%
  mutate(predicted.celltype_ji = fct_reorder(
    predicted.celltype_ji, pct_of_treatment, .fun = sum
  )) %>%
  ggplot(aes(x = treatment, y = pct_of_treatment,
             fill = predicted.celltype_ji)) +
  geom_col(width = 0.65, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = pal_celltype,
                    name   = "Ji 2020\ncell type") +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)",
                               "slow" = "SMCs\n(slow)")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  labs(
    title    = "Ji 2020 cell type composition — FMC vs SMC",
    subtitle = "% of each treatment group mapping to each Ji cell type",
    x = NULL, y = "Cells (%)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey50"),
    axis.text.x   = element_text(size = 11, face = "bold",
                                  color = c("#E41A1C","#377EB8")),
    legend.text   = element_text(size = 8)
  )

save_plot(p_comp_bar, "RefMap_Ji2020_composition_barplot", width = 7, height = 6)

# Chi-square test: is the cell type distribution different between FMC/SMC?
ct_mat <- celltype_treatment %>%
  dplyr::select(predicted.celltype_ji, treatment, n) %>%
  pivot_wider(names_from = treatment, values_from = n, values_fill = 0) %>%
  column_to_rownames("predicted.celltype_ji") %>%
  as.matrix()

if (all(dim(ct_mat) > 1) & sum(ct_mat) > 0) {
  chi_test <- chisq.test(ct_mat)
  message("\n  Chi-square test (cell type distribution FMC vs SMC):")
  message("  X² = ", round(chi_test$statistic, 2),
          " | df = ", chi_test$parameter,
          " | p = ", format(chi_test$p.value, scientific = TRUE, digits = 3))
}


# -----------------------------------------------------------------------------
# 9. FOCUS: TSK ENRICHMENT IN FMC vs SMC
# -----------------------------------------------------------------------------
# TSK (Tumour-Specific Keratinocytes) represent the most invasive
# subpopulation in Ji et al. 2020. We test whether FMCs are more likely
# to map to TSK than SMCs.

message("\n=== TSK enrichment test ===")

sObj_query$is_TSK <- sObj_query$predicted.celltype_ji == "TSK"

tsk_by_treatment <- sObj_query@meta.data %>%
  group_by(treatment) %>%
  summarise(
    n_total = n(),
    n_TSK   = sum(is_TSK, na.rm = TRUE),
    pct_TSK = round(100 * mean(is_TSK, na.rm = TRUE), 1),
    .groups = "drop"
  )
message("  TSK fraction per treatment:")
print(tsk_by_treatment)

# Fisher's exact test
tsk_mat <- matrix(
  c(sum(sObj_query$is_TSK & sObj_query$treatment == "fast"),
    sum(!sObj_query$is_TSK & sObj_query$treatment == "fast"),
    sum(sObj_query$is_TSK & sObj_query$treatment == "slow"),
    sum(!sObj_query$is_TSK & sObj_query$treatment == "slow")),
  nrow = 2
)
fish_tsk <- fisher.test(tsk_mat)
message("  Fisher's test TSK FMC vs SMC:")
message("  p = ", round(fish_tsk$p.value, 4),
        " | OR = ", round(fish_tsk$estimate, 3))


# -----------------------------------------------------------------------------
# 10. SAVE UPDATED QUERY OBJECT
# -----------------------------------------------------------------------------
message("\n=== Saving updated query object ===")
out_rds <- file.path(OUT_DIR,
                      "CSCC_6pat_MT10_Ji2020mapped_v5.rds")
saveRDS(sObj_query, out_rds)
message("  Saved: ", out_rds)


# -----------------------------------------------------------------------------
# 11. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("  Reference: Ji et al. 2020 | ", ncol(sObj_ref), " cells")
message("  Query    : Our FMC/SMC   | ", ncol(sObj_query), " cells")
message("  Anchors  : ", nrow(anchors@anchors))
message("\n  Predicted cell type distribution:")
print(table(sObj_query$predicted.celltype_ji,
            sObj_query$treatment))
message("\n  TSK fraction:")
print(tsk_by_treatment)
message("  Fisher TSK test: p = ", round(fish_tsk$p.value, 4))

message("\n  Files generated:")
message("  RefMap_Ji2020_panel                  [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_reference_celltype     [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_query_byTreatment      [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_query_predictedLabel   [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_query_split            [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_composition_barplot    [.svg | .pdf | .tiff]")
message("  RefMap_Ji2020_celltype_byTreatment.csv")
message("  CSCC_6pat_MT10_Ji2020mapped_v5.rds")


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
