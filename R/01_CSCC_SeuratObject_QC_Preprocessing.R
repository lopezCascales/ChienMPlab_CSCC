# =============================================================================
# Script 01: CSCC scRNA-seq — Seurat Object Construction, QC & Preprocessing
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast-cycling (FMCs) vs Slow-cycling (SMCs) tumour cells
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Seurat   : 4.4.0  (required — do NOT use v5 without adapting the code)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# cSCC arises from keratinocytes and is one of the most prevalent human
# cancers, with rising incidence. Within the tumour, cells display
# heterogeneous proliferation kinetics. We operationally define:
#   - FMCs (Fast-cycling Melanoma/cSCC Cells): high-proliferation state
#   - SMCs (Slow-cycling Melanoma/cSCC Cells): low-proliferation / quiescent
# The goal of this analysis is to characterise transcriptional differences
# between these two populations across 6 cSCC patients using plate-based
# Smart-seq2-like scRNA-seq (SORTseq / CEL-Seq2 derived counts).
#
# COHORT (6 patients, 12 plates)
# --------------------------------
#   Plate 204 + 205  →  CSCC05  (batch X068 + X069)
#   Plate 206 + 207  →  CSCC06  (batch X070 + X071)
#   Plate 228 + 229  →  CSCC27  (batch X228 + X229)  ← NEW patient
#   Plate 232 + 233  →  CSCC15  (batch X232 + X233)
#   Plate 234 + 235  →  CSCC08  (batch X234 + X235)
#   Plate 238 + 239  →  CSCC10  (batch X238 + X239)
#
# PIPELINE OVERVIEW
# -----------------
#   1. Load count matrices (one CSV per plate)
#   2. Merge into a single count matrix
#   3. Add metadata (batch, patient, treatment)
#   4. Create Seurat object
#   5. Quality control (percentMT, percentRIBO, nFeature_RNA, nCount_RNA)
#   6. Cell cycle scoring (Macosko et al. 2015 gene sets)
#   7. Normalisation + scaling + cell cycle regression
#   8. Dimensionality reduction (PCA → UMAP) + clustering
#   9. Save output RDS
#
# KEY REFERENCES
# --------------
# - Seurat v5: Hao Y et al. Nat Methods. 2024;21:153-163.
#              doi:10.1038/s41592-023-01979-x
# - Seurat v4: Hao Y et al. Cell. 2021;184(13):3573-3587.
#              doi:10.1016/j.cell.2021.04.048
# - Cell cycle gene sets: Macosko EZ et al. Cell. 2015;161(5):1202-1214.
#              doi:10.1016/j.cell.2015.05.002
# - SCTransform: Hafemeister C & Satija R. Genome Biol. 2019;20:296.
#              doi:10.1186/s13059-019-1874-1
# =============================================================================


# -----------------------------------------------------------------------------
# 0. ENVIRONMENT CHECK
# -----------------------------------------------------------------------------
message("Seurat version : ", packageVersion("Seurat"))
message("SeuratObject   : ", packageVersion("SeuratObject"))
message("R version      : ", R.version$version.string)

# This script is written for Seurat v5 (>=5.0.0).
# Key v5 differences used here:
#   - GetAssayData() uses layer = "counts" / "data" instead of slot =
#   - JoinLayers() needed after merging objects in v5
#   - Default assay after SCTransform is "SCT"
if (packageVersion("Seurat") < "5.0.0") {
  stop("This script requires Seurat >= 5.0.0. Current: ",
       packageVersion("Seurat"))
}


# -----------------------------------------------------------------------------
# 1. LIBRARIES

# =============================================================================
# TIMER — start
# =============================================================================
.script_start_time <- proc.time()
message(sprintf("\n[TIMER] Script started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# -----------------------------------------------------------------------------
library(Seurat)       # scRNA-seq analysis framework (v5)
library(SeuratObject) # Seurat object infrastructure
library(Matrix)       # Sparse matrix support
library(dplyr)        # Data manipulation
library(stringr)      # String operations
library(ggplot2)      # Plotting
library(patchwork)    # Multi-panel plots
library(RColorBrewer) # Color palettes
library(readxl)       # Read Excel metadata file
library(svglite)      # Save plots as SVG


# -----------------------------------------------------------------------------
# HELPER FUNCTION: save_plot()
# -----------------------------------------------------------------------------
# Saves a ggplot object in three formats: SVG, PDF, and TIFF.
# All figures in this pipeline use this function for consistency.
#
# Arguments:
#   plot    : ggplot or patchwork object
#   name    : filename without extension (e.g. "QC_violins")
#   out_dir : output directory (default = OUT_DIR defined above)
#   width   : width in inches
#   height  : height in inches
#   dpi     : resolution for TIFF (300 dpi for publication quality)

save_plot <- function(plot, name, out_dir = OUT_DIR,
                      width = 10, height = 8, dpi = 300) {

  base <- file.path(out_dir, name)

  # SVG — scalable, ideal for editing in Illustrator / Inkscape
  svglite(paste0(base, ".svg"), width = width, height = height)
  print(plot)
  dev.off()

  # PDF — vector format, standard for publications
  pdf(paste0(base, ".pdf"), width = width, height = height)
  print(plot)
  dev.off()

  # TIFF — raster, 300 dpi, required by most journals
  tiff(paste0(base, ".tiff"), width = width, height = height,
       units = "in", res = dpi, compression = "lzw")
  print(plot)
  dev.off()

  message("  Saved: ", name, "  [.svg | .pdf | .tiff]")
}


# -----------------------------------------------------------------------------
# 2. USER-DEFINED PATHS — ADJUST THESE BEFORE RUNNING
# -----------------------------------------------------------------------------
# Directory containing the raw count CSV files
DATA_DIR <- "."   # e.g. "/run/user/1000/gvfs/.../CSCCsamples"

# Path to the Excel metadata file
METADATA_FILE <- "metadata_CSCCsamples.xlsx"

# Output directory for figures and RDS objects
OUT_DIR <- "."

# QC cutoffs (based on previous analysis of this dataset)
MT_CUTOFF       <- 10      # Maximum mitochondrial gene percentage
NFEATURE_MIN    <- 1500    # Minimum number of detected genes per cell
NFEATURE_MAX    <- 12000   # Maximum number of detected genes per cell
NCOUNT_MIN      <- 2500    # Minimum UMI counts per cell
NCOUNT_MAX      <- 150000  # Maximum UMI counts per cell


# -----------------------------------------------------------------------------
# 3. PLATE-TO-PATIENT MAPPING
# -----------------------------------------------------------------------------
# Each patient was sequenced across two plates (technical replicates / batches)
# Treatment (fast vs slow) is encoded in the cell barcodes as FMC / SMC

# Barcode format observed: CSCC05_204_Fast_1
# The plate number itself is used as batch identifier in the barcodes.
# batch column = plate number as it appears in the barcode (e.g. "204")
plate_map <- data.frame(
  plate   = c("204", "205", "206", "207", "228", "229",
              "232", "233", "234", "235", "238", "239"),
  batch   = c("204", "205", "206", "207", "228", "229",
              "232", "233", "234", "235", "238", "239"),
  patient = c("CSCC05", "CSCC05", "CSCC06", "CSCC06", "CSCC27", "CSCC27",
              "CSCC15", "CSCC15", "CSCC08", "CSCC08", "CSCC10", "CSCC10"),
  stringsAsFactors = FALSE
)

message("Plate-to-patient mapping:")
print(plate_map)


# -----------------------------------------------------------------------------
# 4. LOAD AND MERGE COUNT MATRICES
# -----------------------------------------------------------------------------
# Each CSV has genes as rows (GENEID column) and cells as columns.
# We load each plate individually, then merge by GENEID.

message("\n=== Loading count matrices ===")

count_list <- list()

for (i in seq_len(nrow(plate_map))) {

  plate   <- plate_map$plate[i]
  patient <- plate_map$patient[i]

  # Build expected filename — adjust pattern if filenames differ
  # Expected: FinalTranscriptCounts_204_CSCC05_RAW.csv
  fname <- file.path(DATA_DIR,
                     paste0("FinalTranscriptCounts_", plate, "_",
                            patient, "_RAW.csv"))

  # Handle lowercase 'raw' suffix (plates 238, 239)
  if (!file.exists(fname)) {
    fname <- file.path(DATA_DIR,
                       paste0("FinalTranscriptCounts_", plate, "_",
                              patient, "_raw.csv"))
  }

  if (!file.exists(fname)) {
    stop("Cannot find file: ", fname,
         "\nCheck DATA_DIR and filename format.")
  }

  message("  Loading: ", basename(fname))
  mat <- read.csv(fname, header = TRUE, check.names = FALSE)
  count_list[[plate]] <- mat
}

# Merge all plates by GENEID (outer join — keep all genes, fill NA with 0)
message("\n=== Merging plates ===")
alldata <- Reduce(function(x, y) merge(x, y, by = "GENEID",
                                        sort = FALSE, all = TRUE),
                  count_list)

message("  Combined matrix dimensions (genes x cells): ",
        nrow(alldata), " x ", ncol(alldata) - 1)

# Set gene names as rownames and remove GENEID column
rownames(alldata) <- make.names(alldata$GENEID, unique = TRUE)
alldata$GENEID    <- NULL

# Replace NA with 0 (empty wells / absent genes)
alldata[is.na(alldata)] <- 0

# Convert to numeric matrix → sparse matrix (memory efficient)
alldata_mat    <- as.matrix(alldata)
alldata_sparse <- Matrix::Matrix(alldata_mat, sparse = TRUE)

message("  Sparse matrix created: ", nrow(alldata_sparse),
        " genes x ", ncol(alldata_sparse), " cells")


# -----------------------------------------------------------------------------
# 5. REMOVE SPIKE-INS AND EMPTY WELLS
# -----------------------------------------------------------------------------
# ERCC spike-ins are synthetic RNA controls — not informative for biology
ercc_genes <- rownames(alldata_sparse)[grep("^ERCC\\.", rownames(alldata_sparse))]
message("\n  Removing ", length(ercc_genes), " ERCC spike-in genes")
alldata_sparse <- alldata_sparse[!rownames(alldata_sparse) %in% ercc_genes, ]

# Empty wells are labelled "empty" in column names
empty_cols <- grep("empty", colnames(alldata_sparse), ignore.case = TRUE)
message("  Removing ", length(empty_cols), " empty wells")
if (length(empty_cols) > 0) {
  alldata_sparse <- alldata_sparse[, -empty_cols]
}

message("  Final matrix: ", nrow(alldata_sparse),
        " genes x ", ncol(alldata_sparse), " cells")


# -----------------------------------------------------------------------------
# 6. CREATE SEURAT OBJECT (before QC)
# -----------------------------------------------------------------------------
# min.cells  = 3  : keep genes detected in at least 3 cells
# min.features = 20: keep cells with at least 20 detected genes
#   (very loose threshold — stringent QC is applied later)

message("\n=== Creating Seurat object ===")
sObj_bfQC <- CreateSeuratObject(
  counts      = alldata_sparse,
  min.cells   = 3,
  min.features = 20
)

message("  Cells in object before QC: ", ncol(sObj_bfQC))

# In Seurat v5, counts from a single matrix are split into layers by default.
# JoinLayers() merges them back into a single "counts" layer, which is
# required for downstream steps (PercentageFeatureSet, NormalizeData, etc.)
sObj_bfQC <- JoinLayers(sObj_bfQC)
message("  Layers joined (Seurat v5 requirement).")


# -----------------------------------------------------------------------------
# 7. ADD METADATA
# -----------------------------------------------------------------------------
# Metadata derived from cell barcodes:
#   - batch     : plate identifier (X068, X069, ...)
#   - patient   : patient ID (CSCC05, CSCC06, ...)
#   - treatment : "fast" (FMCs, positions 1–192 per plate) or
#                 "slow" (SMCs, positions 193–384 per plate)
#                 encoded explicitly in barcode: CSCC05_204_Fast_1

message("\n=== Adding metadata ===")

meta <- sObj_bfQC@meta.data

# Assign batch and patient from barcode
# Barcode format: CSCC05_204_Fast_1  →  patient_plate_treatment_position
# We match on "_<plate>_" to uniquely identify each plate
for (i in seq_len(nrow(plate_map))) {
  plate_pattern <- paste0("_", plate_map$plate[i], "_")
  idx <- str_detect(rownames(meta), fixed(plate_pattern))
  meta$batch[idx]   <- plate_map$batch[i]
  meta$patient[idx] <- plate_map$patient[i]
  meta$sample[idx]  <- plate_map$patient[i]
}

# Treatment: derived from cell barcode name
# Barcode format: CSCC05_204_Fast_1  or  CSCC05_204_Slow_193
# Positions 1-192 per plate = Fast (FMCs), positions 193-384 = Slow (SMCs)
# The word "Fast" or "Slow" is explicitly encoded in the barcode name.
meta$treatment <- NA_character_
meta$treatment[str_detect(rownames(meta), "_Fast_")] <- "fast"
meta$treatment[str_detect(rownames(meta), "_Slow_")] <- "slow"

# Warn about unassigned cells
n_unassigned <- sum(is.na(meta$treatment))
if (n_unassigned > 0) {
  warning(n_unassigned, " cells could not be assigned a treatment.\n",
          "  Check barcode naming — expected '_Fast_' or '_Slow_' in barcode.\n",
          "  First 5 unassigned barcodes:\n  ",
          paste(head(rownames(meta)[is.na(meta$treatment)], 5), collapse = "\n  "))
}

sObj_bfQC@meta.data <- meta

message("  Metadata summary:")
print(table(sObj_bfQC$patient, sObj_bfQC$treatment, useNA = "ifany"))


# -----------------------------------------------------------------------------
# 8. QUALITY CONTROL METRICS
# -----------------------------------------------------------------------------
# Mitochondrial genes reflect cell stress / dying cells.
# High %MT → likely low-quality or apoptotic cells.
# Ribosomal genes are informative but can dominate expression.
#
# Note: plate-based scRNA-seq (SORTseq) captures full-length mRNA so %MT
# patterns differ slightly from droplet-based (10x) methods.

message("\n=== Computing QC metrics ===")

# Mitochondrial genes (human: MT- prefix)
sObj_bfQC[["percentMT"]] <- PercentageFeatureSet(sObj_bfQC,
                                                   pattern = "^MT[-\\.]")

# Ribosomal genes (human: RPL / RPS)
sObj_bfQC[["percentRIBO"]] <- PercentageFeatureSet(sObj_bfQC,
                                                     pattern = "^RP[SL]")

message("  QC metrics computed.")
message("  Median %MT   : ", round(median(sObj_bfQC$percentMT),   2))
message("  Median %RIBO : ", round(median(sObj_bfQC$percentRIBO), 2))
message("  Median genes : ", round(median(sObj_bfQC$nFeature_RNA), 0))
message("  Median UMIs  : ", round(median(sObj_bfQC$nCount_RNA),   0))


# -----------------------------------------------------------------------------
# 9. QC PLOTS (before filtering)
# -----------------------------------------------------------------------------
message("\n=== Generating QC plots ===")

qc_meta <- sObj_bfQC@meta.data %>%
  dplyr::rename(
    number_UMIs  = nCount_RNA,
    number_Genes = nFeature_RNA
  ) %>%
  mutate(batch = as.factor(batch))

# Helper: violin + jitter per batch coloured by treatment
plot_qc_violin <- function(data, yvar, cutoffs = NULL, log_scale = TRUE) {
  p <- ggplot(data, aes_string(x = "batch", y = yvar, fill = "treatment")) +
    geom_violin(alpha = 0.8) +
    geom_jitter(shape = 16, alpha = 0.15,
                position = position_jitter(0.2), size = 0.5) +
    scale_fill_manual(values = c("fast" = "#E41A1C", "slow" = "#377EB8")) +
    theme_classic(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (log_scale) p <- p + scale_y_log10()
  if (!is.null(cutoffs)) {
    p <- p + geom_hline(yintercept = cutoffs,
                         linetype = "dashed", color = "red", linewidth = 0.5)
  }
  p
}

p_genes <- plot_qc_violin(qc_meta, "number_Genes",
                           cutoffs = c(NFEATURE_MIN, NFEATURE_MAX)) +
  labs(title = "Detected genes per cell", y = "nFeature_RNA (log10)")

p_umis  <- plot_qc_violin(qc_meta, "number_UMIs",
                           cutoffs = c(NCOUNT_MIN, NCOUNT_MAX)) +
  labs(title = "UMI counts per cell", y = "nCount_RNA (log10)")

p_mt    <- plot_qc_violin(qc_meta, "percentMT",
                           cutoffs = MT_CUTOFF, log_scale = FALSE) +
  labs(title = "Mitochondrial gene %", y = "% MT")

p_ribo  <- plot_qc_violin(qc_meta, "percentRIBO",
                           cutoffs = NULL, log_scale = FALSE) +
  labs(title = "Ribosomal gene %", y = "% RIBO")

qc_panel <- (p_genes | p_umis | p_mt | p_ribo) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

save_plot(qc_panel, "QC_beforeFiltering_violins", width = 16, height = 5)

# Scatter: nCount vs nFeature coloured by %MT (per patient)
scatter_list <- list()
for (pat in unique(qc_meta$patient)) {
  d <- filter(qc_meta, patient == pat)
  scatter_list[[pat]] <- ggplot(d, aes(x = number_UMIs, y = number_Genes,
                                        color = percentMT)) +
    geom_point(size = 0.5, alpha = 0.5) +
    geom_hline(yintercept = c(NFEATURE_MIN, NFEATURE_MAX),
               linetype = "dashed", color = "red") +
    scale_color_gradient(low = "grey80", high = "red", name = "%MT") +
    scale_x_log10() + scale_y_log10() +
    labs(title = pat, x = "nCount_RNA", y = "nFeature_RNA") +
    theme_classic(base_size = 9) + theme(aspect.ratio = 1)
}

save_plot(wrap_plots(scatter_list, ncol = 6),
          "QC_beforeFiltering_scatter", width = 14, height = 5)


# -----------------------------------------------------------------------------
# 10. CELL FILTERING
# -----------------------------------------------------------------------------
# Cutoffs (consistent with previous 5-patient analysis):
#   nFeature_RNA : 1500 – 12000   (removes empty droplets and doublets)
#   nCount_RNA   : 2500 – 150000
#   percentMT    : < 10%          (removes dead / apoptotic cells)
#
# Note: upper bounds on nFeature and nCount help remove likely doublets
# (two cells captured together show abnormally high gene/UMI counts).

message("\n=== Filtering cells ===")
message("  Before: ", ncol(sObj_bfQC), " cells")

sObj_afQC <- subset(
  sObj_bfQC,
  subset =
    nFeature_RNA > NFEATURE_MIN &
    nFeature_RNA < NFEATURE_MAX &
    nCount_RNA   > NCOUNT_MIN   &
    nCount_RNA   < NCOUNT_MAX   &
    percentMT    < MT_CUTOFF
)

message("  After : ", ncol(sObj_afQC), " cells")
message("  Removed: ", ncol(sObj_bfQC) - ncol(sObj_afQC), " cells")

message("\n  Cells per patient after QC:")
print(table(sObj_afQC$patient, sObj_afQC$treatment))

# Save before-QC object (useful for reporting cell numbers)
saveRDS(sObj_bfQC, file.path(OUT_DIR, "CSCC_6pat_BeforeQC.rds"))
message("  Saved: CSCC_6pat_BeforeQC.rds")


# -----------------------------------------------------------------------------
# 11. CELL CYCLE SCORING (Macosko et al. 2015)
# -----------------------------------------------------------------------------
# We use the extended Macosko gene sets (5 phases: G1.S, S, G2.M, M, M.G1)
# collapsed into S and G2M for Seurat's CellCycleScoring().
#
# The cc_genes_macosko.csv file must be in DATA_DIR.
# Format: two columns — "phase" and "gene"
#
# Reference:
#   Macosko EZ et al. Cell. 2015;161(5):1202-1214.
#   doi:10.1016/j.cell.2015.05.002

message("\n=== Cell cycle scoring ===")

# File format: wide table, one column per phase (IG1.S, S, G2.M, M, M.G1)
# Each column contains gene names; columns may have different lengths
# padded with NA (read.table fills short columns with NA automatically).
#
# Example:
#   IG1.S      S     G2.M     M    M.G1
#   ACD     ABCC5   ANLN   AHI1  AGFG1
#   ...

cc_file <- file.path(DATA_DIR, "Macoscko_CellCycleGenes.txt")
if (!file.exists(cc_file)) {
  stop("Cell cycle gene file not found: ", cc_file)
}

cc_tbl <- read.table(cc_file, header = TRUE, stringsAsFactors = FALSE,
                     fill = TRUE, na.strings = c("", "NA"))

# Extract each phase, dropping NAs
s_genes   <- unique(na.omit(cc_tbl$S))
g2m_genes <- unique(c(na.omit(cc_tbl$G2.M), na.omit(cc_tbl$M)))

message("  S-phase genes loaded   : ", length(s_genes))
message("  G2M-phase genes loaded : ", length(g2m_genes))

# Normalise first (required for CellCycleScoring)
# In Seurat v5, NormalizeData operates on the "counts" layer and stores
# result in the "data" layer of the RNA assay — same behaviour as v4.
sObj_afQC <- NormalizeData(sObj_afQC, verbose = FALSE)

# Score cells for cell cycle phase
sObj_afQC <- CellCycleScoring(
  sObj_afQC,
  s.features   = s_genes,
  g2m.features = g2m_genes,
  set.ident    = FALSE
)

# CCDifference: continuous variable for regression
# Using the difference (S.Score - G2M.Score) instead of regressing both
# scores separately preserves the distinction between cycling and
# non-cycling cells while removing phase-specific effects.
# See: Seurat vignette — cell cycle regression.
sObj_afQC$CCDifference <- sObj_afQC$S.Score - sObj_afQC$G2M.Score

message("  Cell cycle phase distribution:")
print(table(sObj_afQC$Phase, sObj_afQC$patient))


# -----------------------------------------------------------------------------
# 12. NORMALISATION, SCALING AND CELL CYCLE REGRESSION
# -----------------------------------------------------------------------------
# We use SCTransform (Hafemeister & Satija 2019) for variance stabilisation,
# regressing out the CCDifference to remove cell cycle confounding while
# retaining the proliferating vs quiescent biology.
#
# SCTransform reference:
#   Hafemeister C & Satija R. Genome Biol. 2019;20:296.
#   doi:10.1186/s13059-019-1874-1

message("\n=== SCTransform normalisation + cell cycle regression ===")

# In Seurat v5, SCTransform stores results in the "SCT" assay.
# return.only.var.genes = FALSE ensures all genes are retained in the
# scale.data slot, which is needed for the cell cycle PCA check below.
sObj_afCC <- SCTransform(
  sObj_afQC,
  vars.to.regress        = "CCDifference",
  return.only.var.genes  = FALSE,
  verbose                = TRUE
)

message("  SCTransform complete.")
message("  Default assay: ", DefaultAssay(sObj_afCC))  # should be "SCT"


# -----------------------------------------------------------------------------
# 13. PCA — VERIFY CELL CYCLE CORRECTION
# -----------------------------------------------------------------------------
# Run PCA on cell cycle genes only to visualise the effect of regression.
# After correction, cells should NOT separate by phase along PC1/PC2.

message("\n=== Verifying cell cycle correction via PCA ===")

# Genes from the cc sets that are present in the SCT assay
s_in_data   <- intersect(s_genes,   rownames(sObj_afCC))
g2m_in_data <- intersect(g2m_genes, rownames(sObj_afCC))
cc_in_data  <- unique(c(s_in_data, g2m_in_data))

message("  CC genes present in data: ", length(cc_in_data),
        " / ", length(unique(c(s_genes, g2m_genes))))

pca_cc <- RunPCA(sObj_afCC,
                 features = cc_in_data,
                 npcs     = 10,
                 verbose  = FALSE)

p_cc <- DimPlot(pca_cc, group.by = "Phase", reduction = "pca") +
  scale_color_manual(values = c("G1" = "#AEC6E8",
                                 "S"  = "#FDBE85",
                                 "G2M"= "#A1D99B")) +
  labs(title = "PCA on CC genes — after regression",
       subtitle = "Cells should NOT cluster by phase") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio = 1)

save_plot(p_cc, "QC_CellCycleCorrection_PCA", width = 6, height = 6)


# -----------------------------------------------------------------------------
# 14. DIMENSIONALITY REDUCTION AND CLUSTERING
# -----------------------------------------------------------------------------
# PCA → FindNeighbors (kNN graph) → FindClusters (Leiden/Louvain) → UMAP
#
# dims = 1:30 for PCA: chosen based on previous analysis of this dataset.
# resolution = 0.7: produces biologically interpretable clusters.
# These parameters may need tuning after visual inspection of the UMAP.

message("\n=== Dimensionality reduction and clustering ===")

sObj_afCC <- RunPCA(sObj_afCC, verbose = FALSE) %>%
  FindNeighbors(dims = 1:30, verbose = FALSE) %>%
  FindClusters(resolution = 0.7, verbose = FALSE) %>%
  RunUMAP(dims = 1:30, verbose = FALSE)

message("  Clustering complete.")
message("  Number of clusters: ",
        length(unique(sObj_afCC$seurat_clusters)))


# -----------------------------------------------------------------------------
# 15. UMAP VISUALISATIONS
# -----------------------------------------------------------------------------
message("\n=== Generating UMAP plots ===")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title = element_text(hjust = 0.5, face = "bold"))

# Color palettes
n_pat  <- length(unique(sObj_afCC$patient))
n_clus <- length(unique(sObj_afCC$seurat_clusters))

pal_patient   <- setNames(brewer.pal(max(n_pat,  3), "Dark2")[1:n_pat],
                           sort(unique(sObj_afCC$patient)))
pal_treatment <- c("fast" = "#E41A1C", "slow" = "#377EB8")
pal_phase     <- c("G1" = "#AEC6E8", "S" = "#FDBE85", "G2M" = "#A1D99B")
pal_clusters  <- colorRampPalette(brewer.pal(9, "Set1"))(n_clus)

p1 <- DimPlot(sObj_afCC, group.by = "treatment",
              cols = pal_treatment, pt.size = 0.8) +
  labs(title = "Treatment (FMC vs SMC)") + umap_theme

p2 <- DimPlot(sObj_afCC, group.by = "patient",
              cols = pal_patient, pt.size = 0.8) +
  labs(title = "Patient") + umap_theme

p3 <- DimPlot(sObj_afCC, group.by = "seurat_clusters",
              cols = pal_clusters, label = TRUE, pt.size = 0.8) +
  labs(title = "Seurat clusters (res = 0.7)") + umap_theme

p4 <- DimPlot(sObj_afCC, group.by = "Phase",
              cols = pal_phase, pt.size = 0.8) +
  labs(title = "Cell cycle phase") + umap_theme

p5 <- DimPlot(sObj_afCC, group.by = "batch", pt.size = 0.8) +
  labs(title = "Batch (plate)") + umap_theme

umap_panel <- (p1 | p2 | p3) / (p4 | p5 | plot_spacer()) +
  plot_layout(guides = "collect")

save_plot(umap_panel, "UMAP_6patients_overview", width = 18, height = 12)


# -----------------------------------------------------------------------------
# 16. SAVE FINAL OBJECT
# -----------------------------------------------------------------------------
out_rds <- file.path(OUT_DIR, "CSCC_6pat_MT10_AfterQCandCC_v5.rds")
saveRDS(sObj_afCC, out_rds)
message("\n=== Saved final Seurat object: ", out_rds, " ===")

message("\n=== Summary ===")
message("  Total cells after QC + CC correction: ", ncol(sObj_afCC))
message("  Patients: ", paste(sort(unique(sObj_afCC$patient)), collapse = ", "))
message("  Clusters: ", length(unique(sObj_afCC$seurat_clusters)))
print(table(sObj_afCC$patient, sObj_afCC$treatment))


# -----------------------------------------------------------------------------
# 17. SESSION INFO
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
