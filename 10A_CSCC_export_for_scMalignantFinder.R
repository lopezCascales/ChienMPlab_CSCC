# =============================================================================
# Script 10A: CSCC scRNA-seq — Export counts for scMalignantFinder
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02 output)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# scMalignantFinder is a pan-cancer pre-trained classifier that distinguishes
# malignant from non-malignant cells in scRNA-seq data, using a machine
# learning model trained across multiple tumour types including carcinomas.
#
# Reference:
#   scMalignantFinder: https://zenodo.org/records/17888140
#   Model download:
#     wget https://zenodo.org/records/17888140/files/model.joblib
#     wget https://zenodo.org/records/17888140/files/ordered_feature.tsv
#
# WHY USE scMalignantFinder HERE?
# --------------------------------
# Although our cells were sorted by migration speed (fast vs slow), the
# sorting was based on a functional assay, not malignancy status. Some cells
# may be non-malignant keratinocytes, fibroblasts or other contaminants that
# co-migrated with the malignant population.
#
# scMalignantFinder allows us to:
#   (a) Quantify what fraction of FMCs and SMCs are truly malignant
#   (b) Test whether malignancy probability differs between FMCs and SMCs
#   (c) Restrict downstream DEG analysis to confirmed malignant cells
#   (d) Compare malignancy status with SingleR cell type annotations
#
# PIPELINE
# --------
# Script 10A (this script, R):
#   Export raw counts + metadata → scMalignantFinder_input/
#
# Script 10B (Python):
#   Run scMalignantFinder → scMalignantFinder_results.csv
#
# Script 10C (R):
#   Import results, visualise, compare FMC vs SMC malignancy
#
# SETUP FOR SCRIPT 10B (Python, one-off)
# ---------------------------------------
# Using pixi (recommended, no conda needed):
#
#   curl -fsSL https://pixi.sh/install.sh | bash
#   # reopen terminal after install
#
#   cd <your working directory>
#   pixi init scmalignant
#   cd scmalignant
#   pixi add python=3.10
#   pixi add --pypi scMalignantFinder scanpy anndata pandas scipy
#
# Download pre-trained model (one-off):
#   mkdir -p pretrained_model
#   cd pretrained_model
#   wget https://zenodo.org/records/17888140/files/model.joblib
#   wget https://zenodo.org/records/17888140/files/ordered_feature.tsv
#   cd ..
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
library(Matrix)
library(dplyr)


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR  <- "."
OUT_DIR   <- "."

# Input: use SingleR-annotated object from Script 02
# (has both cell type labels and treatment metadata)
INPUT_RDS <- file.path(DATA_DIR,
                        "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")

# Output directory for scMalignantFinder input files
SMF_DIR   <- file.path(OUT_DIR, "scMalignantFinder_input")
dir.create(SMF_DIR, showWarnings = FALSE)


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 02 first.")
}

sObj <- readRDS(INPUT_RDS)
message("  Cells loaded       : ", ncol(sObj))
message("  Patients           : ",
        paste(sort(unique(sObj$patient)), collapse = ", "))
message("  Treatment groups   : ",
        paste(sort(unique(sObj$treatment)), collapse = ", "))
message("  SingleR annotation : ")
print(table(sObj$singleR_blueprint_main))


# -----------------------------------------------------------------------------
# 4. CELL SUBSET STRATEGY
# -----------------------------------------------------------------------------
# scMalignantFinder is trained on tumour microenvironment data and performs
# best when run on the full dataset (not pre-filtered to epithelial only),
# because it needs the broader transcriptional context to distinguish malignant
# from non-malignant cells.
#
# We export ALL cells here. scMalignantFinder will predict malignancy
# probability per cell. We then use the prediction labels in Script 10C
# to cross-reference with our SingleR annotations and treatment groups.

message("\n=== Exporting all cells (no pre-filtering) ===")
message("  Total cells to export: ", ncol(sObj))
message("  (scMalignantFinder performs best on the full dataset)")


# -----------------------------------------------------------------------------
# 5. EXPORT RAW COUNTS
# -----------------------------------------------------------------------------
# scMalignantFinder requires raw (unnormalised) count data.
# In Seurat v5, counts live in the "counts" layer of the RNA assay.

message("\n=== Exporting raw counts ===")

DefaultAssay(sObj) <- "RNA"
counts <- GetAssayData(sObj, assay = "RNA", layer = "counts")

message("  Matrix dimensions: ", nrow(counts), " genes x ", ncol(counts), " cells")

# Write in Matrix Market format (standard 10x-like format)
writeMM(counts, file.path(SMF_DIR, "matrix.mtx"))
message("  Written: matrix.mtx")

write.table(rownames(counts),
            file.path(SMF_DIR, "features.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
message("  Written: features.tsv  (", nrow(counts), " genes)")

write.table(colnames(counts),
            file.path(SMF_DIR, "barcodes.tsv"),
            quote = FALSE, row.names = FALSE, col.names = FALSE)
message("  Written: barcodes.tsv  (", ncol(counts), " cells)")


# -----------------------------------------------------------------------------
# 6. EXPORT METADATA
# -----------------------------------------------------------------------------
# Include all relevant metadata columns for downstream analysis in Script 10C:
#   - treatment    : fast (FMC) / slow (SMC)
#   - patient      : CSCC05, CSCC06, etc.
#   - batch        : plate number
#   - SingleR annotations (blueprint + hpca, main + fine)
#   - Cell cycle scores and phase
#   - is_epithelial flag (from Script 02)

message("\n=== Exporting metadata ===")

meta_cols <- c(
  "treatment", "patient", "batch", "sample",
  "nCount_RNA", "nFeature_RNA", "percentMT", "percentRIBO",
  "Phase", "S.Score", "G2M.Score", "CCDifference",
  "singleR_blueprint_main", "singleR_blueprint_fine",
  "singleR_hpca_main", "singleR_hpca_fine",
  "is_epithelial",
  "seurat_clusters"
)

# Keep only columns that exist in the object
meta_cols_avail <- intersect(meta_cols, colnames(sObj@meta.data))
meta_export     <- sObj@meta.data[, meta_cols_avail]

write.csv(meta_export, file.path(SMF_DIR, "metadata.csv"))
message("  Written: metadata.csv  (", nrow(meta_export), " cells x ",
        ncol(meta_export), " columns)")
message("  Columns exported: ", paste(meta_cols_avail, collapse = ", "))


# -----------------------------------------------------------------------------
# 7. EXPORT UMAP COORDINATES (for projection in Script 10C)
# -----------------------------------------------------------------------------
# Save UMAP coordinates so we can project scMalignantFinder results
# directly onto our existing UMAP in Script 10C

message("\n=== Exporting UMAP coordinates ===")

if ("umap" %in% names(sObj@reductions)) {
  umap_coords <- as.data.frame(Embeddings(sObj, reduction = "umap"))
  colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
  write.csv(umap_coords, file.path(SMF_DIR, "umap_coordinates.csv"))
  message("  Written: umap_coordinates.csv  (", nrow(umap_coords), " cells)")
} else {
  message("  [WARNING] No UMAP reduction found in object")
}


# -----------------------------------------------------------------------------
# 8. SUMMARY AND NEXT STEPS
# -----------------------------------------------------------------------------
message("\n=== Export complete ===")
message("\n  Files in ", SMF_DIR, "/:")
message("    matrix.mtx      — raw counts (", nrow(counts), " genes x ",
        ncol(counts), " cells)")
message("    features.tsv    — gene names")
message("    barcodes.tsv    — cell barcodes")
message("    metadata.csv    — cell metadata")
message("    umap_coordinates.csv — UMAP embeddings")

message("\n=== NEXT STEPS ===")
message("\n  1. Ensure model files are downloaded:")
message("     mkdir -p pretrained_model")
message("     cd pretrained_model")
message("     wget https://zenodo.org/records/17888140/files/model.joblib")
message("     wget https://zenodo.org/records/17888140/files/ordered_feature.tsv")
message("     cd ..")
message("\n  2. Run scMalignantFinder (Python):")
message("     pixi run python 10B_CSCC_run_scMalignantFinder.py")
message("\n  3. Import results and visualise (R):")
message("     source('10C_CSCC_scMalignantFinder_analysis.R')")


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
