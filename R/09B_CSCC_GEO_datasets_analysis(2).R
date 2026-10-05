# =============================================================================
# Script 09B: CSCC scRNA-seq — Validation in Public GEO Datasets
#             GSE144236 (Ji 2020 scRNA-seq) | GSE7553 | GSE42677 | GSE45164
#             GSE2503 | GSE117247 (bulk microarray)
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : Output from Script 03 — CSCC_6pat_MT10_DEG_v5.rds
#            Internet connection for GEO download (first run only)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# External validation of our FMC/SMC DEGs in independent cSCC datasets tests
# whether the transcriptional programmes we identify are:
#
#   (a) Present in cSCC tumours from independent patients (GSE144236)
#       → Validates that our consensus genes are genuinely tumour-relevant,
#         not just plate/patient-specific artefacts
#
#   (b) Differentially expressed between cSCC tumours and normal skin
#       (bulk microarrays: GSE7553, GSE42677, GSE45164, GSE2503, GSE117247)
#       → Validates tumour-relevance at the bulk RNA level
#         and contextualises FMC/SMC biology within tumour vs normal
#
# DATASETS
# --------
# 1. GSE144236 — Ji et al. Cell 2020
#    scRNA-seq (10x Genomics) of 10 cSCC tumours + matched normal skin
#    48,164 cells | 7 major cell populations
#    Reference: Ji AL et al. Cell. 2020;182(2):497-514.
#               doi:10.1016/j.cell.2020.05.039
#    Strategy:
#      - Download via GEOquery
#      - Extract tumour keratinocytes
#      - AddModuleScore with our 3 consensus gene sets
#      - Compare tumour vs normal keratinocytes
#
# 2. GSE7553 + GSE42677 + GSE45164 (training set)
#    Microarray bulk RNA-seq | 31 cSCC + 17 normal skin
#    Reference (meta-analysis): described in accompanying paper (doc 2.2.1)
#    Strategy:
#      - Download via GEOquery, normalise with limma
#      - Merge with ComBat
#      - DEG analysis cSCC vs normal
#      - Overlap with our consensus
#
# 3. GSE2503 + GSE117247 (validation/test set)
#    Microarray bulk RNA-seq | 13 cSCC + 16 normal skin
#    Strategy: same as training set, independent validation
#
# KEY REFERENCES
# --------------
# - GEOquery: Davis S & Meltzer PS. Bioinformatics. 2007;23(14):1846-1847.
#             doi:10.1093/bioinformatics/btm254
# - limma: Ritchie ME et al. Nucleic Acids Res. 2015;43(7):e47.
#          doi:10.1093/nar/gkv007
# - ComBat: Johnson WE et al. Biostatistics. 2007;8(1):118-127.
#           doi:10.1093/biostatistics/kxj037
# - Ji et al. Cell 2020: doi:10.1016/j.cell.2020.05.039
# =============================================================================


# -----------------------------------------------------------------------------
# 0. ENVIRONMENT CHECK
# -----------------------------------------------------------------------------
message("R version: ", R.version$version.string)


# -----------------------------------------------------------------------------
# 1. LIBRARIES

# =============================================================================
# TIMER — start
# =============================================================================
.script_start_time <- proc.time()
message(sprintf("\n[TIMER] Script started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# -----------------------------------------------------------------------------
library(GEOquery)      # Download GEO datasets
library(Seurat)        # scRNA-seq analysis
library(limma)         # Differential expression
library(sva)           # ComBat batch correction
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
library(stringr)
library(svglite)
library(Biobase)       # ExpressionSet handling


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
# 2. PATHS AND PARAMETERS
# -----------------------------------------------------------------------------
DATA_DIR    <- "."
OUT_DIR     <- "."
GEO_DIR     <- file.path(DATA_DIR, "GEO_data")    # local cache for GEO files
INPUT_RDS   <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")

dir.create(GEO_DIR, showWarnings = FALSE)

CUTOFF_PADJ <- 0.05
CUTOFF_FC   <- log2(1.5)   # more stringent for bulk DEG: |logFC| > log2(1.5)


# -----------------------------------------------------------------------------
# 3. LOAD OUR DEG RESULTS AND DEFINE CONSENSUS GENE SETS
# -----------------------------------------------------------------------------
message("\n=== Loading our DEG results ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 03 first.")
}

sObj            <- readRDS(INPUT_RDS)
scores_combined <- sObj@misc$scores_combined

consensus_4methods <- sObj@misc$DEG_consensus

sig_limma  <- scores_combined %>%
  filter(limma_padj  < 0.05, abs(limma_logFC) > log2(1.1)) %>%
  pull(gene) %>% unique()

sig_lr <- scores_combined %>%
  filter(LR_selected == TRUE) %>%
  pull(gene) %>% unique()

sig_wilcox <- scores_combined %>%
  filter(wilcox_padj < 0.05, abs(wilcox_logFC) > log2(1.1)) %>%
  pull(gene) %>% unique()

consensus_limmaLR       <- intersect(sig_limma, sig_lr)
consensus_limmaWilcoxon <- intersect(sig_limma, sig_wilcox)

consensus_list <- list(
  Consensus_4methods      = consensus_4methods,
  Consensus_LimmaLR       = consensus_limmaLR,
  Consensus_LimmaWilcoxon = consensus_limmaWilcoxon
)

# Direction per gene
gene_direction <- scores_combined %>%
  dplyr::select(gene, limma_logFC) %>%
  mutate(our_dir = ifelse(limma_logFC > 0, "Up in FMC", "Up in SMC"))

message("  Consensus_4methods      : n = ", length(consensus_4methods))
message("  Consensus_LimmaLR       : n = ", length(consensus_limmaLR))
message("  Consensus_LimmaWilcoxon : n = ", length(consensus_limmaWilcoxon))


# =============================================================================
# PART A: GSE144236 — Ji et al. Cell 2020 (scRNA-seq)
# =============================================================================
# 48,164 cells from 10 cSCC tumour + matched normal skin pairs (10x Genomics)
# We focus on tumour vs normal keratinocytes and apply our module scores.
# Cell type annotations: Keratinocytes, Fibroblasts, Endothelial, Immune, etc.

message("\n\n========================================")
message("PART A: GSE144236 — Ji et al. Cell 2020")
message("========================================")

# -----------------------------------------------------------------------------
# A1. DOWNLOAD GSE144236
# -----------------------------------------------------------------------------
# GSE144236 contains 10x Genomics count matrices (sparse format)
# available as supplementary files on GEO.
# GEOquery downloads the series matrix; for scRNA-seq count matrices
# we need to download the supplementary tar file manually or use
# the processed Seurat/h5 objects if available.
#
# *** IMPORTANT: GSE144236 raw count matrices are large (~2 GB) ***
# The script attempts download via GEOquery. If it fails, instructions
# for manual download are provided.

message("\n=== Downloading GSE144236 ===")
message("  Note: First download may take 10-30 minutes (~2 GB)")

# Create destination directory
ji_dir <- file.path(GEO_DIR, "GSE144236")
dir.create(ji_dir, showWarnings = FALSE)

ji_destfile <- file.path(ji_dir, "GSE144236_cSCC_counts.txt.gz")

if (!file.exists(ji_destfile)) {
  message("  Attempting direct download from NCBI FTP...")
  geo_ji <- tryCatch({
    download.file(
      url      = paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/",
                        "GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz"),
      destfile = ji_destfile,
      mode     = "wb",
      timeout  = 3600   # 1 hour timeout for large file
    )
    message("  Download complete: ", ji_destfile)
    ji_destfile
  }, error = function(e) {
    message("  Direct download failed: ", e$message)
    message("  Try manually in bash:")
    message('  wget "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz" \\')
    message("       -O ", ji_destfile)
    NULL
  })
} else {
  message("  Using cached file: ", ji_destfile)
}

# Check if count matrix file exists
ji_count_file <- c(
  file.path(GEO_DIR, "GSE144236", "GSE144236_cSCC_counts.txt.gz"),
  list.files(
    file.path(GEO_DIR, "GSE144236"),
    pattern = "counts.*\\.txt\\.gz|count.*\\.h5|matrix",
    full.names = TRUE, recursive = TRUE
  )
)
ji_count_file <- ji_count_file[file.exists(ji_count_file)]

if (length(ji_count_file) == 0) {
  message("\n  [WARNING] GSE144236 count matrix not found.")
  message("  Skipping scRNA-seq validation — proceed to Part B (bulk arrays).")
  message("  To download manually:")
  message("    wget 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/'")
  run_ji_analysis <- FALSE
} else {
  run_ji_analysis <- TRUE
  message("  Found: ", ji_count_file[1])
}


# -----------------------------------------------------------------------------
# A2. LOAD AND PROCESS GSE144236 (if downloaded)
# -----------------------------------------------------------------------------
if (run_ji_analysis) {

  message("\n=== Loading GSE144236 count matrix ===")

  # Ji et al. provide a merged count matrix: genes x cells
  # Column names encode patient and cell type
  if (grepl("\\.h5$", ji_count_file[1])) {
    library(hdf5r)
    counts_ji <- Read10X_h5(ji_count_file[1])
  } else {
    counts_ji <- read.table(gzfile(ji_count_file[1]),
                             header = TRUE, row.names = 1,
                             sep    = "\t", check.names = FALSE)
    counts_ji <- as.matrix(counts_ji)
  }

  message("  Matrix dimensions: ", nrow(counts_ji), " genes x ",
          ncol(counts_ji), " cells")

  # Create Seurat object
  sObj_ji <- CreateSeuratObject(
    counts       = counts_ji,
    project      = "GSE144236_Ji2020",
    min.cells    = 3,
    min.features = 200
  )

  # Add metadata from GEO series matrix
  geo_series <- getGEO("GSE144236", destdir = GEO_DIR,
                         GSEMatrix = TRUE)[[1]]
  meta_geo   <- pData(geo_series)

  message("  Seurat object: ", ncol(sObj_ji), " cells")


  # -----------------------------------------------------------------------------
  # A3. LOAD PUBLISHED CELL TYPE ANNOTATIONS (Ji et al.)
  # -----------------------------------------------------------------------------
  # Ji et al. provide cell type annotations in their supplementary tables.
  # We look for annotation files; if unavailable, we re-annotate with SingleR.

  annot_file <- list.files(
    file.path(GEO_DIR, "GSE144236"),
    pattern = "annot|meta|cluster|cell.?type",
    full.names = TRUE, recursive = TRUE,
    ignore.case = TRUE
  )

  if (length(annot_file) > 0) {
    message("  Loading cell annotations: ", annot_file[1])
    annot_ji <- read.table(annot_file[1], header = TRUE,
                            sep = "\t", stringsAsFactors = FALSE)
    # Assuming columns: cell_barcode, cell_type, tissue (tumour/normal)
    # Adjust column names if needed after inspecting the file
    message("  Annotation columns: ", paste(colnames(annot_ji), collapse = ", "))
  } else {
    message("  No annotation file found — using barcode pattern for tissue assignment")
    message("  Ji et al. barcodes encode patient + tissue type")
    # Barcodes typically: P1_Tumor_AAACCCAAGCGCCCAT-1
    sObj_ji$tissue <- ifelse(
      grepl("Tumor|tumour|tumor|SCC", colnames(sObj_ji), ignore.case = TRUE),
      "Tumour", "Normal"
    )
    sObj_ji$cell_type <- "Unknown"
  }

  # -----------------------------------------------------------------------------
  # A4. NORMALISE AND COMPUTE MODULE SCORES
  # -----------------------------------------------------------------------------
  message("\n=== Normalising GSE144236 and computing module scores ===")

  sObj_ji <- NormalizeData(sObj_ji, verbose = FALSE) %>%
    FindVariableFeatures(nfeatures = 2000, verbose = FALSE) %>%
    ScaleData(verbose = FALSE) %>%
    JoinLayers()

  # Compute module scores for each of our 3 consensus gene sets
  for (nm in names(consensus_list)) {
    genes_in_ji <- intersect(consensus_list[[nm]], rownames(sObj_ji))
    message("  ", nm, ": ", length(genes_in_ji), " / ",
            length(consensus_list[[nm]]), " genes in Ji dataset")

    if (length(genes_in_ji) < 3) next

    sObj_ji <- AddModuleScore(
      sObj_ji,
      features = list(genes_in_ji),
      nbin     = 19,
      name     = paste0("Score_", nm)
    )
    # Rename (AddModuleScore appends "1")
    old_col <- paste0("Score_", nm, "1")
    new_col <- paste0("Score_", nm)
    colnames(sObj_ji@meta.data)[
      colnames(sObj_ji@meta.data) == old_col
    ] <- new_col
  }

  # -----------------------------------------------------------------------------
  # A5. COMPARE MODULE SCORES: TUMOUR vs NORMAL
  # -----------------------------------------------------------------------------
  message("\n=== Module scores: Tumour vs Normal (Ji et al.) ===")

  score_cols <- paste0("Score_", names(consensus_list))
  score_cols <- score_cols[score_cols %in% colnames(sObj_ji@meta.data)]

  if ("tissue" %in% colnames(sObj_ji@meta.data) &
      length(score_cols) > 0) {

    violin_list <- list()
    for (sc in score_cols) {
      nm_clean <- gsub("Score_", "", sc) %>%
        gsub("_", "\n", .)

      violin_list[[sc]] <- ggplot(
        sObj_ji@meta.data,
        aes_string(x = "tissue", y = sc, fill = "tissue")
      ) +
        geom_violin(alpha = 0.8, trim = FALSE, linewidth = 0.4) +
        geom_boxplot(width = 0.15, outlier.shape = NA,
                     alpha = 0.5, color = "grey30") +
        scale_fill_manual(
          values = c("Tumour" = "#B22222", "Normal" = "#377EB8"),
          guide  = "none"
        ) +
        geom_pwc(
          aes(group = tissue),
          method          = "wilcox_test",
          p.adjust.method = "bonferroni",
          label           = "{p.adj.signif}",
          tip.length      = 0, vjust = 0.2
        ) +
        labs(title = nm_clean, x = NULL, y = "Module score") +
        theme_classic(base_size = 10) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    }

    p_ji_scores <- wrap_plots(violin_list, ncol = 3) +
      plot_annotation(
        title    = "Consensus gene set enrichment — GSE144236 (Ji et al. 2020)",
        subtitle = "Tumour vs Normal skin | AddModuleScore | Wilcoxon test",
        theme    = theme(
          plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
          plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
        )
      )

    save_plot(p_ji_scores, "GEO_Ji2020_ModuleScores_TumourVsNormal",
              width = 12, height = 5)
  }

  message("  GSE144236 analysis complete.")
}


# =============================================================================
# PART B: BULK MICROARRAY DATASETS — cSCC TUMOUR vs NORMAL SKIN
# =============================================================================
# Training set: GSE7553 + GSE42677 + GSE45164 (31 cSCC + 17 normal)
# Test set    : GSE2503 + GSE117247           (13 cSCC + 16 normal)
#
# Strategy:
#   1. Download each dataset via GEOquery
#   2. Normalise with limma (quantile normalisation)
#   3. Map probes to gene symbols
#   4. Merge training datasets with ComBat batch correction
#   5. DEG analysis: cSCC tumour vs normal
#   6. Overlap with our consensus gene sets
#   7. Validate in test set

message("\n\n========================================")
message("PART B: Bulk microarray datasets")
message("========================================")


# -----------------------------------------------------------------------------
# B1. FUNCTION TO DOWNLOAD AND PROCESS A GEO MICROARRAY DATASET
# -----------------------------------------------------------------------------
process_geo_microarray <- function(gse_id,
                                   tumour_pattern = "SCC|carcinoma|tumor|tumour",
                                   normal_pattern = "normal|skin|control",
                                   destdir        = GEO_DIR) {

  message("\n  Downloading: ", gse_id, " ...")

  # Download series matrix
  gse <- tryCatch(
    getGEO(gse_id, destdir = destdir, GSEMatrix = TRUE,
            getGPL = TRUE, AnnotGPL = TRUE)[[1]],
    error = function(e) {
      message("  [ERROR] ", gse_id, ": ", e$message)
      return(NULL)
    }
  )

  if (is.null(gse)) return(NULL)

  # Expression matrix (normalised by GEO submitter, or raw intensities)
  expr_mat  <- exprs(gse)
  pheno     <- pData(gse)
  feature   <- fData(gse)

  message("  ", gse_id, ": ", nrow(expr_mat), " probes x ",
          ncol(expr_mat), " samples")

  # Assign tissue type from sample titles/characteristics
  sample_info <- data.frame(
    sample  = colnames(expr_mat),
    title   = tolower(pheno$title),
    stringsAsFactors = FALSE
  )
  sample_info$tissue <- case_when(
    grepl(tolower(tumour_pattern), sample_info$title) ~ "Tumour",
    grepl(tolower(normal_pattern), sample_info$title) ~ "Normal",
    TRUE ~ NA_character_
  )

  # Check assignment
  n_tumour <- sum(sample_info$tissue == "Tumour", na.rm = TRUE)
  n_normal <- sum(sample_info$tissue == "Normal", na.rm = TRUE)
  message("  Tumour: ", n_tumour, " | Normal: ", n_normal,
          " | Unassigned: ",
          sum(is.na(sample_info$tissue)))

  if (n_tumour == 0 | n_normal == 0) {
    message("  [WARNING] Could not assign tissue types — check sample titles")
    message("  Sample titles: ",
            paste(head(pheno$title, 5), collapse = " | "), " ...")
  }

  # Map probes to gene symbols
  # GEO GPL570/GPL571 use "Gene symbol" (with space, with ///)
  # Try multiple possible column names in order of preference
  possible_cols <- c(
    "Gene symbol",      # GPL570, GPL571 (Affymetrix HG-U133)
    "Gene Symbol",
    "GENE_SYMBOL",
    "gene_assignment",  # Agilent platforms
    "Symbol",
    "Gene_Symbol",
    "gene_symbol",
    "gene.symbol",
    "ILMN_Gene"         # Illumina platforms
  )
  gene_col <- intersect(possible_cols, colnames(feature))[1]

  if (is.na(gene_col)) {
    message("  [WARNING] Gene symbol column not found in platform annotation")
    message("  Available columns: ", paste(head(colnames(feature), 10),
                                           collapse = ", "))
    gene_symbols <- rownames(expr_mat)
  } else {
    message("  Using gene symbol column: '", gene_col, "'")
    raw_symbols  <- as.character(feature[[gene_col]])
    # GPL570/GPL571: multiple symbols per probe separated by "///" or " /// "
    # Take the FIRST symbol only (most specific)
    gene_symbols <- sapply(
      strsplit(raw_symbols, "\\s*///\\s*|\\s*\\|\\|\\|\\s*"),
      function(x) {
        x <- trimws(x[1])
        if (is.na(x) || x == "" || x == "---") NA_character_ else x
      }
    )
  }

  # Log2 transform if not already (check range)
  if (max(expr_mat, na.rm = TRUE) > 100) {
    message("  Log2-transforming expression matrix (values > 100 detected)")
    expr_mat <- log2(expr_mat + 1)
  }

  # Quantile normalise within dataset
  expr_mat <- normalizeBetweenArrays(expr_mat, method = "quantile")

  # Collapse probes to gene level (mean per gene)
  valid_genes <- !is.na(gene_symbols) & gene_symbols != "" &
    gene_symbols != "---"
  expr_genes  <- expr_mat[valid_genes, ]
  gene_vec    <- gene_symbols[valid_genes]

  # Average duplicate probes per gene
  expr_collapsed <- do.call(rbind, lapply(
    split(as.data.frame(expr_genes), gene_vec),
    function(x) colMeans(x, na.rm = TRUE)
  ))

  message("  Genes after collapse: ", nrow(expr_collapsed))

  list(
    expr        = expr_collapsed,
    sample_info = sample_info,
    gse_id      = gse_id
  )
}


# -----------------------------------------------------------------------------
# B2. DOWNLOAD ALL FIVE DATASETS
# -----------------------------------------------------------------------------
message("\n=== Downloading bulk microarray datasets ===")
message("  This may take 5-15 minutes per dataset on first run...")

# Training set
gse_7553  <- process_geo_microarray("GSE7553",
  tumour_pattern = "scc|squamous|carcinoma",
  normal_pattern = "normal|healthy|skin"
)
gse_42677 <- process_geo_microarray("GSE42677",
  tumour_pattern = "scc|squamous|carcinoma|tumor",
  normal_pattern = "normal|skin"
)
gse_45164 <- process_geo_microarray("GSE45164",
  tumour_pattern = "scc|squamous|carcinoma",
  normal_pattern = "normal|skin"
)

# Test set
# GSE2503: actinic keratosis (AK, cSCC precursor) vs normal skin
# Sample titles use "ak" for AK and "no" for normal
gse_2503   <- process_geo_microarray("GSE2503",
  tumour_pattern = "\\bak\\b|actinic|keratosis",
  normal_pattern = "\\bno\\b|normal"
)
gse_117247 <- process_geo_microarray("GSE117247",
  tumour_pattern = "scc|squamous|carcinoma|cscc",
  normal_pattern = "normal|skin|healthy"
)

# Collect successfully downloaded datasets
all_gse <- list(
  GSE7553   = gse_7553,
  GSE42677  = gse_42677,
  GSE45164  = gse_45164,
  GSE2503   = gse_2503,
  GSE117247 = gse_117247
)
all_gse <- Filter(Negate(is.null), all_gse)

message("\n  Successfully processed: ",
        paste(names(all_gse), collapse = ", "))


# -----------------------------------------------------------------------------
# B3. FUNCTION: LIMMA DEG ANALYSIS (TUMOUR vs NORMAL) PER DATASET
# -----------------------------------------------------------------------------
run_bulk_deg <- function(gse_obj, min_var = 0.01) {

  expr        <- gse_obj$expr
  sample_info <- gse_obj$sample_info
  gse_id      <- gse_obj$gse_id

  # Keep only assigned samples
  keep     <- !is.na(sample_info$tissue)
  expr     <- expr[, keep]
  sinfo    <- sample_info[keep, ]

  if (sum(sinfo$tissue == "Tumour") < 2 |
      sum(sinfo$tissue == "Normal") < 2) {
    message("  [SKIP] ", gse_id, " — insufficient samples per group")
    return(NULL)
  }

  # Filter low-variance genes
  gene_var <- apply(expr, 1, var)
  expr     <- expr[gene_var > min_var, ]

  # Design matrix
  group  <- factor(sinfo$tissue, levels = c("Normal","Tumour"))
  design <- model.matrix(~ group)
  colnames(design)[2] <- "TumourVsNormal"

  # limma
  fit  <- lmFit(expr, design)
  fit  <- eBayes(fit)
  tbl  <- topTable(fit, coef = "TumourVsNormal",
                    number = Inf, adjust.method = "BH") %>%
    rownames_to_column("gene") %>%
    dplyr::rename(
      bulk_logFC = logFC,
      bulk_pval  = P.Value,
      bulk_padj  = adj.P.Val
    ) %>%
    mutate(dataset = gse_id)

  n_sig <- nrow(filter(tbl, bulk_padj < CUTOFF_PADJ,
                        abs(bulk_logFC) > CUTOFF_FC))
  message("  ", gse_id, " DEGs (padj<0.05, |FC|>log2(1.5)): ", n_sig)

  tbl
}


# -----------------------------------------------------------------------------
# B4. RUN LIMMA ON EACH DATASET INDIVIDUALLY
# -----------------------------------------------------------------------------
message("\n=== Running limma DEG analysis per dataset ===")

deg_results <- lapply(all_gse, run_bulk_deg)
deg_results <- Filter(Negate(is.null), deg_results)

# Combine all results
deg_all <- bind_rows(deg_results)

write.csv(
  deg_all %>% dplyr::select(gene, bulk_logFC, bulk_pval, bulk_padj, dataset),
  file.path(OUT_DIR, "GEO_bulk_DEGs_perDataset.csv"),
  row.names = FALSE
)
message("  Saved: GEO_bulk_DEGs_perDataset.csv")


# -----------------------------------------------------------------------------
# B5. MERGE TRAINING SET WITH COMBAT + META-ANALYSIS DEG
# -----------------------------------------------------------------------------
message("\n=== Merging training set (GSE7553 + GSE42677 + GSE45164) ===")

training_ids <- intersect(
  c("GSE7553","GSE42677","GSE45164"),
  names(all_gse)
)

if (length(training_ids) >= 2) {

  # Find common genes
  common_genes_train <- Reduce(intersect,
    lapply(all_gse[training_ids], function(x) rownames(x$expr))
  )
  message("  Common genes across training datasets: ",
          length(common_genes_train))

  # Build merged matrix and batch vector
  expr_list    <- lapply(all_gse[training_ids],
                          function(x) x$expr[common_genes_train, ])
  sinfo_list   <- lapply(all_gse[training_ids], `[[`, "sample_info")

  expr_merged  <- do.call(cbind, expr_list)
  sinfo_merged <- bind_rows(sinfo_list)
  batch_vec    <- rep(training_ids,
                       sapply(expr_list, ncol))

  # Remove samples with unassigned tissue
  keep_merged  <- !is.na(sinfo_merged$tissue)
  expr_merged  <- expr_merged[, keep_merged]
  sinfo_merged <- sinfo_merged[keep_merged, ]
  batch_vec    <- batch_vec[keep_merged]

  message("  Merged: ", ncol(expr_merged), " samples | ",
          nrow(expr_merged), " genes")
  print(table(sinfo_merged$tissue, batch_vec))

  # ComBat batch correction
  mod_train    <- model.matrix(
    ~ tissue,
    data = data.frame(tissue = factor(sinfo_merged$tissue,
                                       levels = c("Normal","Tumour")))
  )
  expr_combat_train <- ComBat(
    dat        = expr_merged,
    batch      = batch_vec,
    mod        = mod_train,
    par.prior  = TRUE,
    prior.plots = FALSE
  )
  message("  ComBat correction complete.")

  # Meta-analysis limma on merged training set
  group_train  <- factor(sinfo_merged$tissue, levels = c("Normal","Tumour"))
  design_train <- model.matrix(~ group_train)
  colnames(design_train)[2] <- "TumourVsNormal"

  fit_train  <- lmFit(expr_combat_train, design_train)
  fit_train  <- eBayes(fit_train)
  deg_train  <- topTable(fit_train, coef = "TumourVsNormal",
                          number = Inf, adjust.method = "BH") %>%
    rownames_to_column("gene") %>%
    dplyr::rename(
      train_logFC = logFC,
      train_pval  = P.Value,
      train_padj  = adj.P.Val
    )

  n_sig_train <- nrow(filter(deg_train,
                              train_padj < CUTOFF_PADJ,
                              abs(train_logFC) > CUTOFF_FC))
  message("  Training set meta-DEGs: ", n_sig_train)

  write.csv(deg_train,
            file.path(OUT_DIR, "GEO_training_DEGs_ComBat.csv"),
            row.names = FALSE)
  message("  Saved: GEO_training_DEGs_ComBat.csv")

} else {
  message("  [WARNING] Fewer than 2 training datasets available")
  deg_train <- NULL
}


# -----------------------------------------------------------------------------
# B6. VALIDATION IN TEST SET (GSE2503 + GSE117247)
# -----------------------------------------------------------------------------
message("\n=== Validation set (GSE2503 + GSE117247) ===")

test_ids <- intersect(c("GSE2503","GSE117247"), names(all_gse))

if (length(test_ids) >= 2) {

  common_genes_test <- Reduce(intersect,
    lapply(all_gse[test_ids], function(x) rownames(x$expr))
  )

  expr_list_test  <- lapply(all_gse[test_ids],
                             function(x) x$expr[common_genes_test, ])
  sinfo_list_test <- lapply(all_gse[test_ids], `[[`, "sample_info")
  expr_test       <- do.call(cbind, expr_list_test)
  sinfo_test      <- bind_rows(sinfo_list_test)
  batch_test      <- rep(test_ids, sapply(expr_list_test, ncol))

  keep_test  <- !is.na(sinfo_test$tissue)
  expr_test  <- expr_test[, keep_test]
  sinfo_test <- sinfo_test[keep_test, ]
  batch_test <- batch_test[keep_test]

  message("  Test set: ", ncol(expr_test), " samples | ",
          nrow(expr_test), " genes")

  if (length(unique(batch_test)) > 1) {
    mod_test  <- model.matrix(
      ~ tissue,
      data = data.frame(tissue = factor(sinfo_test$tissue,
                                         levels = c("Normal","Tumour")))
    )
    expr_test_combat <- ComBat(
      dat = expr_test, batch = batch_test, mod = mod_test,
      par.prior = TRUE, prior.plots = FALSE
    )
  } else {
    expr_test_combat <- expr_test
  }

  group_test  <- factor(sinfo_test$tissue, levels = c("Normal","Tumour"))
  design_test <- model.matrix(~ group_test)
  colnames(design_test)[2] <- "TumourVsNormal"

  fit_test  <- lmFit(expr_test_combat, design_test)
  fit_test  <- eBayes(fit_test)
  deg_test  <- topTable(fit_test, coef = "TumourVsNormal",
                         number = Inf, adjust.method = "BH") %>%
    rownames_to_column("gene") %>%
    dplyr::rename(
      test_logFC = logFC,
      test_pval  = P.Value,
      test_padj  = adj.P.Val
    )

  n_sig_test <- nrow(filter(deg_test,
                              test_padj < CUTOFF_PADJ,
                              abs(test_logFC) > CUTOFF_FC))
  message("  Test set DEGs: ", n_sig_test)

  write.csv(deg_test,
            file.path(OUT_DIR, "GEO_test_DEGs_ComBat.csv"),
            row.names = FALSE)
  message("  Saved: GEO_test_DEGs_ComBat.csv")

} else {
  message("  [WARNING] Fewer than 2 test datasets available")
  deg_test <- NULL
}


# -----------------------------------------------------------------------------
# B7. OVERLAP: OUR CONSENSUS vs BULK DEGs (TUMOUR vs NORMAL)
# -----------------------------------------------------------------------------
message("\n=== Overlap: consensus DEGs vs bulk tumour-vs-normal DEGs ===")

compute_bulk_overlap <- function(deg_tbl, set_name,
                                 logfc_col, padj_col,
                                 logfc_cut = CUTOFF_FC,
                                 padj_cut  = CUTOFF_PADJ) {

  if (is.null(deg_tbl)) return(NULL)

  sig_bulk_up   <- deg_tbl %>%
    filter(.data[[padj_col]]  < padj_cut,
           .data[[logfc_col]] > logfc_cut) %>%
    pull(gene)

  sig_bulk_down <- deg_tbl %>%
    filter(.data[[padj_col]]  < padj_cut,
           .data[[logfc_col]] < -logfc_cut) %>%
    pull(gene)

  message("\n  ", set_name, " — Up in tumour: ", length(sig_bulk_up),
          " | Down in tumour: ", length(sig_bulk_down))

  results <- data.frame()
  for (nm in names(consensus_list)) {
    genes <- consensus_list[[nm]]

    # FMC genes (up in fast) — should be UP in tumour if FMC = more invasive
    fmc_genes <- genes[genes %in%
      filter(gene_direction, our_dir == "Up in FMC")$gene]
    smc_genes <- genes[genes %in%
      filter(gene_direction, our_dir == "Up in SMC")$gene]

    results <- bind_rows(results, data.frame(
      Bulk_dataset   = set_name,
      Consensus      = nm,
      N_consensus    = length(genes),
      N_bulk_up      = length(sig_bulk_up),
      N_bulk_down    = length(sig_bulk_down),
      # FMC genes in bulk tumour-up (concordant: fast migrating = tumour)
      FMC_in_bulkUp  = length(intersect(fmc_genes, sig_bulk_up)),
      FMC_in_bulkDn  = length(intersect(fmc_genes, sig_bulk_down)),
      # SMC genes in bulk tumour-down (concordant: slow = normal-like)
      SMC_in_bulkDn  = length(intersect(smc_genes, sig_bulk_down)),
      SMC_in_bulkUp  = length(intersect(smc_genes, sig_bulk_up)),
      Genes_FMC_bulkUp = paste(
        sort(intersect(fmc_genes, sig_bulk_up)), collapse = ", "
      ),
      Genes_SMC_bulkDn = paste(
        sort(intersect(smc_genes, sig_bulk_down)), collapse = ", "
      ),
      stringsAsFactors = FALSE
    ))
  }
  results
}

overlap_train <- compute_bulk_overlap(
  deg_train, "Training (GSE7553+42677+45164)",
  "train_logFC", "train_padj"
)

overlap_test  <- compute_bulk_overlap(
  deg_test, "Test (GSE2503+117247)",
  "test_logFC", "test_padj"
)

overlap_bulk_all <- bind_rows(overlap_train, overlap_test)

if (nrow(overlap_bulk_all) > 0) {
  write.csv(overlap_bulk_all,
            file.path(OUT_DIR, "GEO_bulk_consensus_overlap.csv"),
            row.names = FALSE)
  message("\n  Overlap results:")
  print(overlap_bulk_all %>%
          dplyr::select(Bulk_dataset, Consensus,
                        FMC_in_bulkUp, SMC_in_bulkDn))
  message("  Saved: GEO_bulk_consensus_overlap.csv")
}


# -----------------------------------------------------------------------------
# B8. BOXPLOT: CONSENSUS GENES EXPRESSION TUMOUR vs NORMAL (TRAINING SET)
# -----------------------------------------------------------------------------
message("\n=== Expression boxplots — consensus genes in bulk datasets ===")

if (!is.null(deg_train) & exists("expr_combat_train")) {

  # For 4-method consensus: show expression per gene tumour vs normal
  genes_box <- intersect(consensus_4methods, rownames(expr_combat_train))

  if (length(genes_box) > 0) {

    expr_long <- expr_combat_train[genes_box, ] %>%
      as.data.frame() %>%
      rownames_to_column("gene") %>%
      pivot_longer(-gene, names_to = "sample", values_to = "expr") %>%
      left_join(
        data.frame(sample  = colnames(expr_combat_train),
                   tissue  = sinfo_merged$tissue),
        by = "sample"
      ) %>%
      left_join(
        deg_train %>% dplyr::select(gene, train_logFC, train_padj),
        by = "gene"
      ) %>%
      mutate(
        gene_label = paste0(gene, "\n(FC=",
                             round(2^train_logFC, 2), ")"),
        sig_label  = case_when(
          train_padj < 0.001 ~ "***",
          train_padj < 0.01  ~ "**",
          train_padj < 0.05  ~ "*",
          TRUE               ~ "ns"
        )
      )

    # Limit to top 20 genes by significance
    top_genes <- deg_train %>%
      filter(gene %in% genes_box) %>%
      arrange(train_padj) %>%
      head(20) %>%
      pull(gene)

    expr_top <- filter(expr_long, gene %in% top_genes) %>%
      mutate(gene = factor(gene, levels = top_genes))

    p_boxplot <- ggplot(expr_top,
                         aes(x = tissue, y = expr, fill = tissue)) +
      geom_boxplot(outlier.size = 0.5, alpha = 0.8,
                   linewidth = 0.4) +
      scale_fill_manual(
        values = c("Tumour" = "#B22222", "Normal" = "#377EB8"),
        guide  = "none"
      ) +
      facet_wrap(~ gene, scales = "free_y", ncol = 5) +
      labs(
        title    = "4-method consensus genes — Bulk expression (Tumour vs Normal)",
        subtitle = "Training set: GSE7553 + GSE42677 + GSE45164 | ComBat-corrected",
        x = NULL, y = "Expression (log2)"
      ) +
      theme_classic(base_size = 9) +
      theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 11),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 8),
        strip.text    = element_text(face = "bold", size = 7.5),
        strip.background = element_blank(),
        axis.text.x  = element_text(angle = 30, hjust = 1, size = 8)
      )

    save_plot(p_boxplot, "GEO_bulk_consensus4m_boxplots",
              width = 15, height = max(6, ceiling(length(top_genes) / 5) * 3))
  }
}


# -----------------------------------------------------------------------------
# B9. VOLCANO PLOT — BULK DEGs ANNOTATED WITH OUR CONSENSUS
# -----------------------------------------------------------------------------
message("\n=== Bulk volcano annotated with our consensus ===")

if (!is.null(deg_train)) {

  volcano_bulk <- deg_train %>%
    mutate(
      sig        = train_padj < CUTOFF_PADJ & abs(train_logFC) > CUTOFF_FC,
      in_c4      = gene %in% consensus_4methods,
      in_clr     = gene %in% consensus_limmaLR,
      in_cwcx    = gene %in% consensus_limmaWilcoxon,
      category   = case_when(
        in_c4  ~ "4m consensus",
        in_clr ~ "LimmaLR consensus",
        in_cwcx ~ "LimmaWCX consensus",
        sig & train_logFC > 0 ~ "Tumour up (no consensus)",
        sig & train_logFC < 0 ~ "Tumour down (no consensus)",
        TRUE ~ "NS"
      ),
      category = factor(category, levels = c(
        "4m consensus","LimmaLR consensus","LimmaWCX consensus",
        "Tumour up (no consensus)","Tumour down (no consensus)","NS"
      ))
    )

  p_volcano_bulk <- volcano_bulk %>%
    arrange(desc(as.integer(category))) %>%
    ggplot(aes(x = train_logFC, y = -log10(train_pval),
               color = category,
               label = ifelse(in_c4 & sig, gene, ""))) +
    geom_point(aes(
      size  = ifelse(in_c4, 3, ifelse(sig, 1, 0.4)),
      alpha = ifelse(in_c4, 1, ifelse(sig, 0.5, 0.15))
    )) +
    scale_color_manual(
      values = c(
        "4m consensus"                = "#B22222",
        "LimmaLR consensus"           = "#FF7F00",
        "LimmaWCX consensus"          = "#377EB8",
        "Tumour up (no consensus)"    = "#FCAE91",
        "Tumour down (no consensus)"  = "#BDD7E7",
        "NS"                          = "grey85"
      ),
      name = NULL
    ) +
    scale_size_identity() +
    scale_alpha_identity() +
    geom_text_repel(
      size = 2.8, color = "black", max.overlaps = 50,
      segment.size = 0.2, box.padding = 0.4, fontface = "bold"
    ) +
    geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
               linetype = "dashed", color = "grey40", linewidth = 0.35) +
    geom_hline(yintercept = -log10(CUTOFF_PADJ),
               linetype = "dashed", color = "grey40", linewidth = 0.35) +
    labs(
      title    = "Bulk cSCC Tumour vs Normal — Annotated with our Consensus",
      subtitle = paste0(
        "Training set: GSE7553 + GSE42677 + GSE45164 | limma | ComBat\n",
        "padj<0.05, |log2FC|>log2(1.5) | Bold/large = 4m consensus"
      ),
      x = "log2FC (Tumour − Normal)",
      y = "-log10(p-value)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
      legend.position = "top",
      aspect.ratio    = 1
    )

  save_plot(p_volcano_bulk, "GEO_bulk_volcano_consensusAnnotated",
            width = 9, height = 9)
}


# -----------------------------------------------------------------------------
# B10. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")

message("\n  Bulk datasets processed: ",
        paste(names(all_gse), collapse = ", "))

if (!is.null(overlap_bulk_all) && nrow(overlap_bulk_all) > 0) {
  message("\n  Consensus overlap with bulk tumour-vs-normal DEGs:")
  print(overlap_bulk_all %>%
          dplyr::select(Bulk_dataset, Consensus,
                        FMC_in_bulkUp, SMC_in_bulkDn,
                        Genes_FMC_bulkUp))
}

message("\n  Files generated:")
message("  GEO_Ji2020_ModuleScores_TumourVsNormal  [.svg | .pdf | .tiff]")
message("  GEO_bulk_consensus4m_boxplots           [.svg | .pdf | .tiff]")
message("  GEO_bulk_volcano_consensusAnnotated     [.svg | .pdf | .tiff]")
message("  GEO_bulk_DEGs_perDataset.csv")
message("  GEO_training_DEGs_ComBat.csv")
message("  GEO_test_DEGs_ComBat.csv")
message("  GEO_bulk_consensus_overlap.csv")


# -----------------------------------------------------------------------------
# SESSION INFO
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
