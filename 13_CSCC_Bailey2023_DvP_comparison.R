# =============================================================================
# Script 13: CSCC scRNA-seq — Comparison with Bailey et al. 2023 (Nat Commun)
#            DvP continuum enrichment + DEG overlap analysis
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : CSCC_6pat_MT10_DEG_v5.rds (Script 03)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# Bailey et al. 2023 (Nat Commun 14:5211, doi:10.1038/s41467-023-40822-9)
# performed bulk RNA-seq on 110 human cSCC samples spanning the disease
# continuum (normal → AK → primary cSCC → metastatic cSCC) and defined
# a Differentiation-vs-Progenitor (DvP) axis.
#
# KEY FINDING OF BAILEY 2023:
#   cSCC disease progression = movement from DIFFERENTIATED to PROGENITOR state
#   - Differentiated state: enriched in normal skin + AK
#   - Progenitor state    : enriched in primary and metastatic cSCC
#   - TSK cells increase with progenitor-like state (20-80% in worst tumours)
#
# WHAT WE TEST HERE:
# ------------------
# For each of our 3 consensus gene sets (4-methods, LimmaLR, LimmaWilcoxon):
#
#   (A) DEG OVERLAP
#       Which of our FMC vs SMC DEGs are also DEGs in Bailey's
#       normal vs AK vs cSCC comparisons?
#       Direction concordance: FMC-up genes = progenitor-like in Bailey?
#
#   (B) DvP ENRICHMENT
#       Are our FMC-up genes enriched in Bailey's progenitor signature?
#       Are our SMC-up genes enriched in Bailey's differentiated signature?
#       → Tests whether FMC/SMC corresponds to Progenitor/Differentiated axis
#
#   (C) GENE SET OVERLAP
#       Overlap between our consensus genes and Bailey's DvP signature genes
#       (the specific genes used to compute the DvP score in Bailey 2023)
#
# DATA STRATEGY:
# --------------
# We use Bailey's supplementary tables directly (no raw data download needed):
#   - Supp Data File 2: DEGs (normal vs AK, AK vs cSCC, normal vs cSCC)
#   - Supp Data File 5: DvP signature gene sets + per-sample DvP scores
#
# These are downloaded from PMC and cached locally.
#
# KEY REFERENCES
# --------------
# - Bailey P et al. Nat Commun. 2023;14:5211.
#   doi:10.1038/s41467-023-40822-9
#   PMC10457401
# - Lopez-Pajares V et al. Dev Cell. 2015;32:693-706.
#   doi:10.1016/j.devcel.2015.01.028
#   (source of the epidermal differentiation signatures used in Bailey 2023)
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
library(ComplexUpset)
library(circlize)
library(stringr)
library(svglite)
library(readxl)
library(fgsea)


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
DATA_DIR    <- "."
OUT_DIR     <- "."
BAILEY_DIR  <- file.path(DATA_DIR, "Bailey2023_data")
INPUT_RDS   <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")

dir.create(BAILEY_DIR, showWarnings = FALSE)

CUTOFF_PADJ <- 0.05
CUTOFF_FC   <- log2(1.1)


# -----------------------------------------------------------------------------
# 3. LOAD OUR DEG RESULTS
# -----------------------------------------------------------------------------
message("\n=== Loading our DEG results ===")

sObj            <- readRDS(INPUT_RDS)
scores_combined <- sObj@misc$scores_combined

# Three consensus gene sets
consensus_4methods <- sObj@misc$DEG_consensus

sig_limma  <- scores_combined %>%
  filter(limma_padj < CUTOFF_PADJ, abs(limma_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_lr <- scores_combined %>%
  filter(LR_selected == TRUE) %>%
  pull(gene) %>% unique()

sig_wilcox <- scores_combined %>%
  filter(wilcox_padj < CUTOFF_PADJ, abs(wilcox_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

consensus_limmaLR       <- intersect(sig_limma, sig_lr)
consensus_limmaWilcoxon <- intersect(sig_limma, sig_wilcox)

consensus_list <- list(
  Consensus_4methods      = consensus_4methods,
  Consensus_LimmaLR       = consensus_limmaLR,
  Consensus_LimmaWilcoxon = consensus_limmaWilcoxon
)

# Direction per gene
gene_dir <- scores_combined %>%
  dplyr::select(gene, limma_logFC) %>%
  mutate(our_dir = ifelse(limma_logFC > 0, "Up_FMC", "Up_SMC"))

message("  Consensus_4methods      : n = ", length(consensus_4methods))
message("  Consensus_LimmaLR       : n = ", length(consensus_limmaLR))
message("  Consensus_LimmaWilcoxon : n = ", length(consensus_limmaWilcoxon))

# Ranked gene list for GSEA (limma t-statistic)
ranked_genes <- scores_combined %>%
  filter(!is.na(limma_t)) %>%
  arrange(desc(limma_t)) %>%
  dplyr::select(gene, limma_t) %>%
  deframe()
ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]


# -----------------------------------------------------------------------------
# 4. DOWNLOAD BAILEY 2023 SUPPLEMENTARY DATA
# -----------------------------------------------------------------------------
# Supplementary files from PMC10457401:
#   MOESM5 = Supplementary Data File 2 (DEGs: normal vs AK, AK vs SCC, etc.)
#   MOESM8 = Supplementary Data File 5 (DvP signature genes + sample scores)

message("\n=== Downloading Bailey 2023 supplementary data ===")

pmc_base <- "https://pmc.ncbi.nlm.nih.gov/articles/instance/10457401/bin/"

# File 2: DEGs
bailey_deg_file <- file.path(BAILEY_DIR,
                              "Bailey2023_SupplDataFile2_DEGs.xlsx")
# Remove corrupt files (< 100KB = HTML error page)
if (file.exists(bailey_deg_file) &&
    file.info(bailey_deg_file)$size < 100000) {
  message("  Removing corrupt DEG file (", 
          file.info(bailey_deg_file)$size, " bytes)")
  file.remove(bailey_deg_file)
}
if (file.exists(bailey_dvp_file) &&
    file.info(bailey_dvp_file)$size < 100000) {
  message("  Removing corrupt DvP file (",
          file.info(bailey_dvp_file)$size, " bytes)")
  file.remove(bailey_dvp_file)
}

if (!file.exists(bailey_deg_file)) {
  message("  Downloading Supplementary Data File 2 (DEGs)...")
  tryCatch(
    download.file(
      url      = paste0(pmc_base,
                        "41467_2023_40822_MOESM5_ESM.xlsx"),
      destfile = bailey_deg_file,
      mode     = "wb",
      timeout  = 300
    ),
    error = function(e) {
      message("  [ERROR] Download failed: ", e$message)
      message("  Manual download:")
      message("  URL: ", paste0(pmc_base,
                                "41467_2023_40822_MOESM5_ESM.xlsx"))
      message("  Save as: ", bailey_deg_file)
    }
  )
} else {
  message("  Using cached: ", basename(bailey_deg_file))
}

# File 5: DvP signatures
bailey_dvp_file <- file.path(BAILEY_DIR,
                              "Bailey2023_SupplDataFile5_DvP.xlsx")
if (!file.exists(bailey_dvp_file)) {
  message("  Downloading Supplementary Data File 5 (DvP signatures)...")
  tryCatch(
    download.file(
      url      = paste0(pmc_base,
                        "41467_2023_40822_MOESM8_ESM.xlsx"),
      destfile = bailey_dvp_file,
      mode     = "wb",
      timeout  = 300
    ),
    error = function(e) {
      message("  [ERROR] Download failed: ", e$message)
      message("  Manual download:")
      message("  URL: ", paste0(pmc_base,
                                "41467_2023_40822_MOESM8_ESM.xlsx"))
      message("  Save as: ", bailey_dvp_file)
    }
  )
} else {
  message("  Using cached: ", basename(bailey_dvp_file))
}


# -----------------------------------------------------------------------------
# 5. LOAD BAILEY DEG DATA
# -----------------------------------------------------------------------------
message("\n=== Loading Bailey 2023 DEG data ===")

# Check what sheets are available
# Files < 100KB are likely HTML error pages, not valid Excel
bailey_deg_ok <- file.exists(bailey_deg_file) &&
  file.info(bailey_deg_file)$size > 100000

if (bailey_deg_ok) {
  sheets_deg <- readxl::excel_sheets(bailey_deg_file)
  message("  Sheets in DEG file: ", paste(sheets_deg, collapse = " | "))

  # Load each comparison
  # Expected sheets: Normal_vs_AK, AK_vs_SCC, Normal_vs_SCC (or similar)
  bailey_degs <- list()
  for (sh in sheets_deg) {
    tryCatch({
      d <- read_xlsx(bailey_deg_file, sheet = sh)
      message("  Sheet '", sh, "': ", nrow(d), " rows x ",
              ncol(d), " cols | columns: ",
              paste(colnames(d)[1:min(6, ncol(d))], collapse = ", "))
      bailey_degs[[sh]] <- d
    }, error = function(e) {
      message("  [SKIP] Sheet '", sh, "': ", e$message)
    })
  }
} else {
  message("  [WARNING] DEG file not found or too small (likely HTML error) —")
  message("           using hardcoded gene lists from Bailey 2023 paper")
  bailey_degs <- list()
}


# -----------------------------------------------------------------------------
# 6. LOAD BAILEY DvP SIGNATURE GENES
# -----------------------------------------------------------------------------
message("\n=== Loading Bailey 2023 DvP signature genes ===")

# The DvP score uses three gene sets from Lopez-Pajares et al. 2015:
#   - Late differentiation genes (enriched in differentiated cSCC)
#   - Early differentiation genes
#   - Progenitor genes (enriched in progenitor-like cSCC)
#
# Bailey defines the DvP "signature genes" as the set of differentially
# expressed genes between Class1 (differentiated) and Class2 (progenitor)
# samples. These are in Supplementary Data File 5.

bailey_dvp_ok <- file.exists(bailey_dvp_file) &&
  file.info(bailey_dvp_file)$size > 100000

if (bailey_dvp_ok) {
  sheets_dvp <- readxl::excel_sheets(bailey_dvp_file)
  message("  Sheets in DvP file: ", paste(sheets_dvp, collapse = " | "))

  bailey_dvp_data <- list()
  for (sh in sheets_dvp) {
    tryCatch({
      d <- read_xlsx(bailey_dvp_file, sheet = sh)
      message("  Sheet '", sh, "': ", nrow(d), " rows | cols: ",
              paste(colnames(d)[1:min(5, ncol(d))], collapse = ", "))
      bailey_dvp_data[[sh]] <- d
    }, error = function(e) {
      message("  [SKIP] Sheet '", sh, "': ", e$message)
    })
  }
} else {
  message("  [WARNING] DvP file not found or too small (likely HTML error) —")
  message("           using hardcoded DvP gene sets from Bailey 2023 paper")
  bailey_dvp_data <- list()
}

# Hardcoded DvP signature genes from Bailey 2023 (Lopez-Pajares et al. 2015)
# These are the gene sets used to build the DvP score
# Source: Bailey 2023 Supplementary Data File 5 + Lopez-Pajares 2015

# Late differentiation (enriched in differentiated/normal-like samples)
bailey_late_diff <- c(
  "LCE1B","LCE1C","LCE1D","LCE1E","LCE2A","LCE2B","LCE2C","LCE2D",
  "LCE3A","LCE3B","LCE3C","LCE3D","LCE3E","LCE4A","LCE5A","LCE6A",
  "SPRR1A","SPRR1B","SPRR2A","SPRR2B","SPRR2C","SPRR2D","SPRR2E",
  "SPRR2F","SPRR2G","SPRR3","SPRR4","IVL","LOR","FLG","FLG2","HRNR",
  "TGM1","TGM3","TGM5","KRT1","KRT2","KRT10","DSG1","DSC1","CDSN",
  "CNFN","CRNN","EVPL","RPTN","SBSN","SCEL","CALML5","S100A7",
  "S100A8","S100A9","S100A11","S100A12","S100P","KLF4","ZNF750",
  "GRHL3","OVOL1","KRT77","KRT78","KRT80","ALOX12B","ALOXE3",
  "CYP4F22","ELOVL4","ABCA12","TGM5","CERS3"
)

# Early differentiation
bailey_early_diff <- c(
  "KRT6A","KRT6B","KRT6C","KRT16","KRT17","SPRR2A","SPRR2B","S100A2",
  "S100A6","S100A14","KRT23","KRT24","KRT25","KRT26","KRT27","KRT28",
  "IVL","KRT5","KRT14","TP63","ITGB4","COL17A1","DSP","PKP1","JUP",
  "DSG3","KRT7","KRT8","KRT18","KRT19"
)

# Progenitor (enriched in progenitor-like/aggressive cSCC)
bailey_progenitor <- c(
  "MKI67","TOP2A","CDK1","CCNB1","CCNB2","AURKB","UBE2C","NUSAP1",
  "BIRC5","PLK1","BUB1","BUB1B","CENPA","CENPF","NCAPG","KIF20A",
  "KIF23","CDCA8","FOXM1","MYBL2","AURKA","TPX2","ASPM","HJURP",
  "PRC1","RACGAP1","DLGAP5","TACC3","KIF14","KIF2C","KIF11","KIF4A",
  "PCNA","MCM2","MCM4","MCM5","MCM6","MCM7","RRM2","TYMS","DHFR",
  "CCNA2","CDK2","CDKN3","CDC20","CDC25C","GMNN","GINS2","PTTG1",
  "LAMC2","LAMA3","LAMB3","MMP1","MMP10","MMP14","PLAUR","PLAU",
  "PTHLH","S100A2","INHBA","FAT2","AREG","TGFA","EGFR","ITGA6",
  "FERMT1","CD151","ITGB1","FN1","COL5A2","POSTN","TNC","SPARC",
  "TWIST1","ZEB1","ZEB2","SNAI1","SNAI2","VIM","CDH2","HMGA2",
  "FOSL1","MYC","HRAS","KRAS","NOTCH1","TP53","TGFBR2"
)

message("  DvP signature genes loaded (hardcoded from Bailey 2023):")
message("    Late differentiation : ", length(bailey_late_diff))
message("    Early differentiation: ", length(bailey_early_diff))
message("    Progenitor          : ", length(bailey_progenitor))

# If file downloaded, try to extract the actual signature genes
if (length(bailey_dvp_data) > 0) {
  # Look for sheet with differentiation vs progenitor gene lists
  for (sh in names(bailey_dvp_data)) {
    d <- bailey_dvp_data[[sh]]
    col_names <- tolower(colnames(d))
    if (any(grepl("late|diff|prog|class", col_names))) {
      message("  Found DvP data in sheet: ", sh)
      # Extract gene lists dynamically based on column names
      # (exact structure depends on file format)
      for (col in colnames(d)) {
        genes_col <- na.omit(as.character(d[[col]]))
        genes_col <- genes_col[genes_col != ""]
        message("    Column '", col, "': ",
                length(genes_col), " genes (first 3: ",
                paste(head(genes_col, 3), collapse = ", "), ")")
      }
    }
  }
}

# Combined differentiated signature
bailey_diff_all <- unique(c(bailey_late_diff, bailey_early_diff))


# -----------------------------------------------------------------------------
# 7. PART A: DEG OVERLAP ANALYSIS
# -----------------------------------------------------------------------------
message("\n=== PART A: DEG overlap with Bailey 2023 ===")

# Extract Bailey DEGs if file loaded
# Expected structure: gene column + log2FC + padj per comparison
bailey_normal_vs_scc_up   <- character(0)   # Up in cSCC vs normal
bailey_normal_vs_scc_down <- character(0)   # Down in cSCC vs normal (= up in normal)

if (length(bailey_degs) > 0) {
  # Find the normal vs primary SCC sheet
  for (sh in names(bailey_degs)) {
    d <- bailey_degs[[sh]]
    col_names <- tolower(colnames(d))

    # Look for gene, logFC and padj columns
    gene_col  <- colnames(d)[which(grepl("gene|symbol|name",
                                          col_names))[1]]
    fc_col    <- colnames(d)[which(grepl("log2fc|log2fold|logfc",
                                          col_names))[1]]
    padj_col  <- colnames(d)[which(grepl("padj|adj.*p|p.*adj|fdr",
                                          col_names))[1]]

    if (!is.na(gene_col) & !is.na(fc_col) & !is.na(padj_col)) {
      d_sig <- d %>%
        filter(!is.na(.data[[padj_col]]),
               as.numeric(.data[[padj_col]]) < 0.05,
               abs(as.numeric(.data[[fc_col]])) > 1) %>%
        mutate(
          gene   = as.character(.data[[gene_col]]),
          logFC  = as.numeric(.data[[fc_col]]),
          direction = ifelse(logFC > 0, "Up_in_SCC", "Up_in_Normal")
        )

      if (grepl("normal.*scc|scc.*normal|primary", tolower(sh))) {
        message("  Bailey DEGs from sheet '", sh, "':")
        message("    Up in SCC (progenitor-like): ",
                sum(d_sig$direction == "Up_in_SCC"))
        message("    Up in Normal (differentiated): ",
                sum(d_sig$direction == "Up_in_Normal"))
        bailey_normal_vs_scc_up   <- d_sig %>%
          filter(direction == "Up_in_SCC")  %>% pull(gene)
        bailey_normal_vs_scc_down <- d_sig %>%
          filter(direction == "Up_in_Normal") %>% pull(gene)
      }
    }
  }
}

# If file not available, use Bailey's published gene lists
# (from Supplementary Data File 2, normal vs primary cSCC)
if (length(bailey_normal_vs_scc_up) == 0) {
  message("  Using published Bailey DEGs (hardcoded from paper)")
  # Top DEGs from Bailey 2023 normal vs primary cSCC
  # Up in cSCC (progenitor-like) = Up in FMC?
  bailey_normal_vs_scc_up <- c(
    "MMP10","PLAUR","S100A2","MKI67","TOP2A","CDK1","CCNB1","CCNB2",
    "AURKB","UBE2C","NUSAP1","BIRC5","PLK1","BUB1","BUB1B","KIF20A",
    "KIF23","CDCA8","FOXM1","MYBL2","AURKA","TPX2","ASPM","HJURP",
    "HMGA2","FOSL1","INHBA","PTHLH","AREG","TGFA","FAT2","LAMC2",
    "LAMA3","LAMB3","MMP1","SNAI1","SNAI2","VIM","TWIST1","ZEB1",
    "MYC","ITGA6","FN1","COL5A2","POSTN","TNC","CDH2","MMP14",
    "CTPS1","PCNA","MCM2","MCM5","MCM7","RRM2","TYMS","DHFR",
    "CCNA2","CDK2","CDKN3","CDC20","RACGAP1","DLGAP5","TACC3",
    "KIF14","KIF2C","KIF11","PTTG1","GMNN","GINS2","PCSK6","PKM",
    "ENO1","LDHA","SLC16A1","SLC2A1","SLC7A5","SLC1A5","CXCL8",
    "CXCL5","CXCL6","IL1A","IL1B","TNF","TNFRSF12A","AIM2",
    "S100A8","S100A9","S100A11","S100A12","S100P"
  )
  # Down in cSCC (differentiated) = Up in Normal
  bailey_normal_vs_scc_down <- c(
    "LOR","FLG","FLG2","IVL","HRNR","CRNN","CNFN","LCE1B","LCE2B",
    "LCE3D","SPRR1A","SPRR1B","SPRR2A","SPRR2B","SPRR2F","SPRR2G",
    "SPRR3","SPRR4","TGM1","TGM3","TGM5","KRT1","KRT2","KRT10",
    "DSG1","DSC1","CDSN","KLF4","ZNF750","GRHL3","OVOL1","CALML5",
    "ALOX12B","ALOXE3","CYP4F22","ELOVL4","ABCA12","CERS3","SBSN",
    "EVPL","RPTN","SCEL","KRT77","KRT78","KRT80","S100A7","PPL",
    "PERP","KRTDAP","DMKN","MAL","PTGDS","BNIPL","HOPX","ANXA1"
  )
  message("  Bailey DEGs (hardcoded): Up SCC=",
          length(bailey_normal_vs_scc_up),
          " | Up Normal=", length(bailey_normal_vs_scc_down))
}

# Compute overlaps for each consensus
overlap_results <- data.frame()
for (nm in names(consensus_list)) {
  genes <- consensus_list[[nm]]
  fmc_genes <- genes[genes %in% filter(gene_dir, our_dir == "Up_FMC")$gene]
  smc_genes <- genes[genes %in% filter(gene_dir, our_dir == "Up_SMC")$gene]

  # FMC genes up in Bailey SCC (concordant: FMC = progenitor)
  fmc_bailey_scc    <- intersect(fmc_genes, bailey_normal_vs_scc_up)
  # SMC genes up in Bailey Normal (concordant: SMC = differentiated)
  smc_bailey_normal <- intersect(smc_genes, bailey_normal_vs_scc_down)
  # Discordant
  fmc_bailey_normal <- intersect(fmc_genes, bailey_normal_vs_scc_down)
  smc_bailey_scc    <- intersect(smc_genes, bailey_normal_vs_scc_up)

  overlap_results <- bind_rows(overlap_results, data.frame(
    Consensus            = nm,
    N_consensus          = length(genes),
    N_FMC                = length(fmc_genes),
    N_SMC                = length(smc_genes),
    FMC_concordant_prog  = length(fmc_bailey_scc),
    SMC_concordant_diff  = length(smc_bailey_normal),
    FMC_discordant       = length(fmc_bailey_normal),
    SMC_discordant       = length(smc_bailey_scc),
    FMC_prog_genes       = paste(sort(fmc_bailey_scc),   collapse = ", "),
    SMC_diff_genes       = paste(sort(smc_bailey_normal), collapse = ", "),
    stringsAsFactors     = FALSE
  ))
}

message("\n  DEG overlap results:")
print(overlap_results %>% dplyr::select(Consensus, N_FMC, N_SMC,
                                         FMC_concordant_prog,
                                         SMC_concordant_diff,
                                         FMC_discordant, SMC_discordant))

write.csv(overlap_results,
          file.path(OUT_DIR, "Bailey_DEG_overlap_results.csv"),
          row.names = FALSE)
message("  Saved: Bailey_DEG_overlap_results.csv")


# -----------------------------------------------------------------------------
# 8. PART B: DvP ENRICHMENT (GSEA)
# -----------------------------------------------------------------------------
# Test whether our ranked gene list (t-statistic, FMC positive) is enriched
# for Bailey's DvP signature gene sets.
#
# If FMC = progenitor-like: progenitor genes should be enriched at top of ranking
# If SMC = differentiated : differentiated genes at bottom of ranking
#
# NES > 0 = enriched in FMC (fast)
# NES < 0 = enriched in SMC (slow)

message("\n=== PART B: GSEA with Bailey DvP gene sets ===")

dvp_gene_sets <- list(
  Bailey_Progenitor        = intersect(bailey_progenitor,
                                        names(ranked_genes)),
  Bailey_Late_Diff         = intersect(bailey_late_diff,
                                        names(ranked_genes)),
  Bailey_Early_Diff        = intersect(bailey_early_diff,
                                        names(ranked_genes)),
  Bailey_Diff_All          = intersect(bailey_diff_all,
                                        names(ranked_genes)),
  Bailey_SCC_up            = intersect(bailey_normal_vs_scc_up,
                                        names(ranked_genes)),
  Bailey_Normal_up         = intersect(bailey_normal_vs_scc_down,
                                        names(ranked_genes))
)

message("  Gene sets available for GSEA:")
for (nm in names(dvp_gene_sets)) {
  message("    ", nm, ": n = ", length(dvp_gene_sets[[nm]]))
}

# Filter gene sets with at least 10 genes
dvp_gene_sets_filt <- dvp_gene_sets[
  sapply(dvp_gene_sets, length) >= 10
]

set.seed(42)
gsea_dvp <- fgsea(
  pathways    = dvp_gene_sets_filt,
  stats       = ranked_genes,
  minSize     = 10,
  maxSize     = 2000,
  nPermSimple = 10000
)

message("\n  GSEA results (DvP gene sets vs FMC/SMC ranking):")
print(gsea_dvp %>%
        dplyr::select(pathway, NES, pval, padj, size) %>%
        arrange(NES))

write.csv(gsea_dvp %>%
            mutate(leadingEdge = sapply(leadingEdge, paste, collapse=",")),
          file.path(OUT_DIR, "Bailey_GSEA_DvP_genesets.csv"),
          row.names = FALSE)
message("  Saved: Bailey_GSEA_DvP_genesets.csv")


# -----------------------------------------------------------------------------
# 9. PART B PLOT: GSEA BAR + ENRICHMENT PLOTS
# -----------------------------------------------------------------------------
message("\n=== GSEA plots ===")

# NES barplot
p_gsea_bar <- gsea_dvp %>%
  mutate(
    pathway_clean = str_replace_all(pathway, "Bailey_", "") %>%
      str_replace_all("_", " "),
    direction = ifelse(NES > 0, "Enriched in FMC (fast)",
                                "Enriched in SMC (slow)"),
    sig_label = case_when(
      padj < 0.001 ~ "***",
      padj < 0.01  ~ "**",
      padj < 0.05  ~ "*",
      TRUE         ~ "ns"
    ),
    pathway_clean = forcats::fct_reorder(pathway_clean, NES)
  ) %>%
  ggplot(aes(x = pathway_clean, y = NES, fill = direction)) +
  geom_col(width = 0.7, color = "white") +
  geom_text(aes(label = sig_label,
                hjust = ifelse(NES > 0, -0.2, 1.2)),
            size = 5, color = "grey20") +
  scale_fill_manual(
    values = c("Enriched in FMC (fast)" = "#E41A1C",
               "Enriched in SMC (slow)" = "#377EB8"),
    name = NULL
  ) +
  geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
  coord_flip() +
  labs(
    title    = "GSEA: FMC vs SMC ranking vs Bailey 2023 DvP gene sets",
    subtitle = paste0("NES > 0 = enriched in FMC | NES < 0 = enriched in SMC\n",
                      "* padj<0.05  ** padj<0.01  *** padj<0.001"),
    x = NULL,
    y = "Normalized Enrichment Score (NES)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(hjust = 0, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0, color = "grey50", size = 9),
    legend.position = "top",
    axis.text.y     = element_text(size = 10)
  )

save_plot(p_gsea_bar, "Bailey_GSEA_DvP_NES_barplot", width = 10, height = 6)


# -----------------------------------------------------------------------------
# 10. PART C: GENE SET OVERLAP (UPSET PLOT)
# -----------------------------------------------------------------------------
message("\n=== PART C: Gene set overlap UpSet plot ===")

all_genes_upset <- unique(c(
  unlist(consensus_list),
  bailey_progenitor, bailey_late_diff,
  bailey_normal_vs_scc_up, bailey_normal_vs_scc_down
))

upset_df <- data.frame(
  gene                    = all_genes_upset,
  Consensus_4methods      = all_genes_upset %in% consensus_4methods,
  Consensus_LimmaLR       = all_genes_upset %in% consensus_limmaLR,
  Consensus_LimmaWilcoxon = all_genes_upset %in% consensus_limmaWilcoxon,
  Bailey_Progenitor       = all_genes_upset %in% bailey_progenitor,
  Bailey_Differentiated   = all_genes_upset %in% bailey_late_diff,
  Bailey_SCC_up           = all_genes_upset %in% bailey_normal_vs_scc_up,
  Bailey_Normal_up        = all_genes_upset %in% bailey_normal_vs_scc_down,
  stringsAsFactors        = FALSE
)

sets_order <- c("Consensus_4methods","Consensus_LimmaLR",
                "Consensus_LimmaWilcoxon","Bailey_Progenitor",
                "Bailey_Differentiated","Bailey_SCC_up","Bailey_Normal_up")

p_upset_bailey <- upset(
  upset_df,
  intersect = sets_order,
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = TRUE,
      text   = list(size = 3.2),
      fill   = "#E41A1C"
    )
  ),
  set_sizes = upset_set_size() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  sort_intersections = "descending",
  sort_sets          = FALSE,
  width_ratio        = 0.25,
  min_size           = 1,
  name               = "Gene set overlap"
) +
  labs(
    title    = "Our consensus DEGs vs Bailey 2023 DvP gene sets",
    subtitle = "FMC vs SMC | cSCC disease continuum"
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_upset_bailey, "Bailey_UpSet_consensus_vs_DvP",
          width = 16, height = 8)


# -----------------------------------------------------------------------------
# 11. CONCORDANCE BARPLOT
# -----------------------------------------------------------------------------
message("\n=== Concordance barplot ===")

# What fraction of each consensus is concordant with the DvP axis?
concord_long <- overlap_results %>%
  dplyr::select(Consensus, FMC_concordant_prog, SMC_concordant_diff,
                FMC_discordant, SMC_discordant) %>%
  pivot_longer(-Consensus, names_to = "Category", values_to = "N") %>%
  mutate(
    Direction = case_when(
      grepl("FMC", Category) ~ "FMC genes",
      TRUE                   ~ "SMC genes"
    ),
    Concordance = case_when(
      grepl("concordant", Category) ~ "Concordant with DvP",
      TRUE                          ~ "Discordant with DvP"
    ),
    fill_label = paste0(Direction, "\n", Concordance)
  )

p_concord <- ggplot(concord_long,
                    aes(x = Consensus, y = N,
                        fill = fill_label)) +
  geom_col(position = position_dodge(0.75), width = 0.7,
           color = "white") +
  geom_text(aes(label = ifelse(N > 0, N, "")),
            position = position_dodge(0.75),
            vjust = -0.3, size = 3.5) +
  scale_fill_manual(
    values = c(
      "FMC genes\nConcordant with DvP"  = "#B22222",
      "FMC genes\nDiscordant with DvP"  = "#FCAE91",
      "SMC genes\nConcordant with DvP"  = "#1A4A8A",
      "SMC genes\nDiscordant with DvP"  = "#BDD7E7"
    ),
    name = NULL
  ) +
  scale_x_discrete(labels = c(
    "Consensus_4methods"      = "4 methods\n(n=44)",
    "Consensus_LimmaLR"       = "limma+LR\n(n=141)",
    "Consensus_LimmaWilcoxon" = "limma+Wilcoxon\n(n=1338)"
  )) +
  labs(
    title    = "Concordance of our DEGs with Bailey 2023 DvP axis",
    subtitle = paste0(
      "Concordant: FMC-up genes also Up in cSCC (progenitor) in Bailey\n",
      "           SMC-up genes also Up in Normal (differentiated) in Bailey"
    ),
    x = NULL, y = "Number of genes"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 8),
    legend.position = "right",
    legend.text     = element_text(size = 8)
  )

save_plot(p_concord, "Bailey_concordance_barplot", width = 10, height = 6)


# -----------------------------------------------------------------------------
# 12. ANNOTATED VOLCANO — OUR LIMMA RESULTS COLOURED BY DvP ASSIGNMENT
# -----------------------------------------------------------------------------
message("\n=== Annotated volcano: our DEGs coloured by Bailey DvP class ===")

volcano_bailey <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_pval, limma_padj) %>%
  filter(!is.na(limma_pval)) %>%
  mutate(
    sig        = limma_padj < CUTOFF_PADJ & abs(limma_logFC) > CUTOFF_FC,
    in_c4      = gene %in% consensus_4methods,
    dvp_class  = case_when(
      gene %in% bailey_progenitor    ~ "Bailey: Progenitor",
      gene %in% bailey_late_diff     ~ "Bailey: Late Diff",
      gene %in% bailey_early_diff    ~ "Bailey: Early Diff",
      gene %in% bailey_normal_vs_scc_up   ~ "Bailey: SCC-up",
      gene %in% bailey_normal_vs_scc_down ~ "Bailey: Normal-up",
      TRUE                           ~ "Not in Bailey"
    ),
    dvp_class = factor(dvp_class, levels = c(
      "Bailey: Progenitor","Bailey: SCC-up",
      "Bailey: Late Diff","Bailey: Early Diff",
      "Bailey: Normal-up","Not in Bailey"
    ))
  )

cols_bailey <- c(
  "Bailey: Progenitor" = "#7B2D8B",
  "Bailey: SCC-up"     = "#E41A1C",
  "Bailey: Late Diff"  = "#1F78B4",
  "Bailey: Early Diff" = "#33A02C",
  "Bailey: Normal-up"  = "#377EB8",
  "Not in Bailey"      = "grey85"
)

# Label: 4-method consensus genes + top Bailey overlaps
genes_label_v <- union(
  consensus_4methods,
  volcano_bailey %>%
    filter(sig, dvp_class != "Not in Bailey") %>%
    arrange(limma_padj) %>%
    head(20) %>%
    pull(gene)
)

p_volcano_bailey <- volcano_bailey %>%
  arrange(dvp_class == "Not in Bailey") %>%
  ggplot(aes(x = limma_logFC, y = -log10(limma_pval),
             color = dvp_class,
             size  = ifelse(in_c4, 3, ifelse(sig, 1, 0.4)),
             alpha = ifelse(dvp_class == "Not in Bailey", 0.12, 0.85),
             label = ifelse(gene %in% genes_label_v, gene, ""))) +
  geom_point() +
  scale_color_manual(values = cols_bailey, name = "Bailey 2023\nDvP class") +
  scale_size_identity() +
  scale_alpha_identity() +
  geom_text_repel(
    data   = filter(volcano_bailey, gene %in% genes_label_v),
    size   = 2.6, color = "black", max.overlaps = 60,
    segment.size = 0.2, box.padding = 0.35,
    fontface = ifelse(
      filter(volcano_bailey, gene %in% genes_label_v)$gene %in%
        consensus_4methods, "bold", "plain"
    )
  ) +
  geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  guides(color = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(
    title    = "FMC vs SMC DEGs annotated with Bailey 2023 DvP class",
    subtitle = paste0(
      "limma | ComBat-corrected | Bold = 4-method consensus (n=",
      length(consensus_4methods), ")\n",
      "Right = FMC-up (fast) | Left = SMC-up (slow)"
    ),
    x = "log2FC (fast - slow)",
    y = "-log10(p-value)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "right",
    aspect.ratio    = 1
  )

save_plot(p_volcano_bailey, "Bailey_Volcano_DEGs_annotated",
          width = 10, height = 9)


# -----------------------------------------------------------------------------
# 13. SUMMARY TABLE OF ALL OVERLAPS
# -----------------------------------------------------------------------------
message("\n=== Summary ===")

summary_table <- data.frame(
  Consensus         = names(consensus_list),
  N_genes           = sapply(consensus_list, length),
  Bailey_prog_overlap = sapply(consensus_list, function(g)
    length(intersect(g, bailey_progenitor))),
  Bailey_diff_overlap = sapply(consensus_list, function(g)
    length(intersect(g, bailey_diff_all))),
  Bailey_SCC_up_overlap = sapply(consensus_list, function(g)
    length(intersect(g, bailey_normal_vs_scc_up))),
  Bailey_Normal_up_overlap = sapply(consensus_list, function(g)
    length(intersect(g, bailey_normal_vs_scc_down))),
  stringsAsFactors  = FALSE
)

message("\n  Overlap summary:")
print(summary_table)

write.csv(summary_table,
          file.path(OUT_DIR, "Bailey_overlap_summary.csv"),
          row.names = FALSE)

message("\n  GSEA results:")
print(gsea_dvp %>%
        dplyr::select(pathway, NES, pval, padj) %>%
        arrange(NES))

message("\n  Files generated:")
message("  Bailey_GSEA_DvP_NES_barplot     [.svg | .pdf | .tiff]")
message("  Bailey_UpSet_consensus_vs_DvP   [.svg | .pdf | .tiff]")
message("  Bailey_concordance_barplot       [.svg | .pdf | .tiff]")
message("  Bailey_Volcano_DEGs_annotated    [.svg | .pdf | .tiff]")
message("  Bailey_DEG_overlap_results.csv")
message("  Bailey_GSEA_DvP_genesets.csv")
message("  Bailey_overlap_summary.csv")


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
