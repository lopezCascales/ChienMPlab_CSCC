# =============================================================================
# Script 08: CSCC scRNA-seq — Comparison with External Datasets
#            Bailey 2023 | Immune signatures | Differentiation/Progenitor
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : Output from Script 03 — CSCC_6pat_MT10_DEG_v5.rds
# -----------------------------------------------------------------------------
#
# BIOLOGICAL CONTEXT
# ------------------
# Validation of our DEGs against published external datasets contextualises
# our findings within the broader cSCC literature. We compare our three
# consensus gene sets (4-method, limma∩LR, limma∩Wilcoxon) against:
#
#   1. Bailey et al. 2023 (Nat Commun) — DEGs from fast vs slow migrating
#      cSCC cells. Direct biological comparator to our study.
#      Reference: Bailey P et al. Nat Commun. 2023;14:5719.
#                 doi:10.1038/s41467-023-41424-5
#
#   2. Immune cell signatures (LM22/CIBERSORT) — canonical immune cell
#      marker genes. Identifies immune contamination or immune-like
#      transcriptional programmes in our tumour cells.
#      Reference: Newman AM et al. Nat Methods. 2015;12(5):453-457.
#                 doi:10.1038/nmeth.3337
#
#   3. Keratinocyte differentiation and progenitor gene sets — canonical
#      epidermal differentiation markers and basal/stem cell genes.
#      Contextualises FMC/SMC biology within cSCC differentiation state.
#
# ANALYTICAL STRATEGY
# -------------------
# For each external dataset:
#   (a) Compute gene overlap with each of the 3 consensus sets
#   (b) UpSet plot showing intersections
#   (c) Directional concordance: do our DEGs go the same way as Bailey?
#   (d) Annotated volcano coloured by external annotation category
#   (e) Heatmap of overlapping genes
#   (f) CSV tables of all overlaps
#
# THREE CONSENSUS SETS USED THROUGHOUT
# --------------------------------------
#   Consensus_4methods      : limma ∩ Wilcoxon ∩ LR ∩ LSVC  (n=44)
#   Consensus_LimmaLR       : limma ∩ LR
#   Consensus_LimmaWilcoxon : limma ∩ Wilcoxon
# =============================================================================


# -----------------------------------------------------------------------------
# 0. ENVIRONMENT CHECK
# -----------------------------------------------------------------------------
message("Seurat version : ", packageVersion("Seurat"))
message("R version      : ", R.version$version.string)


# -----------------------------------------------------------------------------
# 1. LIBRARIES

# =============================================================================
# TIMER — start
# =============================================================================
.script_start_time <- proc.time()
message(sprintf("\n[TIMER] Script started: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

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
library(forcats)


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

INPUT_RDS <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")

CUTOFF_PADJ <- 0.05
CUTOFF_FC   <- log2(1.1)


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT AND DEG RESULTS
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object and DEG results ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 03 first.")
}

sObj            <- readRDS(INPUT_RDS)
scores_combined <- sObj@misc$scores_combined

message("  Cells: ", ncol(sObj))

# Recover limma results
limma_res <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_t, limma_pval, limma_padj)


# -----------------------------------------------------------------------------
# 4. DEFINE THREE CONSENSUS GENE SETS
# -----------------------------------------------------------------------------
message("\n=== Defining three consensus gene sets ===")

consensus_4methods <- sObj@misc$DEG_consensus

sig_limma  <- scores_combined %>%
  filter(limma_padj  < CUTOFF_PADJ,
         abs(limma_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_lr <- scores_combined %>%
  filter(LR_selected == TRUE) %>%
  pull(gene) %>% unique()

sig_wilcox <- scores_combined %>%
  filter(wilcox_padj < CUTOFF_PADJ,
         abs(wilcox_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

consensus_limmaLR       <- intersect(sig_limma, sig_lr)
consensus_limmaWilcoxon <- intersect(sig_limma, sig_wilcox)

consensus_list <- list(
  Consensus_4methods      = consensus_4methods,
  Consensus_LimmaLR       = consensus_limmaLR,
  Consensus_LimmaWilcoxon = consensus_limmaWilcoxon
)

message("  Consensus_4methods       : n = ", length(consensus_4methods))
message("  Consensus_LimmaLR        : n = ", length(consensus_limmaLR))
message("  Consensus_LimmaWilcoxon  : n = ", length(consensus_limmaWilcoxon))


# -----------------------------------------------------------------------------
# 5. EXTERNAL GENE LISTS
# -----------------------------------------------------------------------------

# ---- 5A. Bailey et al. 2023 (Nat Commun) ----
# DEGs between fast and slow migrating cSCC cells.
# Reference: Bailey P et al. Nat Commun. 2023;14:5719.
#            doi:10.1038/s41467-023-41424-5

message("\n=== Loading external gene lists ===")

bailey_all <- c(
  "MMP10","UPP1","IL24","SPRR3","S100A12","EIF4EBP1","SH2D5","DEFB4A",
  "SPRR2F","IL36A","APOBEC3A","CARHSP1","TLDC1","HMGA2","STRIP2","ULBP2",
  "CXCL8","KRT24","PTHLH","DSC2","FBLIM1","ARTN","AKR1B15","MMP1","CLDN17",
  "LINC00707","SPINK6","S100A2","MDFI","CTPS1","CYP27B1","GSTP1","HEPHL1",
  "SPOCD1","S100A11","ENO1","PTTG1","CDH3","RHCG","CDKN2A","MYO1B","MISP",
  "TNFRSF21","MMP13","SPRR2C","SERPINB1","LINC01559","HDAC1","AUNIP","HTR7",
  "CNGB1","CXCL6","LRRC59","TMPRSS11D","CXCL5","LAMC2","PLAU","ACVR2A",
  "ANXA1","MYBL2","PKM","PSMB2","MAGEA4","TMPRSS11A","ENKUR","PNP","PRKCQ",
  "LONRF1","TDO2","AIM2","CFL1","NCAPH","HN1","BIRC5","PLK1","MB21D1",
  "RAB31","GJB6","CDC20","FOXM1","AURKA","DFNA5","TNFRSF12A","BNC1",
  "KPNA2","SLC16A1","KIF4A","CDCA5","PLAUR","FSCN1","SLPI","KIAA0101",
  "CXCL11","KIF2C","SKA1","USP43","PRR11","TACC3","CCNB1","CXCL10",
  "KIF23","GJB2","BUB1","FEN1","CEP55","TREM1","EREG","RRM2","UBE2C",
  "MELK","CDCA8","ZWINT","CDKN3","NDC80","TTK","CENPE","CENPF","MKI67",
  "TOP2A","GTSE1","NUSAP1","KIF11","KIF20A","KIFC1","DEPDC1B","HJURP",
  "CKAP2L","KIF14","SPAG5","AURKB","DLGAP5","CDK1","MAD2L1","CDCA2",
  "PRC1","RACGAP1","TROAP","NCAPG","SKA3","TICRR","BUB1B","CCNB2",
  "DIAPH3","ANLN","PBK","ECT2","GINS2","SPC25","WDHD1","HMMR"
)

# Direction in Bailey: up in fast (FMC) or up in slow (SMC)
bailey_up_fast <- c(
  "MMP10","UPP1","IL24","SPRR3","S100A12","SH2D5","DEFB4A","SPRR2F","IL36A",
  "APOBEC3A","HMGA2","ULBP2","CXCL8","KRT24","PTHLH","DSC2","FBLIM1","ARTN",
  "AKR1B15","MMP1","CLDN17","SPINK6","S100A2","MDFI","CYP27B1","HEPHL1",
  "SPOCD1","S100A11","ENO1","PTTG1","CDH3","RHCG","CDKN2A","MYO1B","MISP",
  "MMP13","SPRR2C","SERPINB1","CXCL6","TMPRSS11D","CXCL5","LAMC2","PLAU",
  "ANXA1","MYBL2","PKM","MAGEA4","TMPRSS11A","ENKUR","TDO2","AIM2","CFL1",
  "NCAPH","HN1","BIRC5","PLK1","FOXM1","AURKA","KPNA2","KIF4A","CDCA5",
  "PLAUR","FSCN1","SLPI","CXCL11","KIF2C","SKA1","PRR11","TACC3","CCNB1",
  "CXCL10","KIF23","GJB2","BUB1","FEN1","CEP55","RRM2","UBE2C","MELK",
  "CDCA8","ZWINT","CDKN3","NDC80","TTK","CENPE","CENPF","MKI67","TOP2A",
  "GTSE1","NUSAP1","KIF11","KIF20A","KIFC1","HJURP","CKAP2L","KIF14",
  "SPAG5","AURKB","DLGAP5","CDK1","MAD2L1","CDCA2","PRC1","RACGAP1",
  "TROAP","NCAPG","SKA3","BUB1B","CCNB2","DIAPH3","ANLN","PBK","ECT2",
  "SPC25","HMMR"
)

bailey_up_slow <- c(
  "ACVR2A","LONRF1","ABCA10","ZNF273","WDFY3-AS2","ABCA6",
  "C1QTNF7","CEP126","SYNE1","RHOT1","SESN1","GATA3","NFIB","LRP4","PDK4",
  "PAMR1","NPY1R","PHYHIP","CNTN2","SOX5","RGS22","ALDH3A2","KCNT2","BTC",
  "SUSD2","NOVA1","ZNF331","PGRMC2","PLEKHH2","MITF","BCL2",
  "MBTD1","EZH1","GATM","SLC2A9","DKK2","GAN","TMEM99","RAB3B",
  "SORBS1","CNTNAP3","SCN7A","KCNA6","GREM2","CCDC39","DCLK1",
  "NR4A2","ZNF43","LEPR","PARD3B","CCDC80","CNFN","ROPN1B"
)

message("  Bailey et al. 2023: ", length(bailey_all), " total DEGs")
message("    Up in fast (FMC): ", length(bailey_up_fast))
message("    Up in slow (SMC): ", length(bailey_up_slow))


# ---- 5B. Immune cell signatures (LM22 / CIBERSORT) ----
# Reference: Newman AM et al. Nat Methods. 2015;12(5):453-457.
#            doi:10.1038/nmeth.3337

immune_signatures <- list(
  B_cells_naive      = c("CD19","MS4A1","CD79A","CD79B","IGHM","IGHD",
                          "FCER2","IL4R","IGHG1"),
  B_cells_memory     = c("CD19","MS4A1","CD79A","CD27","CD38","IGHG1",
                          "IGHG2","IGHG3","IGHG4","IGHA1","IGHA2"),
  Plasma_cells       = c("IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGHA2",
                          "MZB1","SDC1","JCHAIN","XBP1","IRF4","PRDM1"),
  T_CD8              = c("CD8A","CD8B","GZMB","GZMH","GZMK","PRF1","NKG7",
                          "EOMES","TBX21","IFNG","TIGIT","LAG3","HAVCR2","PDCD1"),
  T_CD4_naive        = c("CD4","CCR7","SELL","TCF7","LEF1","IL7R","S1PR1"),
  T_CD4_memory       = c("CD4","IL7R","S100A4","CD40LG","ICOS","CTLA4","IL2RA"),
  T_follicular       = c("CD4","CXCR5","ICOS","BCL6","PDCD1","IL21","ASCL2","TOX2"),
  T_regulatory       = c("FOXP3","IL2RA","CTLA4","IKZF2","TNFRSF18","IL10","TGFB1"),
  T_gamma_delta      = c("TRDC","TRDV1","TRDV2","TRGC1","TRGC2","KLRB1","KLRD1"),
  NK_cells_resting   = c("GNLY","NKG7","KLRD1","KLRB1","KLRC1","NCAM1",
                          "FCGR3A","XCL1","XCL2"),
  NK_cells_active    = c("GNLY","NKG7","PRF1","GZMB","IFNG","FCGR3A",
                          "KLRD1","FGFBP2"),
  Monocytes          = c("CD14","LYZ","S100A8","S100A9","S100A12","FCN1",
                          "VCAN","CD300E","CSF3R"),
  Macrophage_M0      = c("CD68","MRC1","MSR1","CD163","CSF1R","ADGRE1",
                          "ITGAM","ITGAX"),
  Macrophage_M1      = c("CD68","CD80","CD86","FCGR1A","CXCL9","CXCL10",
                          "CXCL11","IL6","TNF","IL1B","NOS2"),
  Macrophage_M2      = c("CD163","MRC1","TGFB1","IL10","ARG1","PPARG",
                          "PDCD1LG2","CD274","CCL18"),
  Dendritic_resting  = c("ITGAX","ITGAM","HLA-DRA","HLA-DRB1","CD1C",
                          "CLEC10A","FLT3","IRF4","BATF3"),
  Dendritic_active   = c("ITGAX","CD83","CD80","CD86","CCR7","LAMP3",
                          "CXCL9","CXCL10","IL12A"),
  Mast_cells         = c("KIT","CPA3","TPSAB1","TPSB2","HPGD","SLC18A2",
                          "MS4A2","FCER1A"),
  Eosinophils        = c("SIGLEC8","IL5RA","CCR3","PTGDR","CLC","RNASE3","EPX"),
  Neutrophils        = c("FCGR3B","CSF3R","CXCR2","S100A8","S100A9","MPO",
                          "ELANE","PRTN3")
)

all_immune_genes <- unique(unlist(immune_signatures))
message("  Immune signatures: ", length(immune_signatures),
        " cell types | ", length(all_immune_genes), " unique genes")


# ---- 5C. Keratinocyte differentiation and progenitor genes ----

differentiation_genes <- c(
  # Terminal differentiation / cornification
  "KRT1","KRT2","KRT10","KRT11","KRT28","KRT31","KRT32","KRT33A","KRT33B",
  "KRT35","KRT38","KRT71","KRT72","KRT73","KRT74","KRT75","KRT79","KRT82",
  "KRT83","KRT85","KRT86",
  # Epidermal barrier / cornification envelope
  "LOR","FLG","FLG2","HRNR","SPRR1A","SPRR1B","SPRR2A","SPRR2B","SPRR2C",
  "SPRR2D","SPRR2E","SPRR2F","SPRR2G","SPRR3","SPRR4","IVL","LCE1B","LCE1C",
  "LCE1D","LCE1E","LCE2B","LCE3A","LCE3C","LCE3D","LCE3E","LCE4A","LCE5A",
  "CRNN","TGM1","TGM3","TGM5","DSG1","DSC1","CDSN",
  # Lipid metabolism barrier
  "ALOX12","ALOX12B","ALOXE3","CYP4F2","CYP4F8","ELOVL3","ELOVL4","ELOVL6",
  # Epidermal differentiation markers
  "CALML5","S100A7","S100A7A","S100A8","S100A9","S100A11","S100A14","S100P",
  # Transcription factors — differentiation
  "KLF4","OVOL1","GRHL1","GRHL3","ZNF750","NOTCH1","NOTCH2"
)

progenitor_genes <- c(
  # Basal / stem keratinocytes
  "KRT5","KRT14","KRT15","KRT17","KRT6A","KRT6B","KRT6C","TP63","ITGA6",
  "ITGB1","ITGB4","COL17A1","LAMB3","LAMC2","LAMA3","CDH3","EPCAM","TACSTD2",
  # Proliferation
  "MKI67","TOP2A","PCNA","MCM2","MCM4","MCM5","MCM6","MCM7","CCND1","CCNE1",
  "CCNB1","CCNB2","CDK1","CDK4","CDK6","CDKN2A","RB1","E2F1","E2F3",
  # Stem cell signalling
  "EGFR","ERBB2","FGFR1","FGFR2","FGFR3","MET","AXL","SOX2","NANOG",
  "POU5F1","BMI1","EZH2","ALDH1A3","PROM1","CD44","CD24",
  # Migration / invasion
  "VIM","SNAI1","SNAI2","ZEB1","ZEB2","TWIST1","CDH2","FN1","MMP2",
  "MMP9","SERPINE1","PLAUR","ITGA2","ITGA3","FERMT1"
)

message("  Differentiation genes: ", length(differentiation_genes))
message("  Progenitor genes     : ", length(progenitor_genes))


# -----------------------------------------------------------------------------
# 6. OVERLAP ANALYSIS — ALL THREE CONSENSUS VS ALL EXTERNAL LISTS
# -----------------------------------------------------------------------------
message("\n=== Computing overlaps ===")

# Build comprehensive overlap table
overlap_table <- data.frame()

for (nm in names(consensus_list)) {
  genes <- consensus_list[[nm]]

  row <- data.frame(
    Consensus      = nm,
    N_consensus    = length(genes),
    # Bailey
    Bailey_all     = length(intersect(genes, bailey_all)),
    Bailey_up_FMC  = length(intersect(
      genes[genes %in% filter(scores_combined, limma_logFC > 0)$gene],
      bailey_up_fast)),
    Bailey_up_SMC  = length(intersect(
      genes[genes %in% filter(scores_combined, limma_logFC < 0)$gene],
      bailey_up_slow)),
    # Immune
    Immune_total   = length(intersect(genes, all_immune_genes)),
    # Differentiation / Progenitor
    Diff_genes     = length(intersect(genes, differentiation_genes)),
    Prog_genes     = length(intersect(genes, progenitor_genes)),
    stringsAsFactors = FALSE
  )
  overlap_table <- bind_rows(overlap_table, row)
}

message("\n  Overlap summary table:")
print(overlap_table)

write.csv(overlap_table,
          file.path(OUT_DIR, "ExtComp_overlap_summary.csv"),
          row.names = FALSE)
message("  Saved: ExtComp_overlap_summary.csv")


# -----------------------------------------------------------------------------
# 7. DETAILED GENE TABLES PER CONSENSUS × BAILEY
# -----------------------------------------------------------------------------
message("\n=== Detailed Bailey overlap tables ===")

for (nm in names(consensus_list)) {
  genes <- consensus_list[[nm]]

  tbl <- scores_combined %>%
    filter(gene %in% intersect(genes, bailey_all)) %>%
    mutate(
      in_bailey_up_FMC  = gene %in% bailey_up_fast,
      in_bailey_up_SMC  = gene %in% bailey_up_slow,
      our_direction     = ifelse(limma_logFC > 0, "Up in FMC", "Up in SMC"),
      concordant        = (limma_logFC > 0 & gene %in% bailey_up_fast) |
                          (limma_logFC < 0 & gene %in% bailey_up_slow)
    ) %>%
    dplyr::select(gene, limma_logFC, limma_padj, our_direction,
                  in_bailey_up_FMC, in_bailey_up_SMC, concordant,
                  mean_rank)

  write.csv(tbl,
            file.path(OUT_DIR, paste0("ExtComp_Bailey_", nm, ".csv")),
            row.names = FALSE)
  message("  ", nm, " ∩ Bailey: n=", nrow(tbl),
          " | concordant=", sum(tbl$concordant, na.rm = TRUE))
}


# -----------------------------------------------------------------------------
# 8. UPSET PLOT — THREE CONSENSUS vs BAILEY vs IMMUNE vs DIFF/PROG
# -----------------------------------------------------------------------------
message("\n=== UpSet plot — consensus vs external lists ===")

all_genes_upset <- unique(c(
  unlist(consensus_list), bailey_all,
  all_immune_genes, differentiation_genes, progenitor_genes
))

upset_ext_df <- data.frame(
  gene                    = all_genes_upset,
  Consensus_4methods      = all_genes_upset %in% consensus_4methods,
  Consensus_LimmaLR       = all_genes_upset %in% consensus_limmaLR,
  Consensus_LimmaWilcoxon = all_genes_upset %in% consensus_limmaWilcoxon,
  Bailey_2023             = all_genes_upset %in% bailey_all,
  Immune                  = all_genes_upset %in% all_immune_genes,
  Differentiation         = all_genes_upset %in% differentiation_genes,
  Progenitor              = all_genes_upset %in% progenitor_genes,
  stringsAsFactors        = FALSE
)

sets_upset <- c("Consensus_4methods","Consensus_LimmaLR",
                "Consensus_LimmaWilcoxon","Bailey_2023",
                "Immune","Differentiation","Progenitor")

p_upset_ext <- upset(
  upset_ext_df,
  intersect = sets_upset,
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = TRUE,
      text   = list(size = 3),
      fill   = "#7B2D8B"
    )
  ),
  set_sizes = (
    upset_set_size(
      geom = geom_bar(fill = "#377EB8", width = 0.6),
      filter_intersections = FALSE
    )
  ),
  sort_intersections = "descending",
  sort_sets          = FALSE,
  width_ratio        = 0.2,
  min_size           = 1,
  name               = "Gene overlap"
) +
  labs(
    title    = "Consensus DEGs vs external datasets",
    subtitle = "Bailey 2023 | Immune signatures | Differentiation | Progenitor"
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_upset_ext, "ExtComp_UpSet_all",
          width = 16, height = 8)


# -----------------------------------------------------------------------------
# 9. DIRECTIONAL CONCORDANCE WITH BAILEY — BAR CHART
# -----------------------------------------------------------------------------
# For each consensus, what fraction of overlapping genes go the same
# direction in our study as in Bailey et al.?

message("\n=== Directional concordance with Bailey ===")

concordance_df <- data.frame()

for (nm in names(consensus_list)) {
  genes  <- consensus_list[[nm]]
  in_bailey <- intersect(genes, bailey_all)

  if (length(in_bailey) == 0) next

  dir_ours <- scores_combined %>%
    filter(gene %in% in_bailey) %>%
    mutate(
      our_dir    = ifelse(limma_logFC > 0, "Up FMC", "Up SMC"),
      bailey_dir = case_when(
        gene %in% bailey_up_fast ~ "Up FMC",
        gene %in% bailey_up_slow ~ "Up SMC",
        TRUE                     ~ "Unknown"
      ),
      concordant = our_dir == bailey_dir & bailey_dir != "Unknown"
    )

  concordance_df <- bind_rows(concordance_df, data.frame(
    Consensus    = nm,
    N_overlap    = length(in_bailey),
    N_concordant = sum(dir_ours$concordant),
    Pct_concordant = round(100 * mean(dir_ours$concordant), 1)
  ))
}

message("\n  Directional concordance:")
print(concordance_df)

# Barplot
p_concordance <- concordance_df %>%
  mutate(Consensus = str_replace_all(Consensus, "_", "\n")) %>%
  ggplot(aes(x = Consensus, y = Pct_concordant, fill = Consensus)) +
  geom_col(width = 0.6, color = "white") +
  geom_text(aes(label = paste0(Pct_concordant, "%\n(n=", N_concordant,
                               "/", N_overlap, ")")),
            vjust = -0.3, size = 3.5) +
  scale_fill_manual(values = c(
    "Consensus\n4methods"      = "#E41A1C",
    "Consensus\nLimmaLR"       = "#FF7F00",
    "Consensus\nLimmaWilcoxon" = "#377EB8"
  ), guide = "none") +
  scale_y_continuous(limits = c(0, 115), expand = c(0, 0)) +
  geom_hline(yintercept = 50, linetype = "dashed",
             color = "grey50", linewidth = 0.4) +
  labs(
    title    = "Directional concordance with Bailey et al. 2023",
    subtitle = "% of overlapping genes with same direction (FMC↑ or SMC↑)",
    x = NULL, y = "Concordant genes (%)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_concordance, "ExtComp_Bailey_directional_concordance",
          width = 7, height = 5)


# -----------------------------------------------------------------------------
# 10. ANNOTATED VOLCANO — COLOURED BY EXTERNAL ANNOTATION
# -----------------------------------------------------------------------------
# Priority of annotation layers:
#   1. Consensus_4methods + Bailey (both) — highest priority
#   2. Consensus_4methods only
#   3. Bailey 2023 only
#   4. Immune signature
#   5. Differentiation genes
#   6. Progenitor genes
#   7. Other significant
#   8. NS

message("\n=== Annotated volcano ===")

volcano_ext <- limma_res %>%
  mutate(
    sig        = limma_padj < CUTOFF_PADJ & abs(limma_logFC) > CUTOFF_FC,
    in_c4      = gene %in% consensus_4methods,
    in_clr     = gene %in% consensus_limmaLR,
    in_cwcx    = gene %in% consensus_limmaWilcoxon,
    in_bailey  = gene %in% bailey_all,
    in_immune  = gene %in% all_immune_genes,
    in_diff    = gene %in% differentiation_genes,
    in_prog    = gene %in% progenitor_genes,
    category   = case_when(
      in_c4 & in_bailey              ~ "Consensus_4m + Bailey",
      in_c4                          ~ "Consensus_4methods",
      in_clr & in_bailey             ~ "Consensus_LimmaLR + Bailey",
      in_clr                         ~ "Consensus_LimmaLR",
      in_cwcx & in_bailey            ~ "Consensus_LimmaWCX + Bailey",
      in_cwcx                        ~ "Consensus_LimmaWilcoxon",
      in_bailey                      ~ "Bailey 2023",
      in_immune                      ~ "Immune signature",
      in_diff                        ~ "Differentiation",
      in_prog                        ~ "Progenitor",
      sig                            ~ "Significant",
      TRUE                           ~ "NS"
    ),
    category = factor(category, levels = c(
      "Consensus_4m + Bailey",
      "Consensus_4methods",
      "Consensus_LimmaLR + Bailey",
      "Consensus_LimmaLR",
      "Consensus_LimmaWCX + Bailey",
      "Consensus_LimmaWilcoxon",
      "Bailey 2023",
      "Immune signature",
      "Differentiation",
      "Progenitor",
      "Significant",
      "NS"
    ))
  )

cols_ext <- c(
  "Consensus_4m + Bailey"        = "#7B2D8B",
  "Consensus_4methods"           = "#E41A1C",
  "Consensus_LimmaLR + Bailey"   = "#D95F02",
  "Consensus_LimmaLR"            = "#FF7F00",
  "Consensus_LimmaWCX + Bailey"  = "#1A4A8A",
  "Consensus_LimmaWilcoxon"      = "#377EB8",
  "Bailey 2023"                  = "#F0A500",
  "Immune signature"             = "#4DAF4A",
  "Differentiation"              = "#984EA3",
  "Progenitor"                   = "#A65628",
  "Significant"                  = "grey55",
  "NS"                           = "grey85"
)

size_ext <- c(
  "Consensus_4m + Bailey"        = 3.5,
  "Consensus_4methods"           = 3.0,
  "Consensus_LimmaLR + Bailey"   = 2.5,
  "Consensus_LimmaLR"            = 2.0,
  "Consensus_LimmaWCX + Bailey"  = 2.5,
  "Consensus_LimmaWilcoxon"      = 2.0,
  "Bailey 2023"                  = 1.8,
  "Immune signature"             = 1.5,
  "Differentiation"              = 1.5,
  "Progenitor"                   = 1.5,
  "Significant"                  = 0.8,
  "NS"                           = 0.4
)

alpha_ext <- c(
  "Consensus_4m + Bailey"        = 1.0,
  "Consensus_4methods"           = 0.95,
  "Consensus_LimmaLR + Bailey"   = 0.9,
  "Consensus_LimmaLR"            = 0.85,
  "Consensus_LimmaWCX + Bailey"  = 0.9,
  "Consensus_LimmaWilcoxon"      = 0.85,
  "Bailey 2023"                  = 0.8,
  "Immune signature"             = 0.7,
  "Differentiation"              = 0.7,
  "Progenitor"                   = 0.7,
  "Significant"                  = 0.35,
  "NS"                           = 0.15
)

# Labels: consensus genes + top Bailey overlaps
genes_label_ext <- union(
  consensus_4methods,
  volcano_ext %>%
    filter(in_bailey, sig) %>%
    arrange(limma_padj) %>%
    head(20) %>%
    pull(gene)
)

p_volcano_ext <- volcano_ext %>%
  arrange(desc(as.integer(category))) %>%   # NS at bottom
  ggplot(aes(x     = limma_logFC,
             y     = -log10(limma_pval),
             color = category,
             size  = category,
             alpha = category,
             label = ifelse(gene %in% genes_label_ext, gene, ""))) +
  geom_point() +
  scale_color_manual(values = cols_ext, name = NULL) +
  scale_size_manual( values = size_ext, guide = "none") +
  scale_alpha_manual(values = alpha_ext, guide = "none") +
  geom_text_repel(
    data              = filter(volcano_ext, gene %in% genes_label_ext),
    size              = 2.5,
    color             = "black",
    max.overlaps      = 60,
    segment.size      = 0.2,
    segment.color     = "grey55",
    box.padding       = 0.4,
    min.segment.length = 0.1,
    force             = 2,
    fontface = ifelse(
      filter(volcano_ext, gene %in% genes_label_ext)$gene %in%
        consensus_4methods, "bold", "plain"
    )
  ) +
  geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1),
    ncol = 1
  )) +
  labs(
    title    = "FMC vs SMC — External dataset annotation",
    subtitle = paste0("limma | ComBat-corrected | padj<0.05, |log2FC|>log2(1.1)\n",
                      "Bold = Consensus_4methods (n=", length(consensus_4methods), ")"),
    x = "log2FC (fast − slow)",
    y = "-log10(p-value)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "right",
    legend.text     = element_text(size = 8),
    legend.key.size = unit(0.4, "cm"),
    aspect.ratio    = 1
  )

save_plot(p_volcano_ext, "ExtComp_Volcano_annotated",
          width = 11, height = 10)


# -----------------------------------------------------------------------------
# 11. HEATMAP — GENES IN BAILEY OVERLAP (4-method consensus)
# -----------------------------------------------------------------------------
message("\n=== Heatmap — Bailey overlap genes ===")

DefaultAssay(sObj) <- "RNA"
expr_norm <- as.matrix(GetAssayData(sObj, assay = "RNA", layer = "data"))

# Use 4-method consensus genes present in Bailey (most specific)
genes_bailey_hm <- intersect(
  intersect(consensus_4methods, bailey_all),
  rownames(expr_norm)
)

# If fewer than 3, fall back to LimmaLR consensus
if (length(genes_bailey_hm) < 3) {
  message("  < 3 genes in 4-method ∩ Bailey — falling back to LimmaLR ∩ Bailey")
  genes_bailey_hm <- intersect(
    intersect(consensus_limmaLR, bailey_all),
    rownames(expr_norm)
  )
}

message("  Genes in heatmap: ", length(genes_bailey_hm))

if (length(genes_bailey_hm) >= 3) {

  mat_hm    <- expr_norm[genes_bailey_hm, ]
  mat_hm_sc <- t(scale(t(mat_hm)))
  cap        <- quantile(abs(mat_hm_sc), 0.99, na.rm = TRUE)
  mat_hm_sc[mat_hm_sc >  cap] <-  cap
  mat_hm_sc[mat_hm_sc < -cap] <- -cap

  # Row annotation
  row_ann_df <- data.frame(
    gene      = genes_bailey_hm,
    Our_dir   = ifelse(
      scores_combined$limma_logFC[match(genes_bailey_hm,
                                         scores_combined$gene)] > 0,
      "Up FMC", "Up SMC"),
    Bailey_dir = case_when(
      genes_bailey_hm %in% bailey_up_fast ~ "Up FMC (Bailey)",
      genes_bailey_hm %in% bailey_up_slow ~ "Up SMC (Bailey)",
      TRUE                                ~ "Unknown"
    ),
    row.names = genes_bailey_hm
  )

  row_ann <- rowAnnotation(
    Our_dir    = row_ann_df$Our_dir,
    Bailey_dir = row_ann_df$Bailey_dir,
    col = list(
      Our_dir    = c("Up FMC" = "#E41A1C", "Up SMC" = "#377EB8"),
      Bailey_dir = c("Up FMC (Bailey)" = "#FCAE91",
                     "Up SMC (Bailey)" = "#BDD7E7",
                     "Unknown"         = "grey80")
    ),
    annotation_name_gp = gpar(fontsize = 9)
  )

  ann_treatment <- factor(sObj$treatment, levels = c("fast","slow"))
  ann_patient   <- factor(sObj$patient)
  n_pat         <- length(levels(ann_patient))
  col_fun       <- colorRamp2(c(-cap, 0, cap), c("#1A4A8A","white","#B22222"))

  hm_bailey <- Heatmap(
    mat_hm_sc,
    name                  = "Z-score",
    col                   = col_fun,
    column_split          = ann_treatment,
    cluster_columns       = TRUE,
    cluster_column_slices = TRUE,
    show_column_dend      = FALSE,
    show_column_names     = FALSE,
    column_title_gp       = gpar(fontsize = 11, fontface = "bold"),
    column_gap            = unit(3, "mm"),
    cluster_rows          = TRUE,
    show_row_dend         = FALSE,
    row_names_gp          = gpar(fontsize = 8),
    right_annotation      = row_ann,
    top_annotation = HeatmapAnnotation(
      Treatment = ann_treatment,
      Patient   = ann_patient,
      col = list(
        Treatment = c("fast" = "#E41A1C", "slow" = "#377EB8"),
        Patient   = setNames(
          colorRampPalette(brewer.pal(8,"Dark2"))(n_pat),
          levels(ann_patient)
        )
      ),
      annotation_name_gp = gpar(fontsize = 9)
    )
  )

  save_base_plot_smb(
    draw(hm_bailey,
         column_title = paste0(
           "Consensus DEGs ∩ Bailey et al. 2023 — FMC vs SMC\n",
           "(n=", length(genes_bailey_hm), " genes)"
         )),
    "ExtComp_Heatmap_Bailey_overlap",
    out_dir = OUT_DIR, width = 14, height = max(6, length(genes_bailey_hm) * 0.35 + 4)
  )
}


# -----------------------------------------------------------------------------
# 12. IMMUNE SIGNATURE OVERLAP — BARPLOT PER CELL TYPE
# -----------------------------------------------------------------------------
message("\n=== Immune signature overlap barplot ===")

# For each consensus, compute overlap per immune cell type
immune_overlap_list <- list()

for (nm in names(consensus_list)) {
  genes <- consensus_list[[nm]]
  df <- data.frame(
    cell_type = names(immune_signatures),
    n_overlap = sapply(immune_signatures, function(sig) length(intersect(genes, sig))),
    consensus = nm,
    stringsAsFactors = FALSE
  ) %>% filter(n_overlap > 0)
  immune_overlap_list[[nm]] <- df
}

immune_overlap_all <- bind_rows(immune_overlap_list)

if (nrow(immune_overlap_all) > 0) {
  p_immune <- immune_overlap_all %>%
    mutate(cell_type = fct_reorder(cell_type, n_overlap, sum)) %>%
    ggplot(aes(x = n_overlap, y = cell_type, fill = consensus)) +
    geom_col(position = position_dodge(0.8), width = 0.7) +
    scale_fill_manual(
      values = c(
        "Consensus_4methods"      = "#E41A1C",
        "Consensus_LimmaLR"       = "#FF7F00",
        "Consensus_LimmaWilcoxon" = "#377EB8"
      ),
      name = NULL
    ) +
    labs(
      title    = "Immune cell signature overlap",
      subtitle = "Number of consensus DEGs in each LM22/CIBERSORT signature",
      x = "Number of overlapping genes", y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title    = element_text(hjust = 0, face = "bold"),
      plot.subtitle = element_text(hjust = 0, color = "grey50", size = 9),
      legend.position = "top"
    )

  save_plot(p_immune, "ExtComp_Immune_overlap_barplot",
            width = 9, height = 6)
}


# -----------------------------------------------------------------------------
# 13. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("\n  Overlap summary:")
print(overlap_table)

message("\n  Directional concordance with Bailey:")
print(concordance_df)

message("\n  Files generated:")
message("  ExtComp_UpSet_all                     [.svg | .pdf | .tiff]")
message("  ExtComp_Bailey_directional_concordance [.svg | .pdf | .tiff]")
message("  ExtComp_Volcano_annotated              [.svg | .pdf | .tiff]")
message("  ExtComp_Heatmap_Bailey_overlap         [.svg | .pdf | .tiff]")
message("  ExtComp_Immune_overlap_barplot         [.svg | .pdf | .tiff]")
message("  ExtComp_overlap_summary.csv")
message("  ExtComp_Bailey_<consensus>.csv  (x3)")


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
