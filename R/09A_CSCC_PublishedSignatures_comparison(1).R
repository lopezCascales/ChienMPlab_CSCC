# =============================================================================
# Script 09A: CSCC scRNA-seq — Comparison with Published cSCC Signatures
#             Castle/Wysong 2021 | Wang 2023 | Nassir 2025 | SkylineDx | Bailey 2023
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
# Several groups have published gene signatures for cSCC prognosis, risk
# stratification, and tumour biology. Comparing our DEGs (FMC vs SMC) with
# these signatures reveals:
#   (a) Which published prognostic genes are transcriptionally regulated
#       by migration speed in cSCC tumour cells
#   (b) Whether FMC/SMC-associated genes overlap with high-risk features
#   (c) Cross-validation of our findings against independent studies
#
# PUBLISHED SIGNATURES COMPARED
# --------------------------------
# 1. Castle / Wysong 2021 (40 genes, 32 validated)
#    High-risk cSCC features. N=52 patients.
#    Reference: Wysong A et al. J Am Acad Dermatol. 2021;84(1):126-134.
#               doi:10.1016/j.jaad.2020.07.026
#
# 2. UK / Wang 2023 (20 genes, 17 validated)
#    Immunocompromised (IC) cSCC patients only, no T1s.
#    Keratinization, GnRH, oxytocin, Ras, and MAPK signaling pathways.
#    Reference: Wang JT et al. Clin Exp Dermatol. 2023.
#               doi:10.1093/ced/llad094
#
# 3. Mayo / Nassir 2025 (16 genes, 11 validated)
#    No T1s. Metabolism, keratinization, and cell division.
#    Reference: Nassir M et al. J Am Acad Dermatol. 2025.
#               (in press as of 2025-10)
#
# 4. SkylineDx (23 genes)
#    Commercial prognostic test for cSCC.
#    Reference: Genders RE et al. Eur J Cancer. 2023.
#               doi:10.1016/j.ejca.2023.02.025
#
# 5. Bailey 2023 (fast vs slow migration DEGs)
#    Direct biological comparator.
#    Reference: Bailey P et al. Nat Commun. 2023;14:5719.
#               doi:10.1038/s41467-023-41424-5
#
# ANALYTICAL STRATEGY
# -------------------
#   1. Define all published signatures
#   2. For each of our 3 consensus sets:
#      - Compute overlap with each signature
#      - Compute directional concordance
#   3. Pairwise intersection matrix (as in image 4)
#   4. UpSet plot: all signatures + our consensus
#   5. Annotated volcano: DEGs coloured by which signatures they belong to
#   6. Heatmap: overlapping genes across all signatures
#   7. Module score: assess if published signatures are enriched in FMCs vs SMCs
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
library(pheatmap)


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
INPUT_RDS   <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")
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
limma_res       <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_t, limma_pval, limma_padj)

message("  Cells: ", ncol(sObj))


# -----------------------------------------------------------------------------
# 4. DEFINE THREE CONSENSUS GENE SETS
# -----------------------------------------------------------------------------
message("\n=== Defining three consensus gene sets ===")

consensus_4methods <- sObj@misc$DEG_consensus

sig_limma  <- scores_combined %>%
  filter(limma_padj  < CUTOFF_PADJ, abs(limma_logFC) > CUTOFF_FC) %>%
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

# Direction per gene (from limma)
gene_direction <- scores_combined %>%
  dplyr::select(gene, limma_logFC) %>%
  mutate(our_dir = ifelse(limma_logFC > 0, "Up in FMC", "Up in SMC"))

message("  Consensus_4methods       : n = ", length(consensus_4methods))
message("  Consensus_LimmaLR        : n = ", length(consensus_limmaLR))
message("  Consensus_LimmaWilcoxon  : n = ", length(consensus_limmaWilcoxon))


# -----------------------------------------------------------------------------
# 5. PUBLISHED cSCC SIGNATURES
# -----------------------------------------------------------------------------
message("\n=== Loading published cSCC signatures ===")

# ---- 5A. Castle / Wysong 2021 ----
# 40-gene signature (32 validated) for high-risk cSCC features.
# N=52 patients.
# Reference: Wysong A et al. J Am Acad Dermatol. 2021;84(1):126-134.
#            doi:10.1016/j.jaad.2020.07.026

sig_castle <- c(
  "TFAP2B","RUNX3","ZNF839","SLC1A3","CEP76","PLS3","ACSBG1","BBC3",
  "ALOX12","ID2","SPP1","PI3","NFIC","RPP38","LCE2B","TAF6L","PDPN",
  "ZNF496","NFASC","RCHY1","MMP10","MSANTD4","ATP6V0E2","GTPBP2",
  "ZNF48","RNF135","HDDC3","GPRASP3","LIME1","APOBEC3G","LIPT2-AS1",
  "MRC1"
)

# ---- 5B. UK / Wang 2023 ----
# 20-gene signature (17 validated). IC patients only, no T1s.
# Keratinization, GnRH, oxytocin, Ras, MAPK pathways.
# Reference: Wang JT et al. Clin Exp Dermatol. 2023.
#            doi:10.1093/ced/llad094

sig_wang <- c(
  "HAL","MDK","STMN1","LCE2B","PLA2G4F","CYP4F22","CALML3","SPNS2",
  "TREX2","LCE2C","PLA2G4E","FAM25A","GPR15LG","FAM25G","LCE1C",
  "CDSN","ASPRV1"
)

# ---- 5C. Mayo / Nassir 2025 ----
# 16-gene signature (11 validated). No T1s.
# Metabolism, keratinization, cell division pathways.
# Reference: Nassir M et al. J Am Acad Dermatol. 2025. (in press)

sig_nassir <- c(
  "TPX2","CSMD2","TOP2A","TSGA10","ACSL1","KIT","UBE2C","PCSK1",
  "TMEM150B","PLA2G6","RGL3"
)

# ---- 5D. SkylineDx ----
# 23-gene commercial prognostic test for cSCC.
# Reference: Genders RE et al. Eur J Cancer. 2023.
#            doi:10.1016/j.ejca.2023.02.025

sig_skylinedx <- c(
  "KRT18","CD36","TMEM86A","DCBLD2","DSG1","USP2","HOPX","PLA2G3",
  "DYNLL1","ITGB8","SASH1","LGALSL","PLBD1","TESMIN","PSRC1","SYT14",
  "SLC10A6","PLOD2","TTC39B","FBXO32","TRIM46","CDH5","TGM2"
)

# ---- 5E. Bailey 2023 ----
# Fast vs slow migrating cSCC cells DEGs.
# Reference: Bailey P et al. Nat Commun. 2023;14:5719.
#            doi:10.1038/s41467-023-41424-5

sig_bailey <- c(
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

# Bailey directional subsets
sig_bailey_up_fast <- c(
  "MMP10","UPP1","IL24","SPRR3","S100A12","SH2D5","DEFB4A","SPRR2F",
  "IL36A","APOBEC3A","HMGA2","ULBP2","CXCL8","KRT24","PTHLH","DSC2",
  "FBLIM1","ARTN","AKR1B15","MMP1","CLDN17","SPINK6","S100A2","MDFI",
  "CYP27B1","HEPHL1","SPOCD1","S100A11","ENO1","PTTG1","CDH3","RHCG",
  "CDKN2A","MYO1B","MISP","MMP13","SPRR2C","SERPINB1","CXCL6",
  "TMPRSS11D","CXCL5","LAMC2","PLAU","ANXA1","MYBL2","PKM","MAGEA4",
  "TMPRSS11A","ENKUR","TDO2","AIM2","CFL1","NCAPH","HN1","BIRC5",
  "PLK1","FOXM1","AURKA","KPNA2","KIF4A","CDCA5","PLAUR","FSCN1",
  "SLPI","CXCL11","KIF2C","SKA1","PRR11","TACC3","CCNB1","CXCL10",
  "KIF23","GJB2","BUB1","FEN1","CEP55","RRM2","UBE2C","MELK","CDCA8",
  "ZWINT","CDKN3","NDC80","TTK","CENPE","CENPF","MKI67","TOP2A","GTSE1",
  "NUSAP1","KIF11","KIF20A","KIFC1","HJURP","CKAP2L","KIF14","SPAG5",
  "AURKB","DLGAP5","CDK1","MAD2L1","CDCA2","PRC1","RACGAP1","TROAP",
  "NCAPG","SKA3","BUB1B","CCNB2","DIAPH3","ANLN","PBK","ECT2",
  "SPC25","HMMR"
)

sig_bailey_up_slow <- setdiff(sig_bailey, sig_bailey_up_fast)

# Named list of all external signatures
ext_signatures <- list(
  Castle_Wysong2021 = sig_castle,
  Wang_2023         = sig_wang,
  Nassir_2025       = sig_nassir,
  SkylineDx         = sig_skylinedx,
  Bailey_2023       = sig_bailey
)

message("  Signatures loaded:")
for (nm in names(ext_signatures)) {
  message("    ", nm, ": n = ", length(ext_signatures[[nm]]))
}


# -----------------------------------------------------------------------------
# 6. OVERLAP MATRIX — ALL CONSENSUS vs ALL SIGNATURES
# -----------------------------------------------------------------------------
message("\n=== Computing overlap matrix ===")

# All pairwise intersections
all_sets <- c(
  list(
    ChienLab_4methods      = consensus_4methods,
    ChienLab_LimmaLR       = consensus_limmaLR,
    ChienLab_LimmaWilcoxon = consensus_limmaWilcoxon
  ),
  ext_signatures
)

set_names_all <- names(all_sets)
n_sets        <- length(set_names_all)

# Build symmetric intersection count matrix
overlap_mat <- matrix(
  NA, nrow = n_sets, ncol = n_sets,
  dimnames = list(set_names_all, set_names_all)
)

for (i in seq_len(n_sets)) {
  for (j in seq_len(n_sets)) {
    if (i == j) {
      overlap_mat[i, j] <- length(all_sets[[i]])
    } else {
      overlap_mat[i, j] <- length(intersect(all_sets[[i]], all_sets[[j]]))
    }
  }
}

message("\n  Pairwise intersection matrix:")
print(overlap_mat)

write.csv(as.data.frame(overlap_mat),
          file.path(OUT_DIR, "PubSig_intersection_matrix.csv"))
message("  Saved: PubSig_intersection_matrix.csv")


# -----------------------------------------------------------------------------
# 7. HEATMAP OF INTERSECTION MATRIX (as in image 4)
# -----------------------------------------------------------------------------
message("\n=== Intersection matrix heatmap ===")

# Separate diagonal (set sizes) from off-diagonal (intersections)
diag_sizes <- diag(overlap_mat)
mat_offdiag <- overlap_mat
diag(mat_offdiag) <- NA

# Color: white = 0, yellow → orange → red for intersections
col_fun_mat <- colorRamp2(
  c(0, max(mat_offdiag, na.rm = TRUE) / 2,
    max(mat_offdiag, na.rm = TRUE)),
  c("white", "#FCAE91", "#CB181D")
)

# Clean labels: replace _ with \n for readability
clean_labels <- gsub("_", "\n", set_names_all)

# Annotation: set sizes on diagonal as text
hm_intersect <- Heatmap(
  mat_offdiag,
  name                  = "Intersection\nsize",
  col                   = col_fun_mat,
  na_col                = "grey92",
  cluster_rows          = FALSE,
  cluster_columns       = FALSE,
  row_labels            = clean_labels,
  column_labels         = clean_labels,
  row_names_gp          = gpar(fontsize = 8),
  column_names_gp       = gpar(fontsize = 8),
  column_names_rot      = 45,
  cell_fun = function(j, i, x, y, width, height, fill) {
    val <- mat_offdiag[i, j]
    if (!is.na(val) && val > 0) {
      grid.text(val, x, y, gp = gpar(fontsize = 8, fontface = "bold"))
    }
  },
  right_annotation = rowAnnotation(
    Set_size = anno_barplot(
      diag_sizes,
      width  = unit(2.5, "cm"),
      gp     = gpar(fill = c(rep("#E41A1C", 3),
                              rep("#377EB8", length(ext_signatures))))
    ),
    annotation_name_gp = gpar(fontsize = 8)
  ),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8))
)

save_base_plot_smb(
  draw(hm_intersect,
       column_title = "Pairwise gene set intersections — Chien Lab vs Published cSCC Signatures",
       column_title_gp = gpar(fontsize = 11, fontface = "bold")),
  "PubSig_intersection_heatmap",
  out_dir = OUT_DIR, width = 12, height = 9
)


# -----------------------------------------------------------------------------
# 8. DETAILED OVERLAP TABLE WITH GENE NAMES
# -----------------------------------------------------------------------------
message("\n=== Detailed overlap table ===")

overlap_detail <- data.frame()

for (cs_nm in names(consensus_list)) {
  cs_genes <- consensus_list[[cs_nm]]

  for (sig_nm in names(ext_signatures)) {
    sig_genes <- ext_signatures[[sig_nm]]
    overlap_genes <- intersect(cs_genes, sig_genes)

    if (length(overlap_genes) == 0) next

    # Direction concordance with Bailey (where applicable)
    if (sig_nm == "Bailey_2023") {
      dir_check <- gene_direction %>%
        filter(gene %in% overlap_genes) %>%
        mutate(
          bailey_dir  = case_when(
            gene %in% sig_bailey_up_fast ~ "Up in FMC (Bailey)",
            gene %in% sig_bailey_up_slow ~ "Up in SMC (Bailey)",
            TRUE                         ~ "Unknown"
          ),
          concordant = (our_dir == "Up in FMC" & bailey_dir == "Up in FMC (Bailey)") |
                       (our_dir == "Up in SMC"  & bailey_dir == "Up in SMC (Bailey)")
        )
      pct_concordant <- round(100 * mean(dir_check$concordant, na.rm = TRUE), 1)
    } else {
      pct_concordant <- NA
    }

    overlap_detail <- bind_rows(overlap_detail, data.frame(
      Consensus         = cs_nm,
      Signature         = sig_nm,
      N_consensus       = length(cs_genes),
      N_signature       = length(sig_genes),
      N_overlap         = length(overlap_genes),
      Pct_of_consensus  = round(100 * length(overlap_genes) / length(cs_genes), 1),
      Pct_of_signature  = round(100 * length(overlap_genes) / length(sig_genes), 1),
      Bailey_concordance_pct = pct_concordant,
      Genes             = paste(sort(overlap_genes), collapse = ", "),
      stringsAsFactors  = FALSE
    ))
  }
}

message("\n  Overlap detail table:")
print(overlap_detail %>% dplyr::select(-Genes))

write.csv(overlap_detail,
          file.path(OUT_DIR, "PubSig_overlap_detail.csv"),
          row.names = FALSE)
message("  Saved: PubSig_overlap_detail.csv")


# -----------------------------------------------------------------------------
# 9. UPSET PLOT — ALL SETS
# -----------------------------------------------------------------------------
message("\n=== UpSet plot — all sets ===")

all_genes_upset <- unique(unlist(all_sets))

upset_df <- as.data.frame(
  sapply(all_sets, function(s) all_genes_upset %in% s)
)
upset_df$gene <- all_genes_upset

p_upset_all <- upset(
  upset_df,
  intersect = set_names_all,
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = TRUE,
      text   = list(size = 3),
      fill   = "#7B2D8B"
    )
  ),
  set_sizes = upset_set_size() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)),
  sort_intersections = "descending",
  sort_sets          = FALSE,
  width_ratio        = 0.25,
  min_size           = 1,
  name               = "Gene overlap"
) +
  labs(
    title    = "cSCC gene set intersections — Chien Lab vs Published Signatures",
    subtitle = paste0(
      "Castle/Wysong 2021 | Wang 2023 | Nassir 2025 | SkylineDx | Bailey 2023"
    )
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 11),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 8)
  )

save_plot(p_upset_all, "PubSig_UpSet_allSets",
          width = 18, height = 9)


# -----------------------------------------------------------------------------
# 10. BARPLOT — OVERLAP SIZE PER SIGNATURE × CONSENSUS
# -----------------------------------------------------------------------------
message("\n=== Overlap barplot ===")

p_overlap_bar <- overlap_detail %>%
  mutate(
    Signature = factor(Signature,
                       levels = c("Castle_Wysong2021","Wang_2023",
                                  "Nassir_2025","SkylineDx","Bailey_2023")),
    Consensus = factor(Consensus,
                       levels = c("Consensus_4methods",
                                  "Consensus_LimmaLR",
                                  "Consensus_LimmaWilcoxon"))
  ) %>%
  ggplot(aes(x = Signature, y = N_overlap, fill = Consensus)) +
  geom_col(position = position_dodge(0.8), width = 0.7,
           color = "white") +
  geom_text(aes(label = N_overlap),
            position = position_dodge(0.8),
            vjust = -0.3, size = 3) +
  scale_fill_manual(
    values = c(
      "Consensus_4methods"      = "#E41A1C",
      "Consensus_LimmaLR"       = "#FF7F00",
      "Consensus_LimmaWilcoxon" = "#377EB8"
    ),
    labels = c(
      "Consensus_4methods"      = "4 methods",
      "Consensus_LimmaLR"       = "limma ∩ LR",
      "Consensus_LimmaWilcoxon" = "limma ∩ Wilcoxon"
    ),
    name = "Our consensus"
  ) +
  scale_x_discrete(labels = c(
    "Castle_Wysong2021" = "Castle\n(Wysong 2021)",
    "Wang_2023"         = "UK\n(Wang 2023)",
    "Nassir_2025"       = "Mayo\n(Nassir 2025)",
    "SkylineDx"         = "SkylineDx",
    "Bailey_2023"       = "Bailey\n2023"
  )) +
  labs(
    title    = "Overlap between our consensus DEGs and published cSCC signatures",
    subtitle = "Number of genes shared",
    x = NULL, y = "Number of overlapping genes"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "top",
    axis.text.x  = element_text(size = 10)
  )

save_plot(p_overlap_bar, "PubSig_overlap_barplot",
          width = 10, height = 6)


# -----------------------------------------------------------------------------
# 11. ANNOTATED VOLCANO — COLOURED BY PUBLISHED SIGNATURE MEMBERSHIP
# -----------------------------------------------------------------------------
message("\n=== Annotated volcano ===")

volcano_pub <- limma_res %>%
  mutate(
    sig      = limma_padj < CUTOFF_PADJ & abs(limma_logFC) > CUTOFF_FC,
    in_c4    = gene %in% consensus_4methods,
    in_castle = gene %in% sig_castle,
    in_wang   = gene %in% sig_wang,
    in_nassir = gene %in% sig_nassir,
    in_sky    = gene %in% sig_skylinedx,
    in_bailey = gene %in% sig_bailey,
    # Assign category by priority
    category = case_when(
      in_c4 & in_bailey              ~ "4m + Bailey",
      in_c4 & (in_nassir | in_wang |
                in_castle | in_sky)  ~ "4m + Other signature",
      in_c4                          ~ "4m consensus",
      in_bailey & sig                ~ "Bailey 2023",
      in_nassir & sig                ~ "Mayo/Nassir 2025",
      in_wang   & sig                ~ "UK/Wang 2023",
      in_castle & sig                ~ "Castle/Wysong 2021",
      in_sky    & sig                ~ "SkylineDx",
      sig                            ~ "Significant (no signature)",
      TRUE                           ~ "NS"
    ),
    category = factor(category, levels = c(
      "4m + Bailey",
      "4m + Other signature",
      "4m consensus",
      "Bailey 2023",
      "Mayo/Nassir 2025",
      "UK/Wang 2023",
      "Castle/Wysong 2021",
      "SkylineDx",
      "Significant (no signature)",
      "NS"
    ))
  )

cols_pub <- c(
  "4m + Bailey"               = "#7B2D8B",
  "4m + Other signature"      = "#D62728",
  "4m consensus"              = "#E41A1C",
  "Bailey 2023"               = "#FF7F00",
  "Mayo/Nassir 2025"          = "#1F78B4",
  "UK/Wang 2023"              = "#33A02C",
  "Castle/Wysong 2021"        = "#FB9A99",
  "SkylineDx"                 = "#B15928",
  "Significant (no signature)" = "grey55",
  "NS"                        = "grey88"
)

size_pub <- c(
  "4m + Bailey"               = 4.0,
  "4m + Other signature"      = 3.5,
  "4m consensus"              = 3.0,
  "Bailey 2023"               = 2.0,
  "Mayo/Nassir 2025"          = 2.0,
  "UK/Wang 2023"              = 2.0,
  "Castle/Wysong 2021"        = 2.0,
  "SkylineDx"                 = 2.0,
  "Significant (no signature)" = 0.8,
  "NS"                        = 0.3
)

alpha_pub <- c(
  "4m + Bailey"               = 1.0,
  "4m + Other signature"      = 0.95,
  "4m consensus"              = 0.9,
  "Bailey 2023"               = 0.8,
  "Mayo/Nassir 2025"          = 0.8,
  "UK/Wang 2023"              = 0.8,
  "Castle/Wysong 2021"        = 0.8,
  "SkylineDx"                 = 0.8,
  "Significant (no signature)" = 0.3,
  "NS"                        = 0.12
)

# Labels: all 4m genes + top signature overlaps
genes_label_pub <- union(
  consensus_4methods,
  volcano_pub %>%
    filter(category %in% c("4m + Bailey","4m + Other signature",
                            "Bailey 2023","Mayo/Nassir 2025",
                            "UK/Wang 2023","Castle/Wysong 2021",
                            "SkylineDx"),
           sig) %>%
    arrange(limma_padj) %>%
    head(25) %>%
    pull(gene)
)

p_volcano_pub <- volcano_pub %>%
  arrange(desc(as.integer(category))) %>%
  ggplot(aes(x = limma_logFC, y = -log10(limma_pval),
             color = category, size = category, alpha = category,
             label = ifelse(gene %in% genes_label_pub, gene, ""))) +
  geom_point() +
  scale_color_manual(values = cols_pub, name = NULL) +
  scale_size_manual( values = size_pub, guide = "none") +
  scale_alpha_manual(values = alpha_pub, guide = "none") +
  geom_text_repel(
    data              = filter(volcano_pub, gene %in% genes_label_pub),
    size              = 2.6,
    color             = "black",
    max.overlaps      = 70,
    segment.size      = 0.2,
    segment.color     = "grey55",
    box.padding       = 0.4,
    min.segment.length = 0.1,
    force             = 2,
    fontface = ifelse(
      filter(volcano_pub, gene %in% genes_label_pub)$gene %in%
        consensus_4methods, "bold", "plain"
    )
  ) +
  geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  guides(color = guide_legend(
    override.aes = list(size = 3.5, alpha = 1), ncol = 1
  )) +
  labs(
    title    = "FMC vs SMC — Published cSCC Signature Annotation",
    subtitle = paste0(
      "limma | ComBat-corrected | padj<0.05, |log2FC|>log2(1.1)\n",
      "Bold = 4-method consensus (n=", length(consensus_4methods), ")"
    ),
    x = "log2FC (fast − slow)",
    y = "-log10(p-value)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = "right",
    legend.text     = element_text(size = 8.5),
    legend.key.size = unit(0.45, "cm"),
    aspect.ratio    = 1
  )

save_plot(p_volcano_pub, "PubSig_Volcano_annotated",
          width = 11, height = 10)


# -----------------------------------------------------------------------------
# 12. MODULE SCORES — ARE PUBLISHED SIGNATURES ENRICHED IN FMC vs SMC?
# -----------------------------------------------------------------------------
# For each published signature, compute AddModuleScore per cell and compare
# FMC vs SMC using a Wilcoxon test. This tests whether genes defining each
# published signature are collectively more expressed in one migration group.

message("\n=== Module scores — published signatures in FMC vs SMC ===")

DefaultAssay(sObj) <- "RNA"

score_plots <- list()

for (sig_nm in names(ext_signatures)) {
  genes_in_data <- intersect(ext_signatures[[sig_nm]], rownames(sObj))

  if (length(genes_in_data) < 3) {
    message("  [SKIP] ", sig_nm, " — fewer than 3 genes in dataset")
    next
  }

  message("  Scoring: ", sig_nm,
          " (", length(genes_in_data), " / ",
          length(ext_signatures[[sig_nm]]), " genes in data)")

  col_name <- paste0("Score_", sig_nm)
  sObj <- AddModuleScore(
    sObj,
    features = list(genes_in_data),
    nbin     = 19,
    name     = col_name
  )

  # Rename (AddModuleScore appends "1")
  colnames(sObj@meta.data)[
    colnames(sObj@meta.data) == paste0(col_name, "1")
  ] <- col_name

  # Violin plot
  score_plots[[sig_nm]] <- ggplot(
    sObj@meta.data,
    aes_string(x = "treatment", y = col_name, fill = "treatment")
  ) +
    geom_violin(alpha = 0.8, trim = FALSE, linewidth = 0.4) +
    geom_boxplot(width = 0.15, outlier.shape = NA,
                 alpha = 0.5, color = "grey30") +
    scale_fill_manual(
      values = c("fast" = "#E41A1C", "slow" = "#377EB8"),
      guide  = "none"
    ) +
    scale_x_discrete(labels = c("fast" = "FMC", "slow" = "SMC")) +
    geom_pwc(
      aes(group = treatment),
      method          = "wilcox_test",
      p.adjust.method = "bonferroni",
      label           = "{p.adj.signif}",
      tip.length      = 0,
      vjust           = 0.2
    ) +
    labs(
      title = gsub("_", " ", sig_nm),
      x = NULL, y = "Module score"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 10),
      axis.text.x  = element_text(face = "bold",
                                   color = c("#E41A1C","#377EB8"))
    )
}

# Combined panel
if (length(score_plots) > 0) {
  p_scores_panel <- wrap_plots(score_plots, ncol = 3) +
    plot_annotation(
      title    = "Published cSCC signature enrichment — FMC vs SMC",
      subtitle = "AddModuleScore | Wilcoxon test with Bonferroni correction",
      theme    = theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 12),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
      )
    )

  save_plot(p_scores_panel, "PubSig_ModuleScores_violin",
            width = 12, height = max(4, ceiling(length(score_plots) / 3) * 4))
}


# -----------------------------------------------------------------------------
# 13. HEATMAP — ALL OVERLAPPING GENES ACROSS ALL SIGNATURES
# -----------------------------------------------------------------------------
message("\n=== Heatmap — genes overlapping with any published signature ===")

# Collect all genes present in at least one signature AND significant in limma
genes_in_any_sig <- unique(unlist(ext_signatures))
genes_hm <- intersect(
  genes_in_any_sig,
  filter(limma_res, limma_padj < CUTOFF_PADJ,
         abs(limma_logFC) > CUTOFF_FC)$gene
)
genes_hm <- intersect(genes_hm, rownames(sObj))

message("  Significant DEGs overlapping any published signature: ",
        length(genes_hm))

if (length(genes_hm) >= 3) {

  expr_norm <- as.matrix(GetAssayData(sObj, assay = "RNA", layer = "data"))
  mat_hm    <- expr_norm[genes_hm, ]
  mat_hm_sc <- t(scale(t(mat_hm)))
  cap        <- quantile(abs(mat_hm_sc), 0.99, na.rm = TRUE)
  mat_hm_sc[mat_hm_sc >  cap] <-  cap
  mat_hm_sc[mat_hm_sc < -cap] <- -cap

  # Row annotation: which signatures contain each gene
  row_ann_df <- data.frame(
    gene      = genes_hm,
    In_Castle = genes_hm %in% sig_castle,
    In_Wang   = genes_hm %in% sig_wang,
    In_Nassir = genes_hm %in% sig_nassir,
    In_Sky    = genes_hm %in% sig_skylinedx,
    In_Bailey = genes_hm %in% sig_bailey,
    In_4m     = genes_hm %in% consensus_4methods,
    Direction = ifelse(
      scores_combined$limma_logFC[match(genes_hm, scores_combined$gene)] > 0,
      "Up FMC", "Up SMC"
    ),
    row.names = genes_hm,
    stringsAsFactors = FALSE
  )

  row_ann <- rowAnnotation(
    Direction = row_ann_df$Direction,
    Castle    = row_ann_df$In_Castle + 0L,
    Wang      = row_ann_df$In_Wang   + 0L,
    Nassir    = row_ann_df$In_Nassir + 0L,
    SkylineDx = row_ann_df$In_Sky    + 0L,
    Bailey    = row_ann_df$In_Bailey + 0L,
    In_4m     = row_ann_df$In_4m    + 0L,
    col = list(
      Direction = c("Up FMC" = "#E41A1C", "Up SMC" = "#377EB8"),
      Castle    = c("0" = "white", "1" = "#FB9A99"),
      Wang      = c("0" = "white", "1" = "#33A02C"),
      Nassir    = c("0" = "white", "1" = "#1F78B4"),
      SkylineDx = c("0" = "white", "1" = "#B15928"),
      Bailey    = c("0" = "white", "1" = "#FF7F00"),
      In_4m     = c("0" = "white", "1" = "#B22222")
    ),
    annotation_name_gp = gpar(fontsize = 8)
  )

  ann_treatment <- factor(sObj$treatment, levels = c("fast","slow"))
  ann_patient   <- factor(sObj$patient)
  n_pat         <- length(levels(ann_patient))
  col_fun       <- colorRamp2(c(-cap, 0, cap), c("#1A4A8A","white","#B22222"))

  hm_pub <- Heatmap(
    mat_hm_sc,
    name                  = "Z-score",
    col                   = col_fun,
    column_split          = ann_treatment,
    cluster_columns       = TRUE,
    cluster_column_slices = TRUE,
    show_column_dend      = FALSE,
    show_column_names     = FALSE,
    column_title_gp       = gpar(fontsize = 10, fontface = "bold"),
    column_gap            = unit(3, "mm"),
    row_split             = row_ann_df$Direction,
    cluster_rows          = TRUE,
    cluster_row_slices    = FALSE,
    show_row_dend         = FALSE,
    row_gap               = unit(3, "mm"),
    row_title_gp          = gpar(fontsize = 9, fontface = "bold",
                                 col = c("#E41A1C","#377EB8")),
    row_names_gp          = gpar(fontsize = 6.5),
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
      annotation_name_gp = gpar(fontsize = 8)
    )
  )

  save_base_plot_smb(
    draw(hm_pub,
         column_title = paste0(
           "Significant DEGs overlapping published cSCC signatures\n",
           "FMC vs SMC (n=", length(genes_hm), " genes)"
         )),
    "PubSig_Heatmap_overlapping_genes",
    out_dir = OUT_DIR,
    width   = 16,
    height  = max(8, length(genes_hm) * 0.28 + 5)
  )
}


# -----------------------------------------------------------------------------
# 14. SUMMARY TABLE
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("\n  Pairwise intersection matrix (diagonal = set size):")
print(overlap_mat)

message("\n  Overlap detail (non-zero intersections only):")
print(filter(overlap_detail, N_overlap > 0) %>%
        dplyr::select(Consensus, Signature, N_overlap,
                      Pct_of_consensus, Genes))

message("\n  Files generated:")
message("  PubSig_intersection_heatmap     [.svg | .pdf | .tiff]")
message("  PubSig_UpSet_allSets            [.svg | .pdf | .tiff]")
message("  PubSig_overlap_barplot          [.svg | .pdf | .tiff]")
message("  PubSig_Volcano_annotated        [.svg | .pdf | .tiff]")
message("  PubSig_ModuleScores_violin      [.svg | .pdf | .tiff]")
message("  PubSig_Heatmap_overlapping_genes [.svg | .pdf | .tiff]")
message("  PubSig_intersection_matrix.csv")
message("  PubSig_overlap_detail.csv")


# -----------------------------------------------------------------------------
# 15. SESSION INFO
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
