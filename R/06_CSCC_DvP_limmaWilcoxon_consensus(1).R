# =============================================================================
# Script 06: CSCC scRNA-seq — DvP Score and Annotated Volcano
#            Using limma ∩ Wilcoxon consensus gene set
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2025-10-02
# Requires : Output from Script 03 — CSCC_6pat_MT10_DEG_v5.rds
# -----------------------------------------------------------------------------
#
# DIFFERENCE FROM SCRIPT 04
# -------------------------
# Script 04 uses the intersection of ALL 4 methods (limma ∩ Wilcoxon ∩ LR ∩ LSVC)
# yielding 44 consensus genes — maximum specificity.
#
# This script uses the intersection of limma ∩ Wilcoxon only.
# Rationale:
#   - limma provides robust statistical testing with empirical Bayes moderation
#     and patient as a blocking factor
#   - Wilcoxon rank-sum test is distribution-free and makes no parametric
#     assumptions — orthogonal framework to limma
#   - Their intersection captures genes consistently detected by both a
#     parametric model and a non-parametric test on ComBat-corrected data
#   - This is the largest of the pairwise consensuses and captures the
#     broadest set of statistically robust DEGs between FMCs and SMCs
#
# BIOLOGICAL CONTEXT
# ------------------
# Bailey et al. (2023, Nature Communications) defined a Differentiated vs
# Progenitor (DvP) transcriptional axis in cSCC based on three gene
# signatures derived from bulk RNA-seq:
#
#   - Early differentiated (earlyDiff) : genes upregulated during early
#     keratinocyte differentiation (mesenchymal/stromal-like transition)
#   - Late differentiated (lateDiff)   : genes upregulated in terminally
#     differentiated keratinocytes (cornification, barrier function)
#   - Progenitor (Prog)                : genes associated with proliferative,
#     stem-like keratinocyte progenitors
#
# DvP score = AddModuleScore(differentiated) − AddModuleScore(progenitor)
# A positive DvP score → more differentiated phenotype
# A negative DvP score → more progenitor / stem-like phenotype
#
# ANALYTICAL STRATEGY
# -------------------
#   1. Define limma ∩ Wilcoxon consensus gene set (replaces 4-method consensus)
#   2. Calculate per-cell DvP score with AddModuleScore
#   3. Compare DvP scores between FMCs and SMCs (violin + statistics)
#   4. Correlate each gene's expression with DvP score (Spearman)
#   5. Annotated volcano: colour DEGs by DvP class (differentiated/progenitor)
#   6. Overlap analysis: limma ∩ LR consensus vs Bailey gene lists
#   7. Heatmap of consensus genes separated by expression direction
#      (up in FMC vs up in SMC) and annotated by DvP category
#
# KEY REFERENCES
# --------------
# - Bailey DvP signatures: Bailey P et al. Nat Commun. 2023;14:5719.
#   doi:10.1038/s41467-023-41424-5
# - genefu sig.score: Haibe-Kains B et al. Bioinformatics. 2012;28(5):701-703.
#   doi:10.1093/bioinformatics/btr611
# - Seurat AddModuleScore: Tirosh I et al. Science. 2016;352(6282):189-196.
#   doi:10.1126/science.aad0501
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
library(SeuratObject)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(ggpubr)       # geom_pwc for statistical comparisons
library(patchwork)
library(RColorBrewer)
library(ComplexHeatmap)
library(circlize)
library(svglite)
library(ComplexUpset)  # ggplot2-based UpSet plots


# -----------------------------------------------------------------------------
# HELPER FUNCTIONS — save to /tmp then copy to SMB (avoids stream errors)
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
DATA_DIR   <- "."
OUT_DIR    <- "."

INPUT_RDS  <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")
OUTPUT_RDS <- file.path(OUT_DIR,  "CSCC_6pat_MT10_DvP_limmaWilcoxon_v5.rds")


# -----------------------------------------------------------------------------
# 3. LOAD SEURAT OBJECT AND DEG RESULTS
# -----------------------------------------------------------------------------
message("\n=== Loading Seurat object and DEG results ===")

if (!file.exists(INPUT_RDS)) {
  stop("Input RDS not found: ", INPUT_RDS, "\nRun Script 03 first.")
}

sObj <- readRDS(INPUT_RDS)
message("  Cells: ", ncol(sObj), " | Patients: ",
        paste(sort(unique(sObj$patient)), collapse = ", "))

# Recover DEG objects from misc slot (saved in Script 03)
scores_combined <- sObj@misc$scores_combined
our_consensus   <- sObj@misc$DEG_consensus
limma_res       <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_t, limma_pval, limma_padj)

# Cutoffs (must match Script 03)
CUTOFF_PADJ <- 0.05
CUTOFF_FC   <- log2(1.1)

# *** SCRIPT 05 SPECIFIC ***
# Redefine consensus as limma ∩ LR (LASSO) intersection
# The 4-method consensus (our_consensus from Script 03) is preserved in
# sObj@misc$DEG_consensus for reference but NOT used here.

sig_limma_local <- scores_combined %>%
  filter(limma_padj  < CUTOFF_PADJ,
         abs(limma_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_wilcox_local <- scores_combined %>%
  filter(wilcox_padj < CUTOFF_PADJ,
         abs(wilcox_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

our_consensus <- intersect(sig_limma_local, sig_wilcox_local)

message("  limma significant genes    : ", length(sig_limma_local))
message("  Wilcoxon significant genes : ", length(sig_wilcox_local))
message("  limma ∩ Wilcoxon consensus : ", length(our_consensus))
message("  (4-method consensus was    : ",
        length(sObj@misc$DEG_consensus), " genes)")


# -----------------------------------------------------------------------------
# 4. DvP GENE SIGNATURES (Bailey et al. 2023, Nat Commun)
# -----------------------------------------------------------------------------
# Three signatures extracted from Bailey et al. 2023 supplementary tables.
# earlyDiff and lateDiff represent differentiated keratinocyte states;
# progenitor represents the stem-like, proliferative state.
#
# Reference:
#   Bailey P et al. Nat Commun. 2023;14:5719.
#   doi:10.1038/s41467-023-41424-5

message("\n=== Loading DvP gene signatures (Bailey et al. 2023) ===")

early_diff_genes <- c(
  "ACTG2","ADAM12","ALPK2","ANPEP","ASAM","BAG2","BGN","BMP6",
  "C10orf116","C3orf70","CCL2","CCL7","CCNA1","CD248","CDH11","CH25H",
  "CHN1","CLDN11","CLGN","CLU","CNIH3","CNRIP1","COL1A2","COL6A2",
  "COL6A3","COLEC12","CORO2B","CSF3","CTHRC1","CTSK","CXCL1","CXCL12",
  "CXCL2","CXCL3","CXCL5","CYB5R2","CYP1B1","DDR2","DIRAS3","DSEL",
  "DSG4","EBF1","ELN","ELTD1","EMILIN1","EMILIN2","ENG","ENPP2",
  "EPS8","ERAP2","FAM196B","FAM65C","FAP","FBLN5","FBN1","FGF13",
  "FGF2","FIBIN","FOXF2","FOXL2","GABRP","GAL","GAP43","GAS1","GEM",
  "GLIPR1","GLIPR2","GLIS3","GLT8D2","GNG11","GPX7","GREM1","GREM2",
  "HS3ST3A1","HS3ST3B1","ID2","ID3","IGFBP3","IL13RA2","ILS","IRAK3",
  "KRT19","LAMA4","LOXL1","LPXN","MAB21L1","MAP1A","MAP1B","MMP1",
  "MMP12","MMP2","MMP3","MOXD1","MRGPRF","MYL9","NES","NID2","NNMT",
  "NPTX2","OLFML1","OLFML2B","OLFML3","PAMR1","PAPPA","PCDH18",
  "PCOLCE","PDGFRA","PDGFRB","PDGFRL","PDZRN3","PENK","PID1",
  "PLA2G16","POPDC3","POSTN","PPAP2B","PRR16","PRRX1","PRRX2",
  "PTGFR","PTGIS","PTN","PTX3","PVRL3","RCN3","RHCG","S100A4",
  "SALL1","SCUBE3","SELM","SHOX2","SIM1","SLC22A4","SLC2A10",
  "SLCO2A1","SLIT2","SOBP","SPOCK1","SPP1","SRGN","SRPX2","SYT11",
  "TFPI","THY1","TMEM119","TMEM158","TMEM47","TMSB15A","TNFAIP6",
  "TOX2","TWIST1","TWIST2","UCHL1","ZEB1","ZEB2","ZNF521"
)

late_diff_genes <- c(
  "A2M","AADAC","AADACL2","ABCA12","ABCG1","ABHD12B","ABLIM1","ACER1",
  "ACSBG1","ADAMTSL4","ADAP2","ADSSL1","AKR1B10","ALDH2","ALDH3B2",
  "ALDH1A1","ALOX12B","ALOXE3","AMDHD1","ANKRD22","ANKRD29","ANKRD35",
  "ANXA9","AQP9","ARG1","ARL5A","ARRDC3","ARRDC4","ARSF","ASAP3",
  "ASPRV1","ATP10B","ATP12A","ATP13A4","ATP2C2","ATP6V1C2","AVPI1",
  "AZGP1","BBOX1","BCO2","BLNK","BNIPL","BPIL2","BSPRY","C10orf99",
  "C15orf48","C1orf161","C1orf46","C2orf55","C4orf19","C4orf3",
  "C5orf46","C6orf142","C9orf169","CA2","CCA9","CALB2","CALML3",
  "CALML5","CAMK1D","CAPNS2","CARD18","CASP14","CCDC64B","CD36",
  "CD55","CDHR1","CDKN2B","CDSN","CEACAM5","CEBPA","CFD","CITED2",
  "CKB","CLDN1","CLEC2B","CLEC7A","CNFN","CPM","CRABP2","CRCT1",
  "CREG1","CRISP3","CRNN","CSRP2","CST6","CXADR","CXCR2","CYB5A",
  "CYP2C18","CYP3A5","CYP4B1","CYP4F22","DAPL1","DBP","DEFB1",
  "DEGS2","DGAT2","DHRS9","DLK1","DLX3","DLX5","DMKN","DSC1","DSG1",
  "DUOX1","DUOXA1","EEF1A2","EFNA3","EGLN3","EGR3","ELF5","ELMOD1",
  "ELOVL4","ELOVL7","EML6","ENDOU","EPHA4","EPHB6","EPHX2","EPHX3",
  "EPPK1","EPS8L1","ERP27","EVPL","FAM102A","FAM3D","FAM46B","FAM84A",
  "FETUB","FGF11","FLG","FLG2","FMO2","FOS","FRY","GAS7","GATM",
  "GBP2","GBP6","GDA","GDPD3","GGCT","GGT6","GGTA1L","GJB6","GNAL",
  "GPR137B","GPR157","GPR37","GPR68","GPT2","GPX3","GRAMD1C","GRHL1",
  "GRHL3","GSTA4","H19","HAL","HCP5","HDHD3","HIBCH","HIST1H2AC",
  "HIST1H2BC","HIST1H2BD","HIST2H2BE","HLF","HMOX1","HOPX","HPGD",
  "HS3ST6","HSD17B2","HSPB8","IDH2","IGFL2","IL1F10","IL1F5","IL1F7",
  "IL20RA","IL22RA1","IL33","IMPA2","INA","IRX3","ITGAM","KCND3",
  "KCNK7","KCTD4","KLF4","KLHDC8B","KLK12","KLK13","KLK6","KLK7",
  "KRT1","KRT10","KRT2","KRT23","KRT77","KRT78","KRT80","KRT9",
  "LCE1B","LCE1E","LCE2B","LCE3D","LNX1","LOR","LPHN2","LRRC8B",
  "LTB4R","LY6G6C","LYNX1","LYPD5","MAF","MAFB","MAL","MAL2",
  "MAML3","MAP2","MAP3K8","METRNL","MFAP3L","MPP7","MPZL3","MUC15",
  "MUCL1","MXD1","MXI1","NANOS1","NDRG2","NDRG4","NEAT1","NEBL",
  "NFATC2","NFE2","NMU","NOD2","NUPR1","OVOL1","PAIP2B","PAPLN",
  "PCP4L1","PCSK6","PDCD4","PDZK1IP1","PFKFB2","PGBDS","PGLYRP4",
  "PIK3C2B","PIM1","PITX1","PLA2G3","PLBD1","PLEKHG1","PLXDC2",
  "PNPLA1","POF1B","POU2F3","POU3F1","PROS1","PRRG4","PRSS27",
  "PSAPL1","PSORS1C2","PTGER3","RAB25","RAET1E","RAPGEFL1","RARRES1",
  "RARRES2","RASAL1","RASGRF1","RASGRF2","RASSF5","RBP7","RDH12",
  "RGS14","RHOV","RNASE7","RNF39","RORA","RPTN","RRAGD","RUNDC3A",
  "S100A12","S100A7","S100A7A","S100P","SBSN","SCEL","SCNN1A",
  "SCNN1B","SDCBP2","SDR9C7","SEMA4D","SEPP1","SERPINA12","SERPINB13",
  "SERPINB3","SERPINB4","SGPP2","SH3BGRL2","SLC15A1","SLC16A10",
  "SLC39A2","SLC40A1","SLC44A5","SLC46A2","SLC6A14","SLURP1","SMPD3",
  "SMPDL3A","SOX2","SPINK5","SPINK7","SPNS2","SPRR2G","SPRR3",
  "SPRR4","SPTLC3","SRD5A3","STEAP4","STX19","SULT2B1","SUSD4",
  "SYTL5","TCEA3","TCHH","TGM1","TGM5","TLCD2","TLR5","TM7SF2",
  "TMEM176B","TMEM45A","TMEM79","TMEM86A","TMEM91","TMPRSS11D",
  "TMPRSS11E","TMPRSS13","TMPRSS4","TNFAIP2","TNFRSF11A","TNFSF10",
  "TNNT2","TPRG1","TREX2","TTC39A","UPK1A","USP2","VLDLR","VSIG10L",
  "WFDC12","WFDC5","XKRX","YOD1","YPEL2","ZBTB7C","ZNF107","ZNF117",
  "ZNF323","ZNF662","ZNF750","ZNF846","ZNF91"
)

progenitor_genes_bailey <- c(
  "AASS","ABCG2","ACAT2","ACP6","ACSL4","ADAMTS1","ADAMTS6","ADARB1",
  "ADORA2B","ADRB2","AJAP1","AKAP12","ALCAM","AMIGO2","ANKRD32",
  "ANKRD36B","ANLN","ANO1","ANO4","AP1S3","AP2B1","APOBEC3B","AREG",
  "AREGB","ARHGAP11A","ARHGAP18","ARHGAP19","ARHGAP29","ARL4C","ARTN",
  "ASF1B","ASNS","ASPM","ATAD2","AURKA","AURKB","B4GALT6","BAMBI",
  "BAX","BCAR3","BCAT1","BCAT2","BCCIP","BCHE","BCL2L12","BEX1",
  "BIRC5","BLM","BOLA3","BRCA2","BRIP1","BSG","BUB1","BUB1B",
  "C10orf47","C10orf78","C11orf82","C12orf24","C12orf48","C13orf34",
  "C13orf37","C14orf106","C15orf23","C16orf74","C17orf97","C18orf54",
  "C19orf21","C1orf112","C1orf135","C21orf63","C4orf46","C5orf32",
  "C5orf34","C6orf168","C6orf173","C7orf10","C7orf54","CASC5","CAV1",
  "CCDC18","CCNA2","CCNB1","CCNB2","CCNO","CD86","CDC20","CDC25A",
  "CDC25C","CDC45L","CDC6","CDC7","CDCA2","CDCA3","CDCA5","CDCA7L",
  "CDCA8","CDH4","CDK1","CDK2","CDK2AP2","CDK6","CDKN2A","CDKN3",
  "CDR2","CDT1","CELF2","CENPA","CENPE","CENPF","CENPH","CENPI",
  "CENPJ","CENPK","CENPL","CENPM","CENPN","CENPV","CEP120","CEP152",
  "CEP290","CEP55","CHEK1","CHML","CHPT1","CHRNB1","CHURC1","CKAP2L",
  "CKS1B","CMTM7","COL11A1","COL12A1","COL22A1","COL4A2","COL9A2",
  "CORO1A","COTL1","CRIM1","CRIP1","CTGF","CTH","CTNNA1","CYP2S1",
  "CYR61","CYTH3","DBF4","DCBLD2","DCT","DDX39","DEPDC1","DEPDC1B",
  "DEPDC7","DFNAS","DHTKD1","DHX33","DIAPH3","DKK1","DKK3","DLEU2",
  "DLGAP5","DLK2","DNAJC6","DOCK5","DTL","DUS3L","DUS4L","DUSP4",
  "DUSP5","E2F7","EAF2","EBNA1BP2","ECHDC3","EDN1","EDNRB","EMB",
  "EP400","EPCAM","ERCC6L","ESCO2","ETS1","EXO1","F3","FAM101B",
  "FAM167A","FAM169A","FAM173A","FAM54A","FAM64A","FAM83D","FANCG",
  "FANCI","FANCM","FAR2","FBN2","FBXO16","FBXO5","FEN1","FGD6",
  "FHL1","FHOD3","FIXL","FKBP5","FLVCR1","FN1","FOLR3","FOSL1",
  "FOXM1","FRMD5","FST","FSTL3","G0S2","GAD1","GALNT14","GAS2L3",
  "GAS6","GCLC","GEN1","GINS1","GLC1","GLUL","GMPR","GOLIM4",
  "GOLM1","GPSM2","GPX1","GRAMD3","GSG2","GTF2H2","GTSE1","HAUS4",
  "HDAC9","HERC5","HERPUD1","HES6","HIBADH","HJURP","HLA-DQB1",
  "HMGA1","HMGA2","HMGB3","HMGCS1","HMMR","HOXB7","HOXC6","HPCAL1",
  "HS3ST2","HSF2BP","HSP90B1","HSPA5","HSPD1","IFI44L","IFIT3",
  "IFNK","IFRD2","IGFBP7","IL1A","INHBA","INPP4B","INSIG1","IPO4",
  "IPW","IQGAP3","IRX1","ISG15","ITGB3BP","ITM2A","JPH1","JUB",
  "KCNS3","KCTD14","KDM6A","KHDRBS3","KIAA0040","KIAA0101","KIAA0114",
  "KIAA1524","KIF11","KIF14","KIF15","KIF18A","KIF20A","KIF22","KIF23",
  "KIF2C","KIFAA","KIT","KRT18","KRT24","KRT34","KRT7","KRT75","KRT8",
  "L1CAM","L1TD1","LAMA3","LAMB3","LAMC2","LAPTM4B","LEF1","LENG",
  "LIPE","LPCAT2","LPIN1","LRKI","LRP8","LY6K","LYAR","LYPD6",
  "MACC1","MAD2L1","MARCH4","MASTL","MCM10","MCM5","MCM7","MCM8",
  "MCOLN3","MECOM","MELK","MEST","METRN","MFAP5","MFI2","MIA",
  "MICB","MITF","MKI67","MLANA","MND1","MNS1","MPHOSPH9","MSLN",
  "MT1E","MTHFD2","MVD","MX2","MYBL1","MYBL2","MYEF2","MYH11",
  "NAA15","NACAD","NAGS","NARS2","NBEAL1","NCAPG","NCAPG2","NCAPH",
  "NCEH1","NDC80","NEDD4L","NEDD9","NEIL3","NEK1","NEK2","NETO2",
  "NEURLB","NEXN","NF2","NOG","NOS1","NOV","NPHP1","NPM3","NQO1",
  "NRG1","NT5DC3","NUAK1","NUDCD1","NUDT1","NUDT11","NUF2","NUSAP1",
  "OAS3","OAT","OCA2","OPC1","OIP5","ORC1L","ORC3L","ORC6L",
  "PALM2-AKAP2","PARVB","PAX3","PBK","PCSKIN","PCYT2","PDAP1",
  "PDCD2L","PDE1C","PDGFA","PDIA3","PDIA4","PDP1","PEG10","PHACTR1",
  "PHACTR3","PHF19","PHLDB2","PIF1","PKIB","PKMYT1","PKP2","PLD5",
  "PLEC","PLK1","PLK4","PLLP","PLSCR1","PNPT1","POLQ","PON3",
  "POU2F2","PPM1K","PPP1R14A","PPP1R15A","PPP2R3B","PPTC7","PRC1",
  "PRIM1","PRKAG2","PRPS1","PRPS2","PRR15","PRRSL","PRSS21","PSAT1",
  "PTCH1","PTGER4","PTHLH","PTPRK","PUS1","PYGB","RAB5C","RAD51",
  "RAD51AP1","RAD51C","RAD54B","RAGE","RAP1GAP2","RCBTB1","RFC3",
  "RFC4","RFC5","RGNEF","RNASEH2A","RTN4R","RTTN","RUNX3","RUVBL1",
  "S100B","SAAL1","SAE1","SRSF9","SHCBP1","SKA1","SKA3","SLC1A5",
  "SLC7A5","SLBP","SMC4","SPAG5","SRSF2","STIL","STK17B","TACC3",
  "TICRR","TIMELESS","TIPIN","TOP2A","TOPBP1","TPBG","TPX2","TRIP13",
  "TTK","TUBB","TUBB4B","TYMS","UBE2C","UBE2T","USP1","WDHD1",
  "ZWINT","ZYX"
)

# Combined differentiated signature
all_dvp_diff <- unique(c(early_diff_genes, late_diff_genes))

message("  earlyDiff genes : ", length(early_diff_genes))
message("  lateDiff genes  : ", length(late_diff_genes))
message("  Progenitor genes: ", length(progenitor_genes_bailey))


# -----------------------------------------------------------------------------
# 5. CALCULATE DvP SCORE PER CELL
# -----------------------------------------------------------------------------
# Method: genefu::sig.score (preferred, identical to Bailey et al.)
# The score is computed as a weighted mean of gene expression, where
# differentiated genes receive weight +1 and progenitor genes weight -1.
# This produces a continuous score per cell on the DvP axis.
#
# Fallback: Seurat AddModuleScore — proxy when genefu is unavailable.
# DvP_proxy = EarlyLate_score - Progenitor_score
#
# Reference (genefu):
#   Haibe-Kains B et al. Bioinformatics. 2012;28(5):701-703.
#   doi:10.1093/bioinformatics/btr611

message("\n=== Calculating DvP score ===")

DefaultAssay(sObj) <- "RNA"
expr_norm <- as.matrix(GetAssayData(sObj, assay = "RNA", layer = "data"))

# We use Seurat's AddModuleScore as a proxy for genefu::sig.score.
# AddModuleScore computes a per-cell enrichment score for a gene list
# relative to a set of background control genes (binned by expression level).
# The DvP score is defined as:
#   DvP_score = score(earlyDiff + lateDiff) − score(Progenitor)
# Positive values → differentiated phenotype
# Negative values → progenitor / stem-like phenotype
#
# Note: genefu::sig.score is not used here because it creates namespace
# conflicts with survival/glmnet in the current session. AddModuleScore
# produces equivalent relative rankings between cells.
#
# Reference (AddModuleScore):
#   Tirosh I et al. Science. 2016;352(6282):189-196.
#   doi:10.1126/science.aad0501

message("  Using AddModuleScore (Seurat) as DvP proxy")

# How many differentiated genes are present in the dataset?
diff_in_data <- intersect(all_dvp_diff,         rownames(sObj))
prog_in_data <- intersect(progenitor_genes_bailey, rownames(sObj))
message("  Differentiated genes in data: ", length(diff_in_data),
        " / ", length(all_dvp_diff))
message("  Progenitor genes in data    : ", length(prog_in_data),
        " / ", length(progenitor_genes_bailey))

sObj <- AddModuleScore(sObj,
  features = list(diff_in_data),
  nbin     = 19,
  name     = "EarlyLate_diff"
)
sObj <- AddModuleScore(sObj,
  features = list(prog_in_data),
  nbin     = 19,
  name     = "Prog_bailey"
)

# DvP score: differentiated - progenitor (signed score)
sObj$DvP_score <- sObj$EarlyLate_diff1 - sObj$Prog_bailey1

message("  DvP score summary:")
print(summary(sObj$DvP_score))


# -----------------------------------------------------------------------------
# 6. VIOLIN — DvP SCORE BY TREATMENT
# -----------------------------------------------------------------------------
message("\n=== DvP score violin by treatment ===")

p_violin <- ggplot(sObj@meta.data,
                   aes(x = treatment, y = DvP_score, fill = treatment)) +
  geom_violin(alpha = 0.85, linewidth = 0.5, trim = FALSE) +
  geom_boxplot(width = 0.15, alpha = 0.5, outlier.shape = NA,
               color = "grey30") +
  geom_jitter(shape = 16, size = 0.4, alpha = 0.15,
              position = position_jitter(0.12)) +
  scale_fill_manual(values = c("fast" = "#E41A1C", "slow" = "#377EB8"),
                    labels = c("fast" = "FMC", "slow" = "SMC")) +
  scale_x_discrete(labels = c("fast" = "FMCs\n(fast)", "slow" = "SMCs\n(slow)")) +
  geom_pwc(
    aes(group = treatment),
    method          = "wilcox_test",
    p.adjust.method = "bonferroni",
    label           = "{p.adj.signif}",
    tip.length      = 0,
    vjust           = 0.2,
    step.increase   = 0.1
  ) +
  labs(
    title    = "DvP score — FMC vs SMC",
    subtitle = "Differentiated (+) vs Progenitor (−) axis (Bailey et al. 2023)",
    x = NULL,
    y = "DvP score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title      = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9),
    axis.text.x     = element_text(face = "bold", size = 11,
                                   color = c("#E41A1C","#377EB8"))
  )

save_plot(p_violin, "LimmaWilcoxon_DvP_violin_byTreatment", width = 4, height = 5)


# -----------------------------------------------------------------------------
# 7. VIOLIN — DvP SCORE BY PATIENT (split by treatment)
# -----------------------------------------------------------------------------
message("\n=== DvP score violin by patient ===")

p_violin_pat <- ggplot(sObj@meta.data,
                       aes(x = patient, y = DvP_score, fill = treatment)) +
  geom_violin(alpha = 0.7, linewidth = 0.4, position = position_dodge(0.8)) +
  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.6,
               position = position_dodge(0.8), color = "grey30") +
  scale_fill_manual(values = c("fast" = "#E41A1C", "slow" = "#377EB8"),
                    labels = c("fast" = "FMC", "slow" = "SMC"),
                    name   = NULL) +
  labs(
    title = "DvP score per patient",
    x = NULL, y = "DvP score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    axis.text.x  = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

save_plot(p_violin_pat, "LimmaWilcoxon_DvP_violin_byPatient", width = 9, height = 5)


# -----------------------------------------------------------------------------
# 8. UMAP COLOURED BY DvP SCORE
# -----------------------------------------------------------------------------
message("\n=== UMAP coloured by DvP score ===")

DefaultAssay(sObj) <- "SCT"

p_umap_dvp <- FeaturePlot(
  sObj,
  features    = "DvP_score",
  reduction   = "umap",
  pt.size     = 0.5,
  order       = TRUE
) +
  scale_color_gradientn(
    colours = c("#1A4A8A","white","#B22222"),
    name    = "DvP score"
  ) +
  labs(title = "DvP score per cell",
       subtitle = "Differentiated (+) | Progenitor (−)") +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio  = 1,
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_umap_dvp, "LimmaWilcoxon_DvP_UMAP_score", width = 6, height = 6)


# -----------------------------------------------------------------------------
# 9. SPEARMAN CORRELATION: gene expression vs DvP score
# -----------------------------------------------------------------------------
# For each gene, compute Spearman correlation with the per-cell DvP score.
# Genes positively correlated with DvP → more expressed in differentiated cells
# Genes negatively correlated with DvP → more expressed in progenitor cells
# This enriches the volcano with biological directionality.

message("\n=== Computing gene-DvP correlations (Spearman) ===")

genes_in_data <- limma_res$gene[limma_res$gene %in% rownames(expr_norm)]
message("  Computing correlations for ", length(genes_in_data), " genes...")

dvp_cor <- sapply(genes_in_data, function(g) {
  cor(expr_norm[g, ], sObj$DvP_score, method = "spearman")
})

dvp_cor_df <- data.frame(
  gene    = names(dvp_cor),
  DvP_cor = as.numeric(dvp_cor),
  stringsAsFactors = FALSE
)

message("  Done.")


# -----------------------------------------------------------------------------
# 10. ANNOTATED VOLCANO — DEGs coloured by DvP class
# -----------------------------------------------------------------------------
# Each DEG is classified as:
#   - DvP: differentiated → member of earlyDiff or lateDiff gene sets
#   - DvP: progenitor     → member of progenitor gene set
#   - Other               → not in any DvP signature
#
# Colours follow Bailey et al. convention:
#   orange (#D97B26) = differentiated, purple (#7B2D8B) = progenitor

message("\n=== DvP-annotated volcano ===")

volcano_dvp <- limma_res %>%
  left_join(dvp_cor_df, by = "gene") %>%
  mutate(
    sig = limma_padj < CUTOFF_PADJ & abs(limma_logFC) > CUTOFF_FC,
    DvP_class = case_when(
      gene %in% all_dvp_diff            ~ "DvP: differentiated",
      gene %in% progenitor_genes_bailey ~ "DvP: progenitor",
      TRUE                              ~ "Other"
    ),
    DvP_class = factor(DvP_class,
                       levels = c("DvP: differentiated",
                                  "DvP: progenitor",
                                  "Other"))
  )

# Label: significant DvP-annotated genes, ranked by score
genes_label_dvp <- volcano_dvp %>%
  filter(sig, DvP_class != "Other") %>%
  mutate(score = -log10(limma_pval) * abs(limma_logFC)) %>%
  arrange(desc(score)) %>%
  slice_head(n = 40) %>%
  pull(gene)

# Also label significant consensus genes not already in DvP lists
genes_label_consensus <- our_consensus[
  !our_consensus %in% genes_label_dvp
][1:min(10, length(our_consensus))]

all_labels <- unique(c(genes_label_dvp, genes_label_consensus))

cols_dvp  <- c("DvP: differentiated" = "#D97B26",
               "DvP: progenitor"     = "#7B2D8B",
               "Other"               = "grey78")
size_dvp  <- c("DvP: differentiated" = 1.8,
               "DvP: progenitor"     = 1.8,
               "Other"               = 0.5)
alpha_dvp <- c("DvP: differentiated" = 0.9,
               "DvP: progenitor"     = 0.9,
               "Other"               = 0.2)

p_volcano_dvp <- volcano_dvp %>%
  arrange(DvP_class == "Other") %>%   # DvP genes rendered on top
  ggplot(aes(x     = limma_logFC,
             y     = -log10(limma_padj),
             color = DvP_class,
             size  = DvP_class,
             alpha = DvP_class,
             label = ifelse(gene %in% all_labels, gene, ""))) +
  geom_point() +
  scale_color_manual(values = cols_dvp,  name = NULL) +
  scale_size_manual( values = size_dvp,  guide = "none") +
  scale_alpha_manual(values = alpha_dvp, guide = "none") +
  geom_text_repel(
    data              = filter(volcano_dvp, gene %in% all_labels),
    size              = 2.6,
    color             = "black",
    max.overlaps      = 60,
    segment.size      = 0.25,
    segment.color     = "grey50",
    box.padding       = 0.4,
    min.segment.length = 0.1,
    force             = 2,
    fontface = ifelse(
      filter(volcano_dvp, gene %in% all_labels)$gene %in% our_consensus,
      "bold", "plain"
    )
  ) +
  geom_vline(xintercept = 0,
             linetype = "solid", color = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.35) +
  scale_x_continuous(breaks = c(-1.5,-1,-0.5,0,0.5,1,1.5)) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1)
  )) +
  labs(
    title    = "FMC vs SMC — DvP annotation",
    subtitle = paste0("limma | ComBat-corrected | padj<0.05, |log2FC|>log2(1.1)\n",
                      "Bold = consensus genes (n=", length(our_consensus), ")"),
    x = "log2FC (fast − slow)",
    y = "-log10(adjusted p-value)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle   = element_text(hjust = 0.5, color = "grey50", size = 9),
    legend.position = c(0.82, 0.88),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key.size   = unit(0.4, "cm"),
    legend.text       = element_text(size = 9),
    aspect.ratio      = 1
  )

save_plot(p_volcano_dvp, "LimmaWilcoxon_DvP_Volcano_annotated", width = 8, height = 8)


# -----------------------------------------------------------------------------
# 11. OVERLAP: CONSENSUS DEGS vs DvP GENE LISTS
# -----------------------------------------------------------------------------
message("\n=== Overlap analysis: consensus DEGs vs DvP signatures ===")

overlap_summary <- data.frame(
  Comparison = c(
    "Consensus ∩ DvP Differentiated (early + late)",
    "Consensus ∩ DvP earlyDiff",
    "Consensus ∩ DvP lateDiff",
    "Consensus ∩ DvP Progenitor"
  ),
  N = c(
    length(intersect(our_consensus, all_dvp_diff)),
    length(intersect(our_consensus, early_diff_genes)),
    length(intersect(our_consensus, late_diff_genes)),
    length(intersect(our_consensus, progenitor_genes_bailey))
  ),
  Genes = c(
    paste(sort(intersect(our_consensus, all_dvp_diff)),           collapse = ", "),
    paste(sort(intersect(our_consensus, early_diff_genes)),       collapse = ", "),
    paste(sort(intersect(our_consensus, late_diff_genes)),        collapse = ", "),
    paste(sort(intersect(our_consensus, progenitor_genes_bailey)),collapse = ", ")
  ),
  stringsAsFactors = FALSE
)

message("\n  Overlap table:")
print(overlap_summary[, 1:2])

write.csv(overlap_summary,
          file.path(OUT_DIR, "LimmaWilcoxon_DvP_overlap_consensus_vs_signatures.csv"),
          row.names = FALSE)
message("  Saved: DvP_overlap_consensus_vs_signatures.csv")


# -----------------------------------------------------------------------------
# 12. UPSET PLOT: consensus DEGs vs DvP classes
# -----------------------------------------------------------------------------
message("\n=== UpSet plot: consensus DEGs vs DvP signatures ===")

# All unique genes across consensus and DvP signatures
all_genes_upset <- unique(c(our_consensus, all_dvp_diff,
                             progenitor_genes_bailey))

upset_dvp_df <- data.frame(
  gene      = all_genes_upset,
  Consensus = all_genes_upset %in% our_consensus,
  Diff      = all_genes_upset %in% all_dvp_diff,
  Progenitor = all_genes_upset %in% progenitor_genes_bailey,
  stringsAsFactors = FALSE
)

p_upset_dvp <- upset(
  upset_dvp_df,
  intersect = c("Consensus","Diff","Progenitor"),
  base_annotations = list(
    "Intersection size" = intersection_size(
      counts = TRUE,
      text   = list(size = 3.5),
      fill   = "#7B2D8B"
    )
  ),
  set_sizes = (
    upset_set_size(
      geom = geom_bar(fill = "#D97B26", width = 0.6),
      filter_intersections = FALSE
    )
  ),
  sort_intersections = "descending",
  sort_sets          = FALSE,
  width_ratio        = 0.25,
  name               = "Gene set overlap"
) +
  labs(
    title    = "Consensus DEGs vs DvP signatures",
    subtitle = "Bailey et al. 2023 | Diff = earlyDiff + lateDiff"
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9)
  )

save_plot(p_upset_dvp, "LimmaWilcoxon_DvP_UpSet_consensus_vs_signatures",
          width = 9, height = 5)


# -----------------------------------------------------------------------------
# 13. HEATMAP — CONSENSUS GENES SEPARATED BY DIRECTION (FMC vs SMC)
#              AND ANNOTATED BY DvP CLASS
# -----------------------------------------------------------------------------
# Rows are split into two blocks:
#   - Block 1 (red title)  : genes upregulated in FMC (fast, logFC > 0)
#   - Block 2 (blue title) : genes upregulated in SMC (slow, logFC < 0)
# Within each block, genes are clustered hierarchically.
# Right annotation shows DvP class (Differentiated / Progenitor / Other).
# This layout directly answers which migration state each gene belongs to
# and how it maps onto the Bailey differentiation axis.

message("\n=== Heatmap — consensus genes by direction + DvP class ===")

# Annotate each consensus gene by expression direction and DvP class
consensus_direction <- scores_combined %>%
  filter(gene %in% our_consensus) %>%
  mutate(
    direction = case_when(
      limma_logFC > 0 ~ "Up in FMC (fast)",
      limma_logFC < 0 ~ "Up in SMC (slow)",
      TRUE            ~ "NS"
    ),
    DvP_class = case_when(
      gene %in% all_dvp_diff            ~ "Differentiated",
      gene %in% progenitor_genes_bailey ~ "Progenitor",
      TRUE                              ~ "Other"
    )
  ) %>%
  arrange(direction, DvP_class, desc(abs(limma_logFC)))

message("  Up in FMC: ",
        sum(consensus_direction$direction == "Up in FMC (fast)"), " genes")
message("  Up in SMC: ",
        sum(consensus_direction$direction == "Up in SMC (slow)"), " genes")

genes_hm_ord  <- intersect(consensus_direction$gene, rownames(expr_norm))
mat_hm        <- expr_norm[genes_hm_ord, ]
mat_hm_sc     <- t(scale(t(mat_hm)))
cap            <- quantile(abs(mat_hm_sc), 0.99, na.rm = TRUE)
mat_hm_sc[mat_hm_sc >  cap] <-  cap
mat_hm_sc[mat_hm_sc < -cap] <- -cap

# Row metadata aligned to matrix row order
row_meta <- consensus_direction %>%
  filter(gene %in% genes_hm_ord) %>%
  arrange(match(gene, genes_hm_ord))

# Right annotation: direction + DvP class
row_ann <- rowAnnotation(
  Direction = row_meta$direction,
  DvP       = row_meta$DvP_class,
  col = list(
    Direction = c("Up in FMC (fast)" = "#E41A1C",
                  "Up in SMC (slow)" = "#377EB8"),
    DvP       = c("Differentiated"   = "#D97B26",
                  "Progenitor"       = "#7B2D8B",
                  "Other"            = "grey70")
  ),
  annotation_name_gp = gpar(fontsize = 9),
  show_legend        = TRUE
)

# Column annotation: treatment + patient
ann_treatment <- factor(sObj$treatment, levels = c("fast", "slow"))
ann_patient   <- factor(sObj$patient)
n_pat         <- length(levels(ann_patient))
col_fun       <- colorRamp2(c(-cap, 0, cap), c("#1A4A8A","white","#B22222"))

hm_dir <- Heatmap(
  mat_hm_sc,
  name                  = "Z-score",
  col                   = col_fun,
  # Split columns by treatment
  column_split          = ann_treatment,
  cluster_columns       = TRUE,
  cluster_column_slices = TRUE,
  show_column_dend      = FALSE,
  show_column_names     = FALSE,
  column_title_gp       = gpar(fontsize = 11, fontface = "bold"),
  column_gap            = unit(3, "mm"),
  # Split rows by direction; cluster within each block
  row_split             = row_meta$direction,
  cluster_rows          = TRUE,
  cluster_row_slices    = FALSE,  # keep FMC block above SMC block
  show_row_dend         = FALSE,
  row_gap               = unit(3, "mm"),
  row_title_gp          = gpar(fontsize = 10, fontface = "bold",
                               col = c("#E41A1C","#377EB8")),
  row_names_gp          = gpar(fontsize = 7.5),
  show_row_names        = TRUE,
  right_annotation      = row_ann,
  top_annotation = HeatmapAnnotation(
    Treatment = ann_treatment,
    Patient   = ann_patient,
    col = list(
      Treatment = c("fast" = "#E41A1C", "slow" = "#377EB8"),
      Patient   = setNames(
        colorRampPalette(brewer.pal(8, "Dark2"))(n_pat),
        levels(ann_patient)
      )
    ),
    annotation_name_gp = gpar(fontsize = 9)
  )
)

save_base_plot_smb(
  draw(hm_dir,
       column_title = paste0(
         "Consensus DEGs — FMC vs SMC (n=", length(genes_hm_ord), " genes)\n",
         "Separated by direction | Annotated by DvP signature (Bailey 2023)"
       )),
  "LimmaWilcoxon_DvP_Heatmap_consensus_byDirection",
  out_dir = OUT_DIR, width = 14, height = 12
)


# -----------------------------------------------------------------------------
# 14. SAVE UPDATED SEURAT OBJECT
# -----------------------------------------------------------------------------
message("\n=== Saving updated Seurat object ===")

sObj@misc$DvP_score_summary  <- summary(sObj$DvP_score)
sObj@misc$DvP_overlap_table  <- overlap_summary
sObj@misc$dvp_cor_df         <- dvp_cor_df

saveRDS(sObj, OUTPUT_RDS)
message("  Saved: ", OUTPUT_RDS)


# -----------------------------------------------------------------------------
# 15. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("  DvP score range : ",
        round(min(sObj$DvP_score, na.rm = TRUE), 3), " — ",
        round(max(sObj$DvP_score, na.rm = TRUE), 3))
message("  Consensus genes : ", length(our_consensus))
message("\n  Overlap with DvP signatures:")
print(overlap_summary[, 1:2])

message("\n  Consensus used: limma ∩ Wilcoxon (n=", length(our_consensus), " genes)")
message("  (vs 4-method consensus: n=",
        length(sObj@misc$DEG_consensus), " genes)")
message("\n  Files generated (prefix: LimmaWilcoxon_):")
message("  LimmaWilcoxon_DvP_violin_byTreatment              [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_violin_byPatient                [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_UMAP_score                      [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_Volcano_annotated               [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_UpSet_consensus_vs_signatures   [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_Heatmap_consensus_byDirection   [.svg | .pdf | .tiff]")
message("  LimmaWilcoxon_DvP_overlap_consensus_vs_signatures.csv")


# -----------------------------------------------------------------------------
# 16. SESSION INFO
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
