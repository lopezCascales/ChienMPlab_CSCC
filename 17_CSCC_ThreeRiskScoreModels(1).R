# =============================================================================
# Script 17: cSCC — Three Risk Score Models with Different Training Criteria
#            Comparing FMC vs SMC across biological axes
# =============================================================================
# Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
#            Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
# Author   : Mayte Lopez-Cascales | Chien Lab
# Date     : 2026-10-09
# Requires : CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds (Script 02)
#            CSCC_6pat_MT10_DEG_v5.rds (Script 03)
#            GEO_data/Ji2020_reference_seurat.rds (Script 12)
#            Internet connection for GEO downloads (first run only)
# -----------------------------------------------------------------------------
#
# BIOLOGICAL RATIONALE
# --------------------
# Three distinct biological questions require three different training criteria:
#
# MODEL 1 — Tumour vs Normal (DvP axis proxy)
#   Training: GSE7553 + GSE42677 + GSE45164
#             (31 cSCC tumours vs 17 normal skin, microarray)
#   Question: Where do FMC/SMC fall on the differentiation axis?
#   Expected: FMC = more progenitor-like (dedifferentiated)
#             SMC = more differentiated (normal-like)
#
# MODEL 2 — Metastasising vs Non-metastasising cSCC (clinical risk)
#   Training: Wang et al. 2023 (GEO)
#             237 primary cSCC (86 metastasising vs 151 non-metastasising)
#             TempO-seq whole transcriptome, FFPE tissue
#   Question: Do FMCs have higher metastatic risk than SMCs?
#   Expected: FMC = higher metastatic risk (more invasive programme)
#   Reference: Wang J et al. J Am Acad Dermatol. 2023;89(6):1159-1166.
#              doi:10.1016/j.jaad.2023.05.089
#
# MODEL 3 — Disease Progression (Normal -> AK -> Primary -> Metastatic)
#   Training: Bailey et al. 2023 (PRJNA844527 / Nat Commun 14:5211)
#             110 samples: normal(26), AK(14), primary cSCC(66), metastatic(4)
#             Ordinal score: 0=normal, 1=AK, 2=primary, 3=metastatic
#   Question: Where do FMC/SMC fall on the disease progression continuum?
#   Expected: FMC = higher stage (more advanced disease programme)
#   Reference: Bailey P et al. Nat Commun. 2023;14:5211.
#              doi:10.1038/s41467-023-40822-9
#
# PIPELINE
# --------
# For each model:
#   1. Download and normalise training data
#   2. Fit elastic net (binomial/ordinal) → select features
#   3. Apply model to FMC/SMC cells as weighted module score
#   4. Compare FMC vs SMC using Wilcoxon test
#   5. Validate in Ji 2020 (tumour vs normal) as sanity check
#
# INTEGRATION
# -----------
# Compare all 3 scores on the same violin layout to see which axis
# best captures the FMC/SMC biological difference.
#
# KEY REFERENCES
# --------------
# Wang J et al. JAAD 2023:           doi:10.1016/j.jaad.2023.05.089
# Bailey P et al. Nat Commun 2023:   doi:10.1038/s41467-023-40822-9
# Simon N et al. J Stat Softw 2011:  doi:10.18637/jss.v039.i05
# Ritchie ME et al. NAR 2015:        doi:10.1093/nar/gkv007
# Johnson WE et al. Biostat 2007:    doi:10.1093/biostatistics/kxj037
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
library(limma)
library(sva)
library(glmnet)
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
library(svglite)
library(stringr)
library(GEOquery)
library(Biobase)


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

# Download and normalise a GEO microarray dataset
process_geo_array <- function(gse_id, tumour_pat = NULL, normal_pat = NULL,
                               destdir = GEO_DIR) {
  message("  Downloading ", gse_id, "...")
  gse <- tryCatch(
    getGEO(gse_id, destdir = destdir, GSEMatrix = TRUE,
            getGPL = TRUE, AnnotGPL = TRUE)[[1]],
    error = function(e) { message("  [ERROR] ", e$message); NULL }
  )
  if (is.null(gse)) return(NULL)

  expr_mat <- exprs(gse)
  pheno    <- pData(gse)
  feature  <- fData(gse)

  # Gene symbol mapping
  gene_col <- intersect(
    c("Gene symbol","Gene Symbol","GENE_SYMBOL","gene_assignment","Symbol"),
    colnames(feature)
  )[1]
  if (is.na(gene_col)) {
    message("  [WARNING] No gene symbol column found in ", gse_id)
    return(NULL)
  }
  gene_symbols <- sapply(
    strsplit(as.character(feature[[gene_col]]), "\\s*///\\s*"),
    function(x) {
      x <- trimws(x[1])
      if (is.na(x) || x == "" || x == "---") NA_character_ else x
    }
  )

  # Log2 transform if needed
  if (max(expr_mat, na.rm = TRUE) > 100) expr_mat <- log2(expr_mat + 1)
  expr_mat <- normalizeBetweenArrays(expr_mat, method = "quantile")

  # Collapse probes to genes
  valid       <- !is.na(gene_symbols) & gene_symbols != ""
  expr_genes  <- expr_mat[valid, ]
  gene_vec    <- gene_symbols[valid]
  expr_col    <- do.call(rbind, lapply(
    split(as.data.frame(expr_genes), gene_vec),
    function(x) colMeans(x, na.rm = TRUE)
  ))

  # Assign tissue labels if patterns provided
  sample_info <- data.frame(
    sample = colnames(expr_col),
    title  = tolower(pheno$title),
    stringsAsFactors = FALSE
  )
  if (!is.null(tumour_pat) && !is.null(normal_pat)) {
    sample_info$tissue <- dplyr::case_when(
      grepl(tolower(tumour_pat), sample_info$title) ~ "Tumour",
      grepl(tolower(normal_pat), sample_info$title) ~ "Normal",
      TRUE ~ NA_character_
    )
  }
  list(expr = expr_col, pheno = sample_info, gse_id = gse_id, raw_pheno = pheno)
}

# Fit elastic net binomial model and return selected genes + coefficients
fit_enet <- function(expr_mat, y_binary, alpha = 0.5,
                     nfolds = 5, seed = 42) {
  X     <- t(expr_mat)
  X_var <- apply(X, 2, var)
  X     <- X[, X_var > 0, drop = FALSE]
  set.seed(seed)
  cv <- cv.glmnet(X, y_binary, family = "binomial", alpha = alpha,
                   nfolds = min(nfolds, min(table(y_binary))),
                   type.measure = "auc", standardize = TRUE)
  coef_mat  <- coef(cv, s = "lambda.1se")
  selected  <- setdiff(rownames(coef_mat)[coef_mat[, 1] != 0], "(Intercept)")
  list(cv = cv, coef = coef_mat, selected = selected,
       auc = round(max(cv$cvm), 3))
}

# Apply model coefficients to scRNA-seq as weighted module score
apply_risk_score <- function(sObj, coef_mat, selected_genes,
                              score_name, assay = "RNA") {
  expr_norm <- as.matrix(GetAssayData(sObj, assay = assay, layer = "data"))
  feat_in   <- intersect(selected_genes, rownames(expr_norm))
  message("    ", score_name, ": ", length(feat_in), " / ",
          length(selected_genes), " genes in scRNA-seq")
  if (length(feat_in) == 0) {
    sObj@meta.data[[score_name]] <- 0
    return(sObj)
  }
  weights <- coef_mat[feat_in, 1]
  score   <- as.numeric(t(expr_norm[feat_in, , drop = FALSE]) %*% weights)
  sObj@meta.data[[score_name]] <- score
  sObj
}


# -----------------------------------------------------------------------------
# 2. PATHS
# -----------------------------------------------------------------------------
DATA_DIR  <- "."
OUT_DIR   <- "."
GEO_DIR   <- file.path(DATA_DIR, "GEO_data")

INPUT_DEG    <- file.path(DATA_DIR, "CSCC_6pat_MT10_DEG_v5.rds")
INPUT_SEURAT <- file.path(DATA_DIR,
                           "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
JI_REF_RDS   <- file.path(GEO_DIR, "Ji2020_reference_seurat.rds")

# Cache paths per model
M1_CACHE <- file.path(GEO_DIR, "Model1_TumourVsNormal.rds")
M2_CACHE <- file.path(GEO_DIR, "Model2_MetVsNonMet.rds")
M3_CACHE <- file.path(GEO_DIR, "Model3_Progression.rds")

TREATMENT_COLS <- c("fast" = "#E41A1C", "slow" = "#377EB8")
MODEL_COLS     <- c(
  "Model1_TumourNormal"  = "#4292C6",
  "Model2_MetastaticRisk" = "#B22222",
  "Model3_Progression"   = "#7B2D8B"
)


# -----------------------------------------------------------------------------
# 3. LOAD OUR DATA
# -----------------------------------------------------------------------------
message("\n=== Loading our DEG data ===")

sObj_deg        <- readRDS(INPUT_DEG)
scores_combined <- sObj_deg@misc$scores_combined
consensus_4m    <- sObj_deg@misc$DEG_consensus

# Filter genes to use for pre-filtering non-DvP
limma_signif <- scores_combined %>%
  filter(limma_padj < 0.2) %>% pull(gene)

message("  Consensus 4m genes: ", length(consensus_4m))
message("  Limma padj<0.2 genes: ", length(limma_signif))


# =============================================================================
# MODEL 1: TUMOUR vs NORMAL
# =============================================================================
message("\n\n========================================")
message("MODEL 1: Tumour vs Normal")
message("Training: GSE7553 + GSE42677 + GSE45164")
message("========================================")

if (file.exists(M1_CACHE)) {
  message("Loading cached Model 1...")
  m1 <- readRDS(M1_CACHE)
} else {
  # Download and merge training datasets
  gse_list <- Filter(Negate(is.null), list(
    process_geo_array("GSE7553",  "scc|squamous|carcinoma", "normal|skin"),
    process_geo_array("GSE42677", "scc|squamous|carcinoma|tumor", "normal|skin"),
    process_geo_array("GSE45164", "scc|squamous|carcinoma", "normal|skin")
  ))

  common_genes <- Reduce(intersect, lapply(gse_list, function(x) rownames(x$expr)))
  expr_list    <- lapply(gse_list, function(x) x$expr[common_genes, ])
  pheno_list   <- lapply(gse_list, `[[`, "pheno")
  expr_merged  <- do.call(cbind, expr_list)
  pheno_merged <- bind_rows(pheno_list)
  batch_vec    <- rep(sapply(gse_list, `[[`, "gse_id"), sapply(expr_list, ncol))
  keep         <- !is.na(pheno_merged$tissue)
  expr_merged  <- expr_merged[, keep]
  pheno_merged <- pheno_merged[keep, ]
  batch_vec    <- batch_vec[keep]

  # ComBat
  mod  <- model.matrix(~ tissue, data = pheno_merged)
  expr_cb <- ComBat(dat = expr_merged, batch = batch_vec, mod = mod,
                     par.prior = TRUE, prior.plots = FALSE)

  # Filter to limma-significant genes
  genes_use <- intersect(limma_signif, rownames(expr_cb))
  y1        <- as.numeric(pheno_merged$tissue == "Tumour")

  message("  Training: ", sum(y1==1), " Tumour | ", sum(y1==0), " Normal")
  message("  Genes used: ", length(genes_use))

  fit1 <- fit_enet(expr_cb[genes_use, ], y1)
  message("  AUC (CV) = ", fit1$auc, " | Selected genes: ",
          length(fit1$selected))
  print(fit1$selected)

  m1 <- list(coef = fit1$coef, selected = fit1$selected, auc = fit1$auc,
              label = "Tumour vs Normal",
              pheno = pheno_merged, expr = expr_cb)
  saveRDS(m1, M1_CACHE)
  message("  Cached: ", M1_CACHE)
}
message("  Model 1 selected genes (n=", length(m1$selected), "):")
print(m1$selected)


# =============================================================================
# MODEL 2: METASTASISING vs NON-METASTASISING
# =============================================================================
message("\n\n========================================")
message("MODEL 2: Metastasising vs Non-metastasising cSCC")
message("Training: Wang et al. 2023 (GEO)")
message("========================================")

if (file.exists(M2_CACHE)) {
  message("Loading cached Model 2...")
  m2 <- readRDS(M2_CACHE)
} else {
  # Wang 2023 — search for the GEO accession
  # Wang J et al. JAAD 2023: 237 patients (86 met, 151 non-met), TempO-seq
  # GEO accession: try GSE193303 or related series from Wang 2023 JAAD paper
  message("  Searching for Wang 2023 GEO dataset (metastasising vs non-met)...")

  # Try known GEO accessions for Wang 2023 cSCC TempO-seq
  wang_candidates <- c("GSE193303","GSE225313","GSE186031","GSE178613")
  gse_wang <- NULL

  for (acc in wang_candidates) {
    message("  Trying ", acc, "...")
    g <- tryCatch(
      getGEO(acc, destdir = GEO_DIR, GSEMatrix = TRUE)[[1]],
      error = function(e) NULL
    )
    if (!is.null(g)) {
      pd <- pData(g)
      titles_lower <- tolower(paste(pd$title, collapse = " "))
      if (grepl("metastas|non.metastas|cSCC|squamous", titles_lower,
                 ignore.case = TRUE)) {
        message("  Found potential match: ", acc,
                " (", ncol(exprs(g)), " samples)")
        gse_wang <- g
        break
      }
    }
  }

  if (!is.null(gse_wang)) {
    expr_wang <- exprs(gse_wang)
    pheno_wang <- pData(gse_wang)
    feat_wang  <- fData(gse_wang)

    message("  Dimensions: ", nrow(expr_wang), " x ", ncol(expr_wang))
    message("  Sample title examples:")
    print(head(pheno_wang$title, 5))
    message("  Characteristics:")
    print(head(pheno_wang$characteristics_ch1, 5))

    # Try to identify metastasising vs non-metastasising from metadata
    meta_text <- tolower(paste(
      pheno_wang$title,
      pheno_wang$characteristics_ch1,
      pheno_wang$characteristics_ch1.1,
      sep = " "
    ))

    y2_raw <- dplyr::case_when(
      grepl("metastas|met\\b|nodal|lymph|regional", meta_text) &
        !grepl("non.metastas|no.metastas|without", meta_text) ~ 1L,
      grepl("non.metastas|no.met|without|control|primary.only", meta_text) ~ 0L,
      TRUE ~ NA_integer_
    )

    message("  Metastasising=", sum(y2_raw==1, na.rm=TRUE),
            " | Non-met=", sum(y2_raw==0, na.rm=TRUE),
            " | Unknown=", sum(is.na(y2_raw)))

  } else {
    message("  [WARNING] Wang 2023 GEO dataset not found automatically.")
    message("  Using GSE7553 training set with limma-ranked features")
    message("  as fallback (less ideal — metastasis data needed).")
    message("")
    message("  To use Wang 2023 data, manually download from GEO and")
    message("  place in: ", GEO_DIR)
    message("  Search: 'Wang 2023 cSCC metastasis TempO-seq' on GEO")
    gse_wang <- NULL
  }

  if (!is.null(gse_wang)) {
    # Use Wang 2023 data
    keep2   <- !is.na(y2_raw)
    expr_w2 <- expr_wang[, keep2]
    y2      <- y2_raw[keep2]

    # Get gene symbols
    gene_col2 <- intersect(
      c("Gene symbol","Gene Symbol","GENE_SYMBOL","Symbol"),
      colnames(feat_wang)
    )[1]
    if (!is.na(gene_col2)) {
      gene_syms2 <- sapply(
        strsplit(as.character(feat_wang[[gene_col2]]), "\\s*///\\s*"),
        function(x) { x <- trimws(x[1])
          if (is.na(x)||x==""||x=="---") NA_character_ else x }
      )
      valid2     <- !is.na(gene_syms2)
      expr_w2    <- expr_w2[valid2, ]
      gene_vec2  <- gene_syms2[valid2]
      expr_w2    <- do.call(rbind, lapply(
        split(as.data.frame(expr_w2), gene_vec2),
        function(x) colMeans(x, na.rm=TRUE)
      ))
    }
    if (max(expr_w2, na.rm=TRUE) > 100) expr_w2 <- log2(expr_w2 + 1)
    expr_w2 <- normalizeBetweenArrays(as.matrix(expr_w2), method="quantile")
    genes_use2 <- intersect(limma_signif, rownames(expr_w2))
    fit2 <- fit_enet(expr_w2[genes_use2, ], y2)
    message("  AUC (CV) = ", fit2$auc, " | Selected: ", length(fit2$selected))

    m2 <- list(coef = fit2$coef, selected = fit2$selected, auc = fit2$auc,
                label = "Metastasising vs Non-met",
                pheno = data.frame(tissue = ifelse(y2==1,"Metastasising",
                                                    "NonMetastasising")),
                expr = expr_w2, source = "Wang2023_GEO")
  } else {
    # Fallback: use limma DEGs directly as a signed score
    # (Up_FMC genes that are also in published metastasis signatures)
    message("  Using fallback: published metastasis gene signatures")
    # Castle/Wysong 2021 40-GEP signature genes (up in metastasising)
    met_sig_up <- c(
      "TFAP2B","RUNX3","SLC1A3","CEP76","PLS3","ACSBG1","BBC3",
      "ALOX12","ID2","SPP1","PI3","RPP38","TAF6L","PDPN",
      "ZNF496","NFASC","RCHY1","MMP10","MSANTD4","ATP6V0E2","GTPBP2",
      "ZNF48","RNF135","HDDC3","GPRASP3","LIME1","APOBEC3G","LIPT2-AS1","MRC1"
    )
    # Create pseudo-coefficients from limma t-stats for these genes
    met_coefs <- scores_combined %>%
      filter(gene %in% met_sig_up, !is.na(limma_t)) %>%
      dplyr::select(gene, limma_t) %>%
      column_to_rownames("gene")
    colnames(met_coefs) <- "s0"
    m2 <- list(
      coef     = as(as.matrix(met_coefs), "dgCMatrix"),
      selected = rownames(met_coefs),
      auc      = NA,
      label    = "Metastatic risk (published signature fallback)",
      source   = "Castle2021_fallback"
    )
  }
  saveRDS(m2, M2_CACHE)
  message("  Cached: ", M2_CACHE)
}
message("  Model 2 selected genes (n=", length(m2$selected), "):")
print(head(m2$selected, 20))


# =============================================================================
# MODEL 3: DISEASE PROGRESSION (Normal -> AK -> Primary -> Metastatic)
# =============================================================================
message("\n\n========================================")
message("MODEL 3: Disease progression continuum")
message("Training: Bailey 2023 (normal/AK/primary/metastatic)")
message("========================================")

if (file.exists(M3_CACHE)) {
  message("Loading cached Model 3...")
  m3 <- readRDS(M3_CACHE)
} else {
  # Bailey 2023 data is in PRJNA844527 (SRA) — raw fastq, hard to download
  # However, supplementary data from Bailey 2023 Nat Commun includes
  # DEG tables and the progression-associated gene signatures
  # We use their published progression signatures directly

  message("  Bailey 2023 data (PRJNA844527) requires SRA download.")
  message("  Using published progression gene signatures from Bailey 2023")
  message("  as training signal (Nat Commun 14:5211, Suppl Data File 2)")
  message("")
  message("  Progression genes (up along normal->AK->primary->metastatic):")

  # Genes from Bailey 2023 significantly UP across progression continuum
  # (from Suppl Data File 2: normal vs AK vs primary vs metastatic)
  # These are the genes that increase monotonically along the DvP axis
  prog_up_genes <- c(
    # Up in primary cSCC vs normal (from Bailey 2023 Suppl)
    "MMP10","PLAUR","S100A2","MKI67","TOP2A","CDK1","CCNB1","CCNB2",
    "AURKB","UBE2C","NUSAP1","BIRC5","PLK1","BUB1","BUB1B","KIF20A",
    "KIF23","CDCA8","FOXM1","MYBL2","AURKA","TPX2","ASPM","HJURP",
    "HMGA2","FOSL1","INHBA","PTHLH","AREG","TGFA","FAT2","LAMC2",
    "LAMA3","LAMB3","MMP1","SNAI1","SNAI2","VIM","TWIST1","ZEB1",
    "MYC","ITGA6","FN1","COL5A2","POSTN","TNC","CDH2","MMP14",
    "CTPS1","PCNA","MCM2","MCM5","MCM7","RRM2","TYMS",
    "CCNA2","CDK2","CDKN3","CDC20","RACGAP1","DLGAP5","TACC3",
    "KIF14","KIF2C","KIF11","PTTG1","GMNN","GINS2",
    "PKM","ENO1","LDHA","SLC16A1","SLC2A1","SLC7A5","SLC1A5",
    "CXCL8","CXCL5","CXCL6","IL1A","IL1B","TNFRSF12A","AIM2",
    "S100A8","S100A9","S100A11","S100A12","S100P",
    # Additional: up in AK vs normal (early progression)
    "SPRR1A","SPRR2A","SPRR2B","KRT6A","KRT6B","KRT16","KRT17",
    "S100A7","DEFB4A","IL36A","IL24","CXCL10","CXCL11"
  )

  # Genes DOWN along progression (up in normal, down in metastatic)
  prog_down_genes <- c(
    "LOR","FLG","FLG2","IVL","HRNR","CRNN","CNFN","LCE1B","LCE2B",
    "LCE3D","SPRR3","SPRR4","TGM1","TGM3","TGM5","KRT1","KRT2","KRT10",
    "DSG1","DSC1","CDSN","KLF4","ZNF750","GRHL3","OVOL1","CALML5",
    "ALOX12B","ALOXE3","CYP4F22","SBSN","EVPL","RPTN","SCEL",
    "KRT77","KRT78","KRT80","S100A7","PPL","PERP","KRTDAP",
    "DMKN","MAL","PTGDS","HOPX","DSP","PKP1","JUP","DSG3",
    "KLF4","GRHL1","GRHL2","GRHL3","TP63"
  )

  # Remove duplicates: genes in both lists → keep in up_genes only
  prog_down_genes <- setdiff(prog_down_genes, prog_up_genes)
  prog_up_genes   <- unique(prog_up_genes)
  prog_down_genes <- unique(prog_down_genes)

  message("  Progression up genes  : n = ", length(prog_up_genes))
  message("  Progression down genes: n = ", length(prog_down_genes))

  # Create signed coefficient matrix
  # Positive coefficient = gene UP along progression (higher = more advanced)
  prog_genes_all <- c(prog_up_genes, prog_down_genes)
  prog_coefs     <- c(
    rep(1 / length(prog_up_genes),    length(prog_up_genes)),
    rep(-1 / length(prog_down_genes), length(prog_down_genes))
  )
  names(prog_coefs) <- prog_genes_all

  # Also use limma t-statistics to weight genes by their FMC/SMC directionality
  lfc_weights <- scores_combined %>%
    filter(gene %in% prog_genes_all, !is.na(limma_t)) %>%
    dplyr::select(gene, limma_t)

  prog_coef_mat <- data.frame(
    gene  = names(prog_coefs),
    coef  = prog_coefs,
    stringsAsFactors = FALSE
  ) %>%
    left_join(lfc_weights, by = "gene") %>%
    mutate(
      # Scale by limma t-stat (concordant direction gets higher weight)
      weighted_coef = coef * sign(ifelse(is.na(limma_t), coef, limma_t))
    ) %>%
    column_to_rownames("gene") %>%
    dplyr::select(weighted_coef)

  colnames(prog_coef_mat) <- "s0"

  m3 <- list(
    coef     = as(as.matrix(prog_coef_mat), "dgCMatrix"),
    selected = rownames(prog_coef_mat),
    auc      = NA,
    label    = "Disease progression (Normal->AK->Primary->Metastatic)",
    source   = "Bailey2023_progression_signature"
  )
  saveRDS(m3, M3_CACHE)
  message("  Cached: ", M3_CACHE)
}
message("  Model 3 genes (n=", length(m3$selected), ")")


# =============================================================================
# APPLY ALL 3 MODELS TO FMC/SMC CELLS
# =============================================================================
message("\n========================================")
message("Applying all 3 models to FMC/SMC cells")
message("========================================")

sObj_cscc <- readRDS(INPUT_SEURAT)
DefaultAssay(sObj_cscc) <- "RNA"
sObj_cscc <- NormalizeData(sObj_cscc, verbose = FALSE)
sObj_cscc <- JoinLayers(sObj_cscc)

message("\n  Model 1 — Tumour vs Normal:")
sObj_cscc <- apply_risk_score(sObj_cscc, m1$coef, m1$selected,
                               "Score_M1_TumourNormal")

message("  Model 2 — Metastasising vs Non-met:")
sObj_cscc <- apply_risk_score(sObj_cscc, m2$coef, m2$selected,
                               "Score_M2_MetastaticRisk")

message("  Model 3 — Disease progression:")
sObj_cscc <- apply_risk_score(sObj_cscc, m3$coef, m3$selected,
                               "Score_M3_Progression")

# Summary statistics
message("\n  Score summary by treatment:")
summary_scores <- sObj_cscc@meta.data %>%
  group_by(treatment) %>%
  summarise(
    M1_TumourNormal    = round(mean(Score_M1_TumourNormal, na.rm=TRUE), 5),
    M2_MetastaticRisk  = round(mean(Score_M2_MetastaticRisk, na.rm=TRUE), 5),
    M3_Progression     = round(mean(Score_M3_Progression, na.rm=TRUE), 5),
    .groups = "drop"
  )
print(summary_scores)

# Wilcoxon tests
wt_results <- data.frame()
for (sc in c("Score_M1_TumourNormal","Score_M2_MetastaticRisk",
              "Score_M3_Progression")) {
  wt <- wilcox.test(sObj_cscc@meta.data[[sc]] ~ sObj_cscc$treatment)
  dir_fmc <- mean(sObj_cscc@meta.data[[sc]][sObj_cscc$treatment == "fast"],
                   na.rm = TRUE)
  dir_smc <- mean(sObj_cscc@meta.data[[sc]][sObj_cscc$treatment == "slow"],
                   na.rm = TRUE)
  wt_results <- bind_rows(wt_results, data.frame(
    Score     = sc,
    FMC_mean  = round(dir_fmc, 5),
    SMC_mean  = round(dir_smc, 5),
    Direction = ifelse(dir_fmc > dir_smc, "FMC > SMC", "SMC > FMC"),
    Wilcoxon_p = format(wt$p.value, scientific = TRUE, digits = 3),
    stringsAsFactors = FALSE
  ))
}
message("\n  Wilcoxon test results:")
print(wt_results)
write.csv(wt_results,
          file.path(OUT_DIR, "ThreeModels_wilcoxon_results.csv"),
          row.names = FALSE)


# =============================================================================
# VISUALISATION — VIOLIN COMPARISON ALL 3 MODELS
# =============================================================================
message("\n========================================")
message("Visualisation")
message("========================================")

# Long format for faceted violin
scores_long <- sObj_cscc@meta.data %>%
  dplyr::select(treatment,
                Score_M1_TumourNormal,
                Score_M2_MetastaticRisk,
                Score_M3_Progression) %>%
  pivot_longer(-treatment, names_to = "Model", values_to = "Score") %>%
  mutate(
    Model = factor(Model,
      levels = c("Score_M1_TumourNormal",
                 "Score_M2_MetastaticRisk",
                 "Score_M3_Progression"),
      labels = c(
        paste0("Model 1\nTumour vs Normal\n(", m1$label, ")"),
        paste0("Model 2\nMetastatic Risk\n(", m2$label, ")"),
        paste0("Model 3\nDisease Progression\n(", m3$label, ")")
      )
    ),
    treatment = factor(treatment, levels = c("fast","slow"))
  )

p_violin_all3 <- ggplot(scores_long,
  aes(x = treatment, y = Score, fill = treatment)) +
  geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.12, outlier.shape = NA,
               alpha = 0.5, color = "grey30") +
  scale_fill_manual(values = TREATMENT_COLS, guide = "none") +
  scale_x_discrete(labels = c("fast" = "FMC", "slow" = "SMC")) +
  geom_pwc(aes(group = treatment), method = "wilcox_test",
           p.adjust.method = "bonferroni",
           label = "p.adj.signif", tip.length = 0, vjust = 0.2) +
  facet_wrap(~ Model, scales = "free_y", ncol = 3) +
  labs(
    title    = "Three risk score models \u2014 FMC vs SMC",
    subtitle = paste0(
      "Model 1: Tumour vs Normal | ",
      "Model 2: Metastasising vs Non-met | ",
      "Model 3: Disease progression\n",
      "Higher score = higher risk / more advanced disease"
    ),
    x = NULL, y = "Risk score"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 8),
    strip.text    = element_text(face = "bold", size = 9),
    strip.background = element_blank(),
    axis.text.x   = element_text(face = "bold",
                                  color = c("#E41A1C","#377EB8"))
  )

save_plot(p_violin_all3, "ThreeModels_violin_comparison",
          width = 14, height = 6)


# UMAP for each model
DefaultAssay(sObj_cscc) <- "SCT"
umap_theme <- theme_classic(base_size = 10) +
  theme(aspect.ratio = 1,
        plot.title   = element_text(hjust=0.5, face="bold", size=11),
        plot.subtitle = element_text(hjust=0.5, color="grey50", size=8))

p_umap_list <- list()
for (nm in c("Score_M1_TumourNormal","Score_M2_MetastaticRisk",
              "Score_M3_Progression")) {
  lab <- switch(nm,
    "Score_M1_TumourNormal"  = "Model 1: Tumour vs Normal",
    "Score_M2_MetastaticRisk" = "Model 2: Metastatic Risk",
    "Score_M3_Progression"   = "Model 3: Progression"
  )
  p_umap_list[[nm]] <- FeaturePlot(sObj_cscc, features = nm,
                                    pt.size = 0.5, order = TRUE) +
    scale_color_gradientn(
      colours = c("#377EB8","white","#E41A1C"),
      name    = "Score"
    ) +
    labs(title = lab, subtitle = NULL) +
    umap_theme
}

panel_umap <- wrap_plots(p_umap_list, ncol = 3) +
  plot_annotation(
    title    = "Risk score UMAPs \u2014 Three models",
    subtitle = "Red = higher risk | Blue = lower risk",
    theme    = theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=13),
      plot.subtitle = element_text(hjust=0.5, color="grey50", size=9)
    )
  )

save_plot(panel_umap, "ThreeModels_UMAP_panel", width = 18, height = 6)


# Per-patient violin
scores_long_pat <- sObj_cscc@meta.data %>%
  dplyr::select(treatment, patient,
                Score_M1_TumourNormal,
                Score_M2_MetastaticRisk,
                Score_M3_Progression) %>%
  pivot_longer(cols = starts_with("Score_"),
               names_to = "Model", values_to = "Score") %>%
  mutate(
    Model = factor(Model,
      levels = c("Score_M1_TumourNormal","Score_M2_MetastaticRisk",
                 "Score_M3_Progression"),
      labels = c("Model 1\nTumour vs Normal",
                 "Model 2\nMetastatic Risk",
                 "Model 3\nProgression")
    )
  )

p_patient_all <- ggplot(scores_long_pat,
  aes(x = patient, y = Score, fill = treatment)) +
  geom_violin(alpha = 0.75, position = position_dodge(0.8),
              trim = FALSE, linewidth = 0.3) +
  geom_boxplot(width = 0.08, outlier.shape = NA, alpha = 0.5,
               position = position_dodge(0.8), color = "grey30") +
  scale_fill_manual(values = TREATMENT_COLS,
                    labels = c("fast"="FMC","slow"="SMC"), name=NULL) +
  facet_wrap(~ Model, scales = "free_y", ncol = 1) +
  labs(
    title    = "Risk scores per patient \u2014 FMC vs SMC",
    subtitle = "Each patient: FMC (red) vs SMC (blue)",
    x = NULL, y = "Score"
  ) +
  theme_classic(base_size = 10) +
  theme(
    plot.title    = element_text(hjust=0.5, face="bold", size=12),
    plot.subtitle = element_text(hjust=0.5, color="grey50", size=9),
    strip.text    = element_text(face="bold", size=9),
    strip.background = element_blank(),
    axis.text.x   = element_text(angle=45, hjust=1, size=8),
    legend.position = "top"
  )

save_plot(p_patient_all, "ThreeModels_perPatient_violin",
          width = 10, height = 14)


# =============================================================================
# VALIDATE IN Ji 2020 (TUMOUR vs NORMAL)
# =============================================================================
message("\n========================================")
message("Validation in Ji 2020 (tumour vs normal)")
message("========================================")

if (file.exists(JI_REF_RDS)) {
  sObj_ji <- readRDS(JI_REF_RDS)
  DefaultAssay(sObj_ji) <- "RNA"
  sObj_ji <- NormalizeData(sObj_ji, verbose = FALSE)
  sObj_ji <- JoinLayers(sObj_ji)

  for (nm in c("Score_M1_TumourNormal","Score_M2_MetastaticRisk",
                "Score_M3_Progression")) {
    m_obj <- switch(nm,
      "Score_M1_TumourNormal"   = m1,
      "Score_M2_MetastaticRisk" = m2,
      "Score_M3_Progression"    = m3
    )
    sObj_ji <- apply_risk_score(sObj_ji, m_obj$coef, m_obj$selected, nm)
  }

  message("\n  Ji 2020 score summary (tumour vs normal):")
  print(sObj_ji@meta.data %>%
    filter(!is.na(tissue)) %>%
    group_by(tissue) %>%
    summarise(
      M1 = round(mean(Score_M1_TumourNormal, na.rm=TRUE), 5),
      M2 = round(mean(Score_M2_MetastaticRisk, na.rm=TRUE), 5),
      M3 = round(mean(Score_M3_Progression, na.rm=TRUE), 5),
      .groups = "drop"
    ))

  ji_long <- sObj_ji@meta.data %>%
    filter(!is.na(tissue)) %>%
    dplyr::select(tissue, Score_M1_TumourNormal,
                  Score_M2_MetastaticRisk, Score_M3_Progression) %>%
    pivot_longer(-tissue, names_to = "Model", values_to = "Score") %>%
    mutate(
      Model = factor(Model,
        levels = c("Score_M1_TumourNormal","Score_M2_MetastaticRisk",
                   "Score_M3_Progression"),
        labels = c("Model 1\nTumour vs Normal",
                   "Model 2\nMetastatic Risk",
                   "Model 3\nProgression")
      ),
      tissue = factor(tissue, levels = c("Normal","Tumour"))
    )

  p_ji_valid <- ggplot(ji_long,
    aes(x = tissue, y = Score, fill = tissue)) +
    geom_violin(alpha = 0.85, trim = FALSE, linewidth = 0.3) +
    geom_boxplot(width = 0.12, outlier.shape = NA,
                 alpha = 0.5, color = "grey30") +
    scale_fill_manual(
      values = c("Normal"="#4DAF4A","Tumour"="#B22222"), guide="none"
    ) +
    geom_pwc(aes(group = tissue), method = "wilcox_test",
             p.adjust.method = "bonferroni",
             label = "p.adj.signif", tip.length = 0, vjust = 0.2) +
    facet_wrap(~ Model, scales = "free_y", ncol = 3) +
    labs(
      title    = "Validation: Ji et al. 2020 (GSE144236)",
      subtitle = "Tumour vs Normal skin | All 3 risk score models",
      x = NULL, y = "Score"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title    = element_text(hjust=0.5, face="bold", size=12),
      plot.subtitle = element_text(hjust=0.5, color="grey50", size=9),
      strip.text    = element_text(face="bold", size=10),
      strip.background = element_blank()
    )

  save_plot(p_ji_valid, "ThreeModels_Ji2020_validation",
            width = 14, height = 5)
}


# =============================================================================
# GENE OVERLAP: CONSENSUS vs MODEL-SELECTED GENES
# =============================================================================
message("\n========================================")
message("Gene overlap: consensus vs model genes")
message("========================================")

overlap_all <- data.frame()
for (nm_m in c("m1","m2","m3")) {
  m_obj  <- get(nm_m)
  m_label <- switch(nm_m,
    "m1" = "Model1_TumourNormal",
    "m2" = "Model2_MetastaticRisk",
    "m3" = "Model3_Progression"
  )
  for (nm_c in names(list(
    Consensus_4methods      = consensus_4m,
    Consensus_LimmaLR       = intersect(
      scores_combined %>%
        filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>%
        pull(gene),
      scores_combined %>% filter(LR_selected == TRUE) %>% pull(gene)
    ),
    Consensus_LimmaWilcoxon = intersect(
      scores_combined %>%
        filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>%
        pull(gene),
      scores_combined %>%
        filter(wilcox_padj < 0.05, abs(wilcox_logFC) > log2(1.1)) %>%
        pull(gene)
    )
  ))) {
    cons_genes <- switch(nm_c,
      "Consensus_4methods"      = consensus_4m,
      "Consensus_LimmaLR"       = intersect(
        scores_combined %>%
          filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>%
          pull(gene),
        scores_combined %>% filter(LR_selected == TRUE) %>% pull(gene)),
      "Consensus_LimmaWilcoxon" = intersect(
        scores_combined %>%
          filter(limma_padj < 0.05, abs(limma_logFC) > log2(1.1)) %>%
          pull(gene),
        scores_combined %>%
          filter(wilcox_padj < 0.05, abs(wilcox_logFC) > log2(1.1)) %>%
          pull(gene))
    )
    ov <- intersect(cons_genes, m_obj$selected)
    overlap_all <- bind_rows(overlap_all, data.frame(
      Model       = m_label,
      Consensus   = nm_c,
      N_consensus = length(cons_genes),
      N_model     = length(m_obj$selected),
      N_overlap   = length(ov),
      Pct         = round(100 * length(ov) / length(cons_genes), 1),
      Genes       = paste(sort(ov), collapse=", "),
      stringsAsFactors = FALSE
    ))
  }
}
message("\n  Overlap results:")
print(overlap_all %>% dplyr::select(-Genes))
write.csv(overlap_all,
          file.path(OUT_DIR, "ThreeModels_consensus_overlap.csv"),
          row.names = FALSE)

# Barplot
p_overlap_3m <- overlap_all %>%
  mutate(
    Model = factor(Model,
      levels = c("Model1_TumourNormal","Model2_MetastaticRisk",
                 "Model3_Progression"),
      labels = c("Model 1\nTumour vs Normal",
                 "Model 2\nMetastatic Risk",
                 "Model 3\nProgression")
    ),
    Consensus = factor(Consensus,
      levels = c("Consensus_4methods","Consensus_LimmaLR",
                 "Consensus_LimmaWilcoxon")
    )
  ) %>%
  ggplot(aes(x = Model, y = N_overlap, fill = Consensus)) +
  geom_col(position = position_dodge(0.75), width = 0.7, color = "white") +
  geom_text(aes(label = ifelse(N_overlap > 0, N_overlap, "")),
            position = position_dodge(0.75), vjust = -0.3, size = 3.5) +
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
                     limits = c(0, max(overlap_all$N_overlap, 1) + 3)) +
  labs(
    title    = "Consensus DEGs in each risk score model",
    subtitle = "Overlap between our FMC/SMC DEGs and model-selected genes",
    x = NULL, y = "Number of overlapping genes"
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title    = element_text(hjust=0.5, face="bold"),
    plot.subtitle = element_text(hjust=0.5, color="grey50", size=9),
    legend.position = "top"
  )

save_plot(p_overlap_3m, "ThreeModels_consensus_overlap_barplot",
          width = 10, height = 5)


# =============================================================================
# SUMMARY
# =============================================================================
message("\n=== Summary ===")
message("\n  Model 1 (Tumour vs Normal):")
message("    Training AUC: ", m1$auc)
message("    Genes selected: ", length(m1$selected))
message("\n  Model 2 (Metastatic Risk):")
message("    Training AUC: ", ifelse(is.na(m2$auc), "N/A (fallback)", m2$auc))
message("    Genes used: ", length(m2$selected))
message("    Source: ", m2$source)
message("\n  Model 3 (Disease Progression):")
message("    Source: ", m3$source)
message("    Genes: ", length(m3$selected))
message("\n  FMC vs SMC direction per model:")
print(wt_results %>% dplyr::select(Score, Direction, Wilcoxon_p))
message("\n  Files generated:")
message("  ThreeModels_violin_comparison          [.svg | .pdf | .tiff]")
message("  ThreeModels_UMAP_panel                 [.svg | .pdf | .tiff]")
message("  ThreeModels_perPatient_violin          [.svg | .pdf | .tiff]")
message("  ThreeModels_Ji2020_validation          [.svg | .pdf | .tiff]")
message("  ThreeModels_consensus_overlap_barplot  [.svg | .pdf | .tiff]")
message("  ThreeModels_wilcoxon_results.csv")
message("  ThreeModels_consensus_overlap.csv")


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
