# =============================================================================
# Script 07: CSCC scRNA-seq — Gene Set Enrichment Analysis (GSEA)
#            Three consensus gene sets: 4-method, limma∩LR, limma∩Wilcoxon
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
# GSEA tests whether predefined gene sets (pathways, biological processes)
# are enriched at the top or bottom of a ranked gene list, providing
# pathway-level interpretation of transcriptional differences between
# FMCs and SMCs. Unlike overrepresentation analysis (ORA), GSEA uses the
# full ranked gene list and does not require a significance cutoff.
#
# THREE CONSENSUS GENE SETS COMPARED
# ------------------------------------
# The ranked gene list (limma t-statistic) is the SAME for all three runs.
# What differs is which genes are highlighted as "leading edge" and how
# we interpret enrichment in the context of each consensus:
#
#   1. Consensus_4methods : limma ∩ Wilcoxon ∩ LR ∩ LSVC  (n=44)
#      → Maximum specificity. Every gene confirmed by 4 orthogonal methods.
#
#   2. Consensus_LimmaLR  : limma ∩ LR (LASSO)
#      → Statistical + predictive consensus. Genes significant in limma
#        AND selected by penalised logistic regression.
#
#   3. Consensus_LimmaWilcoxon : limma ∩ Wilcoxon
#      → Parametric + non-parametric consensus. Broadest set, captures
#        genes robustly detected by two independent statistical tests.
#
# GSEA STRATEGY
# -------------
# - Ranked list: limma t-statistic (positive = up in FMC, negative = up in SMC)
#   Using t-statistic rather than logFC preserves information about both
#   effect size and variance, and is the recommended metric for fgsea.
# - Databases: Hallmark (H), Reactome (C2:REACTOME), GO:BP (C5),
#              WikiPathways (C2:WIKIPATHWAYS), Oncogenic signatures (C6)
# - Per consensus: leading edge genes are annotated and overlap with
#   consensus is computed and visualised
# - nPermSimple = 10000 for stable p-value estimates
#
# KEY REFERENCES
# --------------
# - fgsea: Korotkevich G et al. bioRxiv. 2021. doi:10.1101/060012
# - MSigDB: Liberzon A et al. Cell Syst. 2015;1(6):417-425.
#           doi:10.1016/j.cels.2015.12.004
# - Hallmark: Liberzon A et al. Cell Syst. 2015;1(6):417-425.
# - msigdbr: Dolgalev I. R package. 2022.
#            https://CRAN.R-project.org/package=msigdbr
# - limma t-statistic ranking: Law CW et al. Genome Biol. 2014;15:R29.
#            doi:10.1186/gb-2014-15-2-r29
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
library(fgsea)        # Fast gene set enrichment analysis
library(msigdbr)      # MSigDB gene sets in R
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(forcats)
library(patchwork)
library(RColorBrewer)
library(stringr)
library(svglite)
library(ComplexHeatmap)
library(circlize)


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
message("  Genes in scores table: ", nrow(scores_combined))

# Cutoffs (consistent with Scripts 03-06)
CUTOFF_PADJ <- 0.05
CUTOFF_FC   <- log2(1.1)

# Recover limma results
limma_res <- scores_combined %>%
  dplyr::select(gene, limma_logFC, limma_t, limma_pval, limma_padj)


# -----------------------------------------------------------------------------
# 4. DEFINE THREE CONSENSUS GENE SETS
# -----------------------------------------------------------------------------
message("\n=== Defining three consensus gene sets ===")

# 1. Four-method consensus (stored in misc from Script 03)
consensus_4methods <- sObj@misc$DEG_consensus

# 2. limma ∩ LR (LASSO)
sig_limma  <- scores_combined %>%
  filter(limma_padj  < CUTOFF_PADJ,
         abs(limma_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

sig_lr     <- scores_combined %>%
  filter(LR_selected == TRUE) %>%
  pull(gene) %>% unique()

consensus_limmaLR <- intersect(sig_limma, sig_lr)

# 3. limma ∩ Wilcoxon
sig_wilcox <- scores_combined %>%
  filter(wilcox_padj  < CUTOFF_PADJ,
         abs(wilcox_logFC) > CUTOFF_FC) %>%
  pull(gene) %>% unique()

consensus_limmaWilcoxon <- intersect(sig_limma, sig_wilcox)

# Summary
message("  Consensus_4methods       : n = ", length(consensus_4methods))
message("  Consensus_LimmaLR        : n = ", length(consensus_limmaLR))
message("  Consensus_LimmaWilcoxon  : n = ", length(consensus_limmaWilcoxon))

# Store in named list for iteration
consensus_list <- list(
  Consensus_4methods      = consensus_4methods,
  Consensus_LimmaLR       = consensus_limmaLR,
  Consensus_LimmaWilcoxon = consensus_limmaWilcoxon
)


# -----------------------------------------------------------------------------
# 5. BUILD RANKED GENE LIST
# -----------------------------------------------------------------------------
# Ranking metric: limma t-statistic
# Positive t → higher expression in FMC (fast)
# Negative t → higher expression in SMC (slow)
#
# The t-statistic is preferred over logFC because it accounts for variance
# (genes with high variability get penalised), and over -log10(pval)*sign(FC)
# because it is directly interpretable and avoids p-value truncation issues.

message("\n=== Building ranked gene list ===")

ranked_genes <- scores_combined %>%
  filter(!is.na(limma_t)) %>%
  arrange(desc(limma_t)) %>%
  dplyr::select(gene, limma_t) %>%
  deframe()   # named numeric vector: names = genes, values = t-statistic

# Remove duplicates (keep highest rank)
ranked_genes <- ranked_genes[!duplicated(names(ranked_genes))]

message("  Ranked genes: ", length(ranked_genes))
message("  Range: ", round(min(ranked_genes), 2),
        " to ", round(max(ranked_genes), 2))
message("  Positive (up in FMC): ",
        sum(ranked_genes > 0), " genes")
message("  Negative (up in SMC): ",
        sum(ranked_genes < 0), " genes")


# -----------------------------------------------------------------------------
# 6. LOAD GENE SETS FROM MSIGDB
# -----------------------------------------------------------------------------
# Five databases covering complementary biological levels:
#   H  = Hallmark: 50 curated, non-redundant gene sets — best for overview
#   C2:REACTOME   = Detailed pathway hierarchy — best for mechanism
#   C5:GO:BP      = Broad biological processes — best for functional terms
#   C2:WIKIPATHWAYS = Community-curated pathways — complements Reactome
#   C6 = Oncogenic signatures — relevant for tumour biology

message("\n=== Loading MSigDB gene sets ===")
message("  (First run downloads from MSigDB; subsequent runs use cache)")

load_gs <- function(category, subcategory = NULL) {
  args <- list(species = "Homo sapiens", category = category)
  if (!is.null(subcategory)) args$subcategory <- subcategory
  do.call(msigdbr, args) %>%
    dplyr::select(gs_name, gene_symbol) %>%
    split(.$gs_name) %>%
    lapply(function(x) x$gene_symbol)
}

gs_hallmark   <- load_gs("H")
gs_reactome   <- load_gs("C2", "CP:REACTOME")
gs_gobp       <- load_gs("C5", "GO:BP")
gs_wiki       <- load_gs("C2", "CP:WIKIPATHWAYS")
gs_oncogenic  <- load_gs("C6")

gene_sets <- list(
  Hallmark     = gs_hallmark,
  Reactome     = gs_reactome,
  GO_BP        = gs_gobp,
  WikiPathways = gs_wiki,
  Oncogenic    = gs_oncogenic
)

message("  Hallmark     : ", length(gs_hallmark),  " gene sets")
message("  Reactome     : ", length(gs_reactome),  " gene sets")
message("  GO_BP        : ", length(gs_gobp),      " gene sets")
message("  WikiPathways : ", length(gs_wiki),      " gene sets")
message("  Oncogenic    : ", length(gs_oncogenic), " gene sets")


# -----------------------------------------------------------------------------
# 7. RUN FGSEA — SAME RANKED LIST FOR ALL DATABASES
# -----------------------------------------------------------------------------
# fgsea uses a pre-ranked list — the consensus gene sets are NOT used as
# input here. They are used AFTER GSEA to annotate which pathways contain
# consensus genes in their leading edge (section 9).

message("\n=== Running fgsea (nPermSimple = 10000) ===")
message("  This may take 10-20 minutes...")

run_fgsea <- function(pathway_list, db_name,
                      min_size = 15, max_size = 500) {
  message("  [", db_name, "] running...")
  set.seed(42)
  res <- fgsea(
    pathways     = pathway_list,
    stats        = ranked_genes,
    minSize      = min_size,
    maxSize      = max_size,
    nPermSimple  = 10000
  )
  res$database <- db_name
  res %>%
    mutate(
      direction     = ifelse(NES > 0, "Up in FMC (fast)", "Up in SMC (slow)"),
      pathway_clean = pathway %>%
        gsub("^HALLMARK_",    "", .) %>%
        gsub("^REACTOME_",    "", .) %>%
        gsub("^GOBP_",        "", .) %>%
        gsub("^WP_",          "", .) %>%
        gsub("_", " ", .) %>%
        str_to_title() %>%
        str_trunc(60)
    ) %>%
    arrange(pval)
}

gsea_hallmark  <- run_fgsea(gs_hallmark,  "Hallmark")
gsea_reactome  <- run_fgsea(gs_reactome,  "Reactome")
gsea_gobp      <- run_fgsea(gs_gobp,      "GO_BP")
gsea_wiki      <- run_fgsea(gs_wiki,      "WikiPathways")
gsea_oncogenic <- run_fgsea(gs_oncogenic, "Oncogenic")

# Combine all results
gsea_all <- bind_rows(
  gsea_hallmark, gsea_reactome, gsea_gobp,
  gsea_wiki, gsea_oncogenic
)

message("  fgsea complete. Total pathways tested: ", nrow(gsea_all))
message("  Significant (padj < 0.05): ",
        sum(gsea_all$padj < 0.05, na.rm = TRUE))


# -----------------------------------------------------------------------------
# 8. SAVE FULL RESULTS TABLES
# -----------------------------------------------------------------------------
message("\n=== Saving result tables ===")

# Without leading edge (compact)
write.csv(
  gsea_all %>% dplyr::select(-leadingEdge),
  file.path(OUT_DIR, "GSEA_all_results.csv"),
  row.names = FALSE
)

# With leading edge genes as string
gsea_export <- gsea_all %>%
  mutate(leadingEdge_genes = sapply(leadingEdge, paste, collapse = ", ")) %>%
  dplyr::select(-leadingEdge)

write.csv(gsea_export,
          file.path(OUT_DIR, "GSEA_all_results_withLeadingEdge.csv"),
          row.names = FALSE)

message("  Saved: GSEA_all_results.csv")
message("  Saved: GSEA_all_results_withLeadingEdge.csv")


# -----------------------------------------------------------------------------
# 9. ANNOTATE PATHWAYS WITH CONSENSUS GENE OVERLAP
# -----------------------------------------------------------------------------
# For each pathway and each consensus, compute:
#   - How many consensus genes are in the leading edge
#   - Which consensus genes they are
# This links pathway-level enrichment to gene-level evidence.

message("\n=== Annotating pathways with consensus gene overlap ===")

annotate_consensus <- function(gsea_res, consensus_genes, consensus_name) {
  gsea_res %>%
    mutate(
      !!paste0(consensus_name, "_n") := sapply(leadingEdge, function(le) {
        length(intersect(le, consensus_genes))
      }),
      !!paste0(consensus_name, "_genes") := sapply(leadingEdge, function(le) {
        paste(sort(intersect(le, consensus_genes)), collapse = ", ")
      })
    )
}

for (nm in names(consensus_list)) {
  gsea_all <- annotate_consensus(gsea_all, consensus_list[[nm]], nm)
}

# Save annotated table
gsea_annotated <- gsea_all %>%
  mutate(leadingEdge_genes = sapply(leadingEdge, paste, collapse = ", ")) %>%
  dplyr::select(-leadingEdge)

write.csv(gsea_annotated,
          file.path(OUT_DIR, "GSEA_all_results_consensusAnnotated.csv"),
          row.names = FALSE)
message("  Saved: GSEA_all_results_consensusAnnotated.csv")


# -----------------------------------------------------------------------------
# 10. PLOTTING FUNCTIONS
# -----------------------------------------------------------------------------

# -- 10a. NES Barplot (top up + top down per database) --
plot_nes_barplot <- function(gsea_res, db_name, top_n = 15,
                              col_up   = "#E41A1C",
                              col_down = "#377EB8",
                              subtitle_extra = "") {
  top_up <- gsea_res %>%
    filter(padj < 0.05, NES > 0) %>%
    arrange(desc(NES)) %>%
    slice_head(n = top_n)

  top_dn <- gsea_res %>%
    filter(padj < 0.05, NES < 0) %>%
    arrange(NES) %>%
    slice_head(n = top_n)

  if (nrow(top_up) == 0 & nrow(top_dn) == 0) {
    message("  [SKIP] ", db_name, " — no significant pathways")
    return(invisible(NULL))
  }

  plot_df <- bind_rows(top_up, top_dn) %>%
    mutate(
      pathway_clean = fct_reorder(pathway_clean, NES),
      sig_label = case_when(
        padj < 0.001 ~ "***",
        padj < 0.01  ~ "**",
        padj < 0.05  ~ "*",
        TRUE         ~ ""
      )
    )

  lim <- max(abs(plot_df$NES)) * 1.25

  ggplot(plot_df,
         aes(x = pathway_clean, y = NES, fill = NES > 0)) +
    geom_col(width = 0.75, show.legend = FALSE) +
    geom_text(aes(label = sprintf("%.2f", NES),
                  hjust = ifelse(NES > 0, -0.12, 1.12)),
              size = 3, color = "grey25") +
    scale_fill_manual(values = c("TRUE" = col_up, "FALSE" = col_down)) +
    scale_y_continuous(limits = c(-lim, lim),
                       breaks = pretty(c(-lim, lim), n = 6),
                       expand = c(0.02, 0)) +
    geom_hline(yintercept = 0, color = "grey30", linewidth = 0.4) +
    coord_flip() +
    annotate("text", x = Inf, y =  lim * 0.85,
             label = "▲ Up in FMC", size = 3,
             color = col_up, fontface = "bold", hjust = 1, vjust = 1) +
    annotate("text", x = -Inf, y = -lim * 0.85,
             label = "▼ Up in SMC", size = 3,
             color = col_down, fontface = "bold", hjust = 0, vjust = 0) +
    labs(
      title    = paste0(db_name, " — GSEA (FMC vs SMC)"),
      subtitle = paste0("Top ", top_n, " enriched (FMC↑) + top ",
                        top_n, " (SMC↑)  |  padj < 0.05",
                        if (subtitle_extra != "") paste0("\n", subtitle_extra)),
      x = NULL,
      y = "Normalized Enrichment Score (NES)"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title   = element_text(hjust = 0, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0, size = 9, color = "grey50"),
      axis.text.y  = element_text(size = 9),
      axis.text.x  = element_text(size = 9),
      axis.line.y  = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid.major.x = element_line(color = "grey90", linewidth = 0.3)
    )
}

# -- 10b. Dot plot: top pathways coloured by NES, sized by -log10(padj) --
plot_gsea_dotplot <- function(gsea_res, db_name, top_n = 20) {

  top_paths <- gsea_res %>%
    filter(padj < 0.05) %>%
    group_by(direction) %>%
    arrange(padj) %>%
    slice_head(n = top_n) %>%
    ungroup() %>%
    mutate(
      pathway_clean = fct_reorder(pathway_clean, NES),
      neg_log10padj = pmin(-log10(padj), 10)  # cap at 10
    )

  if (nrow(top_paths) == 0) return(invisible(NULL))

  ggplot(top_paths,
         aes(x = NES, y = pathway_clean,
             color = NES, size = neg_log10padj)) +
    geom_point(alpha = 0.85) +
    scale_color_gradientn(
      colours = c("#1A4A8A","white","#B22222"),
      limits  = c(-max(abs(top_paths$NES)), max(abs(top_paths$NES))),
      name    = "NES"
    ) +
    scale_size_continuous(name = "-log10(padj)", range = c(2, 7)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "grey40", linewidth = 0.4) +
    labs(
      title    = paste0(db_name, " — GSEA dotplot"),
      subtitle = paste0("Top ", top_n, " per direction  |  padj < 0.05"),
      x = "NES (positive = up in FMC)", y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title    = element_text(hjust = 0, face = "bold"),
      plot.subtitle = element_text(hjust = 0, color = "grey50", size = 9),
      axis.text.y   = element_text(size = 8.5)
    )
}


# -----------------------------------------------------------------------------
# 11. GENERATE FIGURES PER DATABASE (no consensus distinction yet)
# -----------------------------------------------------------------------------
message("\n=== Generating per-database GSEA figures ===")

db_results <- list(
  Hallmark     = gsea_hallmark,
  Reactome     = gsea_reactome,
  GO_BP        = gsea_gobp,
  WikiPathways = gsea_wiki,
  Oncogenic    = gsea_oncogenic
)

for (db in names(db_results)) {
  # Barplot
  p_bar <- plot_nes_barplot(db_results[[db]], db, top_n = 15)
  if (!is.null(p_bar)) {
    n_sig <- nrow(filter(db_results[[db]], padj < 0.05))
    h     <- max(6, min(nrow(filter(db_results[[db]], padj < 0.05)), 30) * 0.32 + 3)
    save_plot(p_bar, paste0("GSEA_", db, "_NES_barplot"),
              width = 12, height = h)
  }

  # Dotplot
  p_dot <- plot_gsea_dotplot(db_results[[db]], db, top_n = 20)
  if (!is.null(p_dot)) {
    save_plot(p_dot, paste0("GSEA_", db, "_dotplot"),
              width = 10, height = 9)
  }
}

# Combined panel: Hallmark + Reactome
p_h <- plot_nes_barplot(gsea_hallmark, "Hallmark",  top_n = 12)
p_r <- plot_nes_barplot(gsea_reactome, "Reactome",  top_n = 12)
if (!is.null(p_h) & !is.null(p_r)) {
  save_plot(p_h / p_r + plot_layout(heights = c(1, 1)),
            "GSEA_Hallmark_Reactome_combined",
            width = 13, height = 22)
}


# -----------------------------------------------------------------------------
# 12. CONSENSUS-SPECIFIC FIGURES
# -----------------------------------------------------------------------------
# For each consensus gene set, generate:
#   (a) Barplot of top pathways where consensus genes appear in leading edge
#   (b) Heatmap: pathways (rows) x consensus genes (cols), coloured by NES

message("\n=== Consensus-specific pathway figures ===")

consensus_colors <- c(
  Consensus_4methods      = "#E41A1C",
  Consensus_LimmaLR       = "#FF7F00",
  Consensus_LimmaWilcoxon = "#377EB8"
)

for (nm in names(consensus_list)) {

  genes_this <- consensus_list[[nm]]
  col_this   <- consensus_colors[nm]
  n_col      <- paste0(nm, "_n")

  message("\n  Processing: ", nm, " (n=", length(genes_this), ")")

  # Pathways where at least 1 consensus gene is in leading edge
  gsea_with_consensus <- gsea_all %>%
    filter(padj < 0.05, .data[[n_col]] > 0) %>%
    arrange(desc(.data[[n_col]]), padj)

  message("    Significant pathways with >= 1 consensus gene: ",
          nrow(gsea_with_consensus))

  if (nrow(gsea_with_consensus) == 0) {
    message("    [SKIP] No significant pathways contain this consensus")
    next
  }

  # Save pathway-consensus table
  write.csv(
    gsea_with_consensus %>%
      dplyr::select(database, pathway, pathway_clean, NES, padj,
                    direction, size,
                    all_of(c(n_col, paste0(nm, "_genes")))) %>%
      dplyr::select(-any_of("leadingEdge")),
    file.path(OUT_DIR, paste0("GSEA_", nm, "_pathways.csv")),
    row.names = FALSE
  )
  message("    Saved: GSEA_", nm, "_pathways.csv")

  # Barplot coloured by this consensus
  p_cons_bar <- plot_nes_barplot(
    gsea_with_consensus,
    db_name       = nm,
    top_n         = 15,
    col_up        = col_this,
    col_down      = scales::alpha(col_this, 0.4),
    subtitle_extra = paste0("Only pathways with ≥1 consensus gene in leading edge")
  )

  if (!is.null(p_cons_bar)) {
    h <- max(6, min(nrow(gsea_with_consensus), 30) * 0.32 + 3)
    save_plot(p_cons_bar,
              paste0("GSEA_", nm, "_NES_barplot"),
              width = 13, height = h)
  }

  # Dotplot
  p_cons_dot <- plot_gsea_dotplot(gsea_with_consensus, nm, top_n = 20)
  if (!is.null(p_cons_dot)) {
    save_plot(p_cons_dot,
              paste0("GSEA_", nm, "_dotplot"),
              width = 10, height = 9)
  }
}


# -----------------------------------------------------------------------------
# 13. COMPARISON ACROSS THREE CONSENSUS — SHARED PATHWAYS
# -----------------------------------------------------------------------------
# Which significant pathways (padj < 0.05) contain genes from ALL THREE
# consensus sets in their leading edge? These are the most robustly
# supported pathway-gene associations.

message("\n=== Cross-consensus pathway comparison ===")

shared_pathways <- gsea_all %>%
  filter(
    padj < 0.05,
    Consensus_4methods_n      > 0,
    Consensus_LimmaLR_n       > 0,
    Consensus_LimmaWilcoxon_n > 0
  ) %>%
  arrange(padj) %>%
  dplyr::select(database, pathway_clean, NES, padj, direction,
                Consensus_4methods_n, Consensus_LimmaLR_n,
                Consensus_LimmaWilcoxon_n,
                Consensus_4methods_genes)

message("  Pathways with genes from all 3 consensus sets: ",
        nrow(shared_pathways))

write.csv(
  shared_pathways %>% dplyr::select(-any_of("leadingEdge")),
  file.path(OUT_DIR, "GSEA_shared_pathways_all3consensus.csv"),
  row.names = FALSE
)
message("  Saved: GSEA_shared_pathways_all3consensus.csv")

# Dot plot — shared pathways across all 3 consensus
if (nrow(shared_pathways) > 0) {
  p_shared <- shared_pathways %>%
    mutate(
      pathway_clean   = fct_reorder(pathway_clean, NES),
      neg_log10padj   = pmin(-log10(padj), 10),
      total_consensus = Consensus_4methods_n +
                        Consensus_LimmaLR_n +
                        Consensus_LimmaWilcoxon_n
    ) %>%
    ggplot(aes(x = NES, y = pathway_clean,
               color = NES, size = neg_log10padj)) +
    geom_point(alpha = 0.85) +
    scale_color_gradientn(
      colours = c("#1A4A8A","white","#B22222"),
      name    = "NES"
    ) +
    scale_size_continuous(name = "-log10(padj)", range = c(3, 8)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               color = "grey40", linewidth = 0.4) +
    facet_wrap(~ database, scales = "free_y", ncol = 2) +
    labs(
      title    = "Pathways shared across all 3 consensus gene sets",
      subtitle = paste0("padj < 0.05 | Leading edge contains genes from ",
                        "4-method ∩ LimmaLR ∩ LimmaWilcoxon"),
      x = "NES (positive = up in FMC)", y = NULL
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title    = element_text(hjust = 0, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0, color = "grey50", size = 9),
      axis.text.y   = element_text(size = 8),
      strip.text    = element_text(face = "bold", size = 10),
      strip.background = element_blank()
    )

  save_plot(p_shared, "GSEA_shared_pathways_all3consensus",
            width = 14, height = max(6, nrow(shared_pathways) * 0.4 + 4))
}


# -----------------------------------------------------------------------------
# 14. HEATMAP: CONSENSUS GENES x TOP PATHWAYS (Hallmark)
# -----------------------------------------------------------------------------
# Rows = top significant Hallmark pathways
# Columns = consensus genes (4-method, as most specific)
# Cell value = 1 if gene is in pathway leading edge, 0 otherwise
# This shows which genes drive which pathways.

message("\n=== Leading edge heatmap — consensus genes x pathways ===")

top_hallmark_paths <- gsea_hallmark %>%
  filter(padj < 0.05,
         Consensus_4methods_n > 0) %>%
  arrange(desc(abs(NES))) %>%
  slice_head(n = 30)

if (nrow(top_hallmark_paths) > 0 & length(consensus_4methods) > 0) {

  # Binary matrix: pathways x consensus genes
  path_names <- top_hallmark_paths$pathway_clean
  gene_names <- consensus_4methods

  mat_le <- matrix(
    0,
    nrow = length(path_names),
    ncol = length(gene_names),
    dimnames = list(path_names, gene_names)
  )

  for (i in seq_along(path_names)) {
    le <- top_hallmark_paths$leadingEdge[[i]]
    overlap <- intersect(le, gene_names)
    if (length(overlap) > 0) mat_le[i, overlap] <- 1
  }

  # Keep only genes that appear in at least one pathway
  mat_le <- mat_le[, colSums(mat_le) > 0, drop = FALSE]

  if (ncol(mat_le) > 0) {

    # Row annotation: NES direction
    nes_vec <- top_hallmark_paths$NES[
      match(rownames(mat_le), top_hallmark_paths$pathway_clean)]
    dir_vec <- ifelse(nes_vec > 0, "Up in FMC", "Up in SMC")

    row_ann <- rowAnnotation(
      Direction = dir_vec,
      NES       = anno_barplot(nes_vec, width = unit(2, "cm"),
                               gp = gpar(fill = ifelse(nes_vec > 0,
                                                        "#E41A1C","#377EB8"))),
      col = list(Direction = c("Up in FMC" = "#E41A1C",
                                "Up in SMC" = "#377EB8")),
      annotation_name_gp = gpar(fontsize = 9)
    )

    hm_le <- Heatmap(
      mat_le,
      name              = "In leading\nedge",
      col               = c("0" = "grey95", "1" = "#B22222"),
      cluster_rows      = TRUE,
      cluster_columns   = TRUE,
      show_row_dend     = FALSE,
      show_column_dend  = FALSE,
      row_names_gp      = gpar(fontsize = 8),
      column_names_gp   = gpar(fontsize = 8),
      column_names_rot  = 45,
      right_annotation  = row_ann,
      heatmap_legend_param = list(
        at = c(0, 1),
        labels = c("No", "Yes")
      )
    )

    save_base_plot_smb(
      draw(hm_le,
           column_title = paste0(
             "Hallmark pathways × 4-method consensus genes\n",
             "Leading edge membership (n=", ncol(mat_le), " genes, ",
             nrow(mat_le), " pathways)"
           )),
      "GSEA_Hallmark_leadingEdge_heatmap",
      out_dir = OUT_DIR, width = 14, height = 10
    )
  }
}


# -----------------------------------------------------------------------------
# 15. SUMMARY
# -----------------------------------------------------------------------------
message("\n=== Summary ===")
message("  ============ GSEA RESULTS ============")
for (db in names(db_results)) {
  res_db <- db_results[[db]] %>% filter(padj < 0.05)
  message(sprintf("  %-15s  sig=%3d  up(FMC)=%3d  up(SMC)=%3d",
                  db,
                  nrow(res_db),
                  sum(res_db$NES > 0),
                  sum(res_db$NES < 0)))
}

message("\n  ============ CONSENSUS OVERLAP IN PATHWAYS ============")
for (nm in names(consensus_list)) {
  n_col  <- paste0(nm, "_n")
  n_path <- nrow(filter(gsea_all, padj < 0.05, .data[[n_col]] > 0))
  message(sprintf("  %-30s  pathways with consensus genes: %d",
                  nm, n_path))
}

message("\n  Files generated:")
message("  GSEA_<db>_NES_barplot          [.svg | .pdf | .tiff]  (x5 databases)")
message("  GSEA_<db>_dotplot              [.svg | .pdf | .tiff]  (x5 databases)")
message("  GSEA_Hallmark_Reactome_combined [.svg | .pdf | .tiff]")
message("  GSEA_<consensus>_NES_barplot   [.svg | .pdf | .tiff]  (x3 consensus)")
message("  GSEA_<consensus>_dotplot       [.svg | .pdf | .tiff]  (x3 consensus)")
message("  GSEA_shared_pathways_all3consensus [.svg | .pdf | .tiff]")
message("  GSEA_Hallmark_leadingEdge_heatmap  [.svg | .pdf | .tiff]")
message("  GSEA_all_results.csv")
message("  GSEA_all_results_withLeadingEdge.csv")
message("  GSEA_all_results_consensusAnnotated.csv")
message("  GSEA_<consensus>_pathways.csv  (x3 consensus)")
message("  GSEA_shared_pathways_all3consensus.csv")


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
