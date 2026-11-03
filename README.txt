> read.table("Macoscko_CellCycleGenes.txt", header = TRUE, nrows = 5)
    IG1.S        S     G2.M       M   M.G1
1     ACD    ABCC5     ANLN    AHI1  AGFG1
2   ACYP1   ABHD10    AP3D1 AKIRIN2 AGPAT3
3 ADAMTS1 ANKRD18A ARHGAP19 ANKRD40 AKAP13
4 ANKRD10    ASF1B    ARL4A    ANLN   AMD1
5   APEX2    ATAD2    ARMC1  ANP32B ANP32E


> source("01_CSCC_SeuratObject_QC_Preprocessing.R")
Seurat version : 5.5.1
SeuratObject   : 5.4.0
R version      : R version 4.3.3 (2024-02-29)
Plate-to-patient mapping:
   plate batch patient
1    204   204  CSCC05
2    205   205  CSCC05
3    206   206  CSCC06
4    207   207  CSCC06
5    228   228  CSCC27
6    229   229  CSCC27
7    232   232  CSCC15
8    233   233  CSCC15
9    234   234  CSCC08
10   235   235  CSCC08
11   238   238  CSCC10
12   239   239  CSCC10

=== Loading count matrices ===
  Loading: FinalTranscriptCounts_204_CSCC05_RAW.csv
  Loading: FinalTranscriptCounts_205_CSCC05_RAW.csv
  Loading: FinalTranscriptCounts_206_CSCC06_RAW.csv
  Loading: FinalTranscriptCounts_207_CSCC06_RAW.csv
  Loading: FinalTranscriptCounts_228_CSCC27_RAW.csv
  Loading: FinalTranscriptCounts_229_CSCC27_RAW.csv
  Loading: FinalTranscriptCounts_232_CSCC15_RAW.csv
  Loading: FinalTranscriptCounts_233_CSCC15_RAW.csv
  Loading: FinalTranscriptCounts_234_CSCC08_RAW.csv
  Loading: FinalTranscriptCounts_235_CSCC08_RAW.csv
  Loading: FinalTranscriptCounts_238_CSCC10_RAW.csv
  Loading: FinalTranscriptCounts_239_CSCC10_RAW.csv

=== Merging plates ===
  Combined matrix dimensions (genes x cells): 36601 x 4608
  Sparse matrix created: 36601 genes x 4608 cells

  Removing 0 ERCC spike-in genes
  Removing 0 empty wells
  Final matrix: 36601 genes x 4608 cells

=== Creating Seurat object ===
  Cells in object before QC: 4608
  Layers joined (Seurat v5 requirement).

=== Adding metadata ===
  Metadata summary:
        
         fast slow
  CSCC05  384  384
  CSCC06  384  384
  CSCC08  384  384
  CSCC10  384  384
  CSCC15  384  384
  CSCC27  384  384

=== Computing QC metrics ===
  QC metrics computed.
  Median %MT   : 4.3
  Median %RIBO : 10.74
  Median genes : 4520
  Median UMIs  : 14507

=== Generating QC plots ===
  Saved: QC_beforeFiltering_violins  [.svg | .pdf | .tiff]
  Saved: QC_beforeFiltering_scatter  [.svg | .pdf | .tiff]

=== Filtering cells ===
  Before: 4608 cells
  After : 2944 cells
  Removed: 1664 cells

  Cells per patient after QC:
        
         fast slow
  CSCC05  231  197
  CSCC06  303  279
  CSCC08  236  210
  CSCC10  310  308
  CSCC15  194  221
  CSCC27  202  253
  Saved: CSCC_6pat_BeforeQC.rds

=== Cell cycle scoring ===
  S-phase genes loaded   : 133
  G2M-phase genes loaded : 201
Warning: The following features are not present in the object: C5orf42, C11orf82, FAM178A, KDELC1, KIAA1598, MLF1IP, NRD1, SETD8, SGOL2, SUV420H1, not searching for symbol synonyms
Warning: The following features are not present in the object: C14orf80, HN1, HRSP12, KIAA1524, FAM64A, INADL, MLLT4, ORAOV1, not searching for symbol synonyms
  Cell cycle phase distribution:
     
      CSCC05 CSCC06 CSCC08 CSCC10 CSCC15 CSCC27
  G1     123    114    215     99    161    223
  G2M    219    320    152    359    170    133
  S       86    148     79    160     84     99

=== SCTransform normalisation + cell cycle regression ===
Running SCTransform on assay: RNA
vst.flavor='v2' set. Using model with fixed slope and excluding poisson genes.
Calculating cell attributes from input UMI matrix: log_umi
Variance stabilizing transformation of count matrix of size 20735 by 2944
Model formula is y ~ log_umi
Get Negative Binomial regression parameters per gene
Using 2000 genes, 2944 cells
Found 47 outliers - those will be ignored in fitting/regularization step

Second step: Get residuals using fitted parameters for 20735 genes
Computing corrected count matrix for 20735 genes
Calculating gene attributes
Wall clock passed: Time difference of 10.62059 secs
Determine variable features
Regressing out CCDifference
  |======================================================================| 100%
Centering data matrix
  |======================================================================| 100%
Place corrected count matrix in counts slot
Set default assay to SCT
  SCTransform complete.
  Default assay: SCT

=== Verifying cell cycle correction via PCA ===
  CC genes present in data: 314 / 332
  Saved: QC_CellCycleCorrection_PCA  [.svg | .pdf | .tiff]

=== Dimensionality reduction and clustering ===
  Clustering complete.
  Number of clusters: 12

=== Generating UMAP plots ===
  Saved: UMAP_6patients_overview  [.svg | .pdf | .tiff]

=== Saved final Seurat object: ./CSCC_6pat_MT10_AfterQCandCC_v5.rds ===

=== Summary ===
  Total cells after QC + CC correction: 2944
  Patients: CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  Clusters: 12
        
         fast slow
  CSCC05  231  197
  CSCC06  303  279
  CSCC08  236  210
  CSCC10  310  308
  CSCC15  194  221
  CSCC27  202  253

=== Session information ===
Warning messages:
1: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <e2>
2: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <80>
3: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <94>
4: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <e2>
5: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <80>
6: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <94>
7: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <e2>
8: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <80>
9: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'PCA on CC genes — after regression' in 'mbcsToSbcs': dot substituted for <94>


# Retomar desde QC ya hecho
sObj_bfQC <- readRDS("CSCC_6pat_BeforeQC.rds")
sObj_afQC <- subset(
  sObj_bfQC,
  subset = nFeature_RNA > 1500 & nFeature_RNA < 12000 &
           nCount_RNA   > 2500 & nCount_RNA   < 150000 &
           percentMT    < 10
)
##########################################


> source("02_CSCC_SingleR_CellTypeAnnotation.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)
Loading required package: SummarizedExperiment
Loading required package: MatrixGenerics
Loading required package: matrixStats

Attaching package: ‘matrixStats’

The following object is masked from ‘package:dplyr’:

    count


Attaching package: ‘MatrixGenerics’

The following objects are masked from ‘package:matrixStats’:

    colAlls, colAnyNAs, colAnys, colAvgsPerRowSet, colCollapse,
    colCounts, colCummaxs, colCummins, colCumprods, colCumsums,
    colDiffs, colIQRDiffs, colIQRs, colLogSumExps, colMadDiffs,
    colMads, colMaxs, colMeans2, colMedians, colMins, colOrderStats,
    colProds, colQuantiles, colRanges, colRanks, colSdDiffs, colSds,
    colSums2, colTabulates, colVarDiffs, colVars, colWeightedMads,
    colWeightedMeans, colWeightedMedians, colWeightedSds,
    colWeightedVars, rowAlls, rowAnyNAs, rowAnys, rowAvgsPerColSet,
    rowCollapse, rowCounts, rowCummaxs, rowCummins, rowCumprods,
    rowCumsums, rowDiffs, rowIQRDiffs, rowIQRs, rowLogSumExps,
    rowMadDiffs, rowMads, rowMaxs, rowMeans2, rowMedians, rowMins,
    rowOrderStats, rowProds, rowQuantiles, rowRanges, rowRanks,
    rowSdDiffs, rowSds, rowSums2, rowTabulates, rowVarDiffs, rowVars,
    rowWeightedMads, rowWeightedMeans, rowWeightedMedians,
    rowWeightedSds, rowWeightedVars

Loading required package: GenomicRanges
Loading required package: stats4
Loading required package: BiocGenerics

Attaching package: ‘BiocGenerics’

The following objects are masked from ‘package:dplyr’:

    combine, intersect, setdiff, union

The following object is masked from ‘package:SeuratObject’:

    intersect

The following objects are masked from ‘package:stats’:

    IQR, mad, sd, var, xtabs

The following objects are masked from ‘package:base’:

    anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    get, grep, grepl, intersect, is.unsorted, lapply, Map, mapply,
    match, mget, order, paste, pmax, pmax.int, pmin, pmin.int,
    Position, rank, rbind, Reduce, rownames, sapply, setdiff, sort,
    table, tapply, union, unique, unsplit, which.max, which.min

Loading required package: S4Vectors

Attaching package: ‘S4Vectors’

The following objects are masked from ‘package:dplyr’:

    first, rename

The following objects are masked from ‘package:Matrix’:

    expand, unname

The following object is masked from ‘package:utils’:

    findMatches

The following objects are masked from ‘package:base’:

    expand.grid, I, unname

Loading required package: IRanges

Attaching package: ‘IRanges’

The following objects are masked from ‘package:dplyr’:

    collapse, desc, slice

The following object is masked from ‘package:sp’:

    %over%

Loading required package: GenomeInfoDb
Loading required package: Biobase
Welcome to Bioconductor

    Vignettes contain introductory material; view with
    'browseVignettes()'. To cite Bioconductor, see
    'citation("Biobase")', and for packages 'citation("pkgname")'.


Attaching package: ‘Biobase’

The following object is masked from ‘package:MatrixGenerics’:

    rowMedians

The following objects are masked from ‘package:matrixStats’:

    anyMissing, rowMedians


Attaching package: ‘SummarizedExperiment’

The following object is masked from ‘package:Seurat’:

    Assays

The following object is masked from ‘package:SeuratObject’:

    Assays


Attaching package: ‘celldex’

The following objects are masked from ‘package:SingleR’:

    BlueprintEncodeData, DatabaseImmuneCellExpressionData,
    HumanPrimaryCellAtlasData, ImmGenData, MonacoImmuneData,
    MouseRNAseqData, NovershternHematopoieticData

Loading required package: grid
========================================
========================================
ComplexHeatmap version 2.18.0
Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
Github page: https://github.com/jokergoo/ComplexHeatmap
Documentation: http://jokergoo.github.io/ComplexHeatmap-reference

If you use it in published research, please cite either one:
- Gu, Z. Complex Heatmap Visualization. iMeta 2022.
- Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
    genomic data. Bioinformatics 2016.


The new InteractiveComplexHeatmap package can directly export static 
complex heatmaps into an interactive Shiny app with zero effort. Have a try!

This message can be suppressed by:
  suppressPackageStartupMessages(library(ComplexHeatmap))
========================================


=== Loading Seurat object ===
  Cells loaded: 2944
  Patients    : CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  Default assay: SCT

=== Loading SingleR reference datasets ===
  (First run may take a few minutes to download from ExperimentHub)
  |======================================================================| 100%

snapshotDate(): 2023-10-24
see ?celldex and browseVignettes('celldex') for documentation
loading from cache
see ?celldex and browseVignettes('celldex') for documentation
loading from cache
snapshotDate(): 2023-10-24
see ?celldex and browseVignettes('celldex') for documentation
loading from cache
see ?celldex and browseVignettes('celldex') for documentation
loading from cache
  BlueprintEncode — cell types: 25
  HumanPrimaryCellAtlas — cell types: 36

=== Converting to SingleCellExperiment ===
  Conversion complete: 2944 cells

=== Running SingleR annotations ===
  This may take 5-15 minutes depending on your system...
  [1/4] BlueprintEncode | label.main ...
  [2/4] BlueprintEncode | label.fine ...
  [3/4] HumanPrimaryCellAtlas | label.main ...
  [4/4] HumanPrimaryCellAtlas | label.fine ...
  All annotations complete.

=== Adding annotations to metadata ===
  Annotation summary — BlueprintEncode (main):

   Keratinocytes Epithelial cells      Fibroblasts        Pericytes 
            2813              107               22                2 

  Annotation summary — HumanPrimaryCellAtlas (main):

 Epithelial_cells     Keratinocytes       Fibroblasts Tissue_stem_cells 
             2774               146                 9                 9 
              MSC 
                6 

=== Generating annotation UMAP plots ===
  Saved: SingleR_UMAP_annotations  [.svg | .pdf | .tiff]
  Saved: SingleR_UMAP_blueprint_byTreatment  [.svg | .pdf | .tiff]

=== Generating SingleR score heatmaps ===
  Saved: SingleR_ScoreHeatmap_Blueprint_main  [.svg | .pdf | .tiff]
  Saved: SingleR_ScoreHeatmap_HPCA_main  [.svg | .pdf | .tiff]

=== Annotation QC — delta scores ===
  BlueprintEncode — low-confidence cells (pruned): 0 / 2944
  HPCA            — low-confidence cells (pruned): 0 / 2944
  Saved: SingleR_DeltaScore_Blueprint  [.svg | .pdf | .tiff]

=== Cell type composition summary ===

  Cell type composition per patient (BlueprintEncode main):
   patient singleR_blueprint_main   n  pct
1   CSCC05          Keratinocytes 406 94.9
2   CSCC05            Fibroblasts  18  4.2
3   CSCC05       Epithelial cells   2  0.5
4   CSCC05              Pericytes   2  0.5
5   CSCC06          Keratinocytes 577 99.1
6   CSCC06            Fibroblasts   3  0.5
7   CSCC06       Epithelial cells   2  0.3
8   CSCC08          Keratinocytes 416 93.3
9   CSCC08       Epithelial cells  30  6.7
10  CSCC10          Keratinocytes 612 99.0
11  CSCC10       Epithelial cells   5  0.8
12  CSCC10            Fibroblasts   1  0.2
13  CSCC15          Keratinocytes 387 93.3
14  CSCC15       Epithelial cells  28  6.7
15  CSCC27          Keratinocytes 415 91.2
16  CSCC27       Epithelial cells  40  8.8

  Cell type composition per treatment (BlueprintEncode main):
  treatment singleR_blueprint_main    n  pct
1      fast          Keratinocytes 1431 97.0
2      fast       Epithelial cells   36  2.4
3      fast            Fibroblasts    9  0.6
4      slow          Keratinocytes 1382 94.1
5      slow       Epithelial cells   71  4.8
6      slow            Fibroblasts   13  0.9
7      slow              Pericytes    2  0.1
  CSVs saved.
  Saved: SingleR_CelltypeComposition_perPatient  [.svg | .pdf | .tiff]

epithelial_labels_bp   <- c("Keratinocytes", "Epithelial cells")
epithelial_labels_hpca <- c("Keratinocytes", "Epithelial_cells", "Epithelial cells")

sObj$is_epithelial <- (
  sObj$singleR_blueprint_main %in% epithelial_labels_bp |
  sObj$singleR_hpca_main      %in% epithelial_labels_hpca
)

n_epithelial  <- sum(sObj$is_epithelial)
n_contaminant <- sum(!sObj$is_epithelial)
message("Epithelial/Keratinocytes: ", n_epithelial,
        " (", round(100*n_epithelial/ncol(sObj),1), "%)")
message("Contaminants            : ", n_contaminant,
        " (", round(100*n_contaminant/ncol(sObj),1), "%)")

# Guardar objeto corregido
saveRDS(sObj, "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
Epithelial/Keratinocytes: 2920 (99.2%)
Contaminants            : 24 (0.8%)
#######################################################################################################


> source("03_CSCC_DEG_analysis.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

Attaching package: ‘limma’

The following object is masked from ‘package:BiocGenerics’:

    plotMA


Attaching package: ‘edgeR’

The following object is masked from ‘package:SingleCellExperiment’:

    cpm

Loading required package: mgcv
Loading required package: nlme

Attaching package: ‘nlme’

The following object is masked from ‘package:IRanges’:

    collapse

The following object is masked from ‘package:dplyr’:

    collapse

This is mgcv 1.9-3. For overview type 'help("mgcv-package")'.
Loading required package: genefilter

Attaching package: ‘genefilter’

The following object is masked from ‘package:ComplexHeatmap’:

    dist2

The following objects are masked from ‘package:MatrixGenerics’:

    rowSds, rowVars

The following objects are masked from ‘package:matrixStats’:

    rowSds, rowVars

The following object is masked from ‘package:patchwork’:

    area

Loading required package: BiocParallel
========================================
circlize version 0.4.18
CRAN page: https://cran.r-project.org/package=circlize
Github page: https://github.com/jokergoo/circlize
Documentation: https://jokergoo.github.io/circlize_book/book/

If you use it in published research, please cite:
Gu, Z. circlize implements and enhances circular visualization
  in R. Bioinformatics 2014.

This message can be suppressed by:
  suppressPackageStartupMessages(library(circlize))
========================================

Loaded glmnet 5.0

Attaching package: ‘e1071’

The following object is masked from ‘package:ggplot2’:

    element

data.table 1.18.6.1 using 32 threads (see ?getDTthreads).  Latest news: r-datatable.com

Attaching package: ‘data.table’

The following object is masked from ‘package:SummarizedExperiment’:

    shift

The following object is masked from ‘package:GenomicRanges’:

    shift

The following object is masked from ‘package:IRanges’:

    shift

The following objects are masked from ‘package:S4Vectors’:

    first, second

The following objects are masked from ‘package:dplyr’:

    between, first, last


=== Loading Seurat object ===
  Cells: 2944 | Genes: 20735
  Patients  : CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  Treatment : fast, slow
  Batch     : 204, 205, 206, 207, 228, 229, 232, 233, 234, 235, 238, 239

=== Extracting log-normalised count matrix ===
  Genes after variance filter: 23166 / 23170
  Cells: 2944

=== ComBat batch correction ===
  Batches (plates): 204, 205, 206, 207, 228, 229, 232, 233, 234, 235, 238, 239
  Running ComBat...
Found 9287 genes with uniform expression within a single batch (all zeros); these will not be adjusted for batch.
Found12batches
Adjusting for1covariate(s) or covariate level(s)
Standardizing Data across genes
Fitting L/S model and finding priors
Finding parametric adjustments
Adjusting the Data

  ComBat complete: 23166 genes x 2944 cells

=== Method 1: limma ===
  limma DEGs (padj < 0.05, |FC| > log2(1.1)): 1908
pvalue < 0.05

=== Method 2: Wilcoxon rank-sum test ===
  fast: 1476 cells | slow: 1468 cells
Wilcoxon DEGs (padj < 0.05, |FC| > log2(1.1)): 1532

=== Method 3: LASSO Logistic Regression ===
Optimal lambda (lambda.min): 0.02283
  LASSO-LR genes with non-zero coefficient: 211

=== Method 4: Linear SVC (LSVC) ===
  Using 11583 genes (top 50% by variance) for LSVC
  LSVC complete. Top gene: HSPA1A (weight = -0.0261)

=== Building combined score table ===
  Saved: CSCC_DEG_scores_all_methods.csv

=== Defining significant gene sets ===
  limma    (padj<0.05, |FC|>log2(1.1)): n = 1908
  Wilcoxon (padj<0.05, |FC|>log2(1.1)): n = 1532
  LR       (LASSO selected)            : n = 211
  LSVC     (top 200 by |weight|)        : n = 200

=== Consensus gene set ===
  Consensus genes (intersection of 4 methods): 44
  Genes: AL590617.2, ASF1B, CEMIP2, CRIP2, CTPS1, DCAF15, EDEM1, EGR1, ELL2, FAM110C, FAR1, GULP1, HSPA1A, HSPA1B, KANK1, KDM7A.DT, MAGI2.AS3, MCAM, MDM2, MT1X, NEAT1, NIPA1, NOTCH1, PI3, PLAUR, PLCG2, POLR2A, PPM1K, PRTFDC1, PTAFR, PTPN1, SGCB, SLC30A1, SLC5A3, SLC9A1, SNHG12, SOCS2, SUPT20H, TMEM127, TMEM173, TRIB3, TSPAN14, TUBB3, TUBGCP5
  Saved: CSCC_DEG_consensus_genes.csv
  Saved: CSCC_DEG_consensus_table.csv

=== Euler diagram ===
  Saved: DEG_Euler_4methods  [.svg | .pdf | .tiff]

=== logFC correlation plot ===
`geom_smooth()` using formula = 'y ~ x'
`geom_smooth()` using formula = 'y ~ x'
`geom_smooth()` using formula = 'y ~ x'
  Saved: DEG_logFC_correlation_limma_wilcoxon  [.svg | .pdf | .tiff]

=== Volcano plot ===
  Saved: DEG_Volcano_limma  [.svg | .pdf | .tiff]

=== Heatmap of consensus genes ===
`use_raster` is automatically set to TRUE for a matrix with more than
2000 columns You can control `use_raster` argument by explicitly
setting TRUE/FALSE to it.

Set `ht_opt$message = FALSE` to turn off this message.
  Saved: DEG_Heatmap_consensus_genes  [.svg | .pdf | .tiff]

=== Summary ===
  ============ CUTOFFS USED ============
  limma    padj < 0.05 & |FC| > log2(1.1)  : n = 1908
  Wilcoxon padj < 0.05 & |FC| > log2(1.1)  : n = 1532
  LR       LASSO selected             : n = 211
  LSVC     top 200 by |weight|          : n = 200
  Consensus (intersection 4 methods)  : n = 44
  ======================================

# Regenerar volcano con más genes etiquetados
top_label_genes <- union(
  consensus_table %>% arrange(mean_rank) %>% pull(gene),
  limma_res %>%
    filter(limma_padj < CUTOFF_PADJ, abs(limma_logFC) > CUTOFF_FC) %>%
    arrange(limma_padj) %>% head(20) %>% pull(gene)
)

p_volcano <- limma_res %>%
  mutate(
    significance = case_when(
      limma_padj < CUTOFF_PADJ & limma_logFC >  CUTOFF_FC ~ "Up in FMC",
      limma_padj < CUTOFF_PADJ & limma_logFC < -CUTOFF_FC ~ "Up in SMC",
      TRUE ~ "NS"
    ),
    label = ifelse(gene %in% top_label_genes, gene, "")
  ) %>%
  ggplot(aes(x = limma_logFC, y = -log10(limma_pval),
             color = significance, label = label)) +
  geom_point(alpha = 0.4, size = 0.7) +
  scale_color_manual(
    values = c("Up in FMC" = "#E41A1C", "Up in SMC" = "#377EB8", "NS" = "grey70"),
    name = NULL
  ) +
  geom_text_repel(size = 2.8, color = "black", max.overlaps = 60,
                  segment.size = 0.25, segment.color = "grey50",
                  box.padding = 0.4, min.segment.length = 0.1, force = 2) +
  geom_vline(xintercept = c(-CUTOFF_FC, CUTOFF_FC),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = -log10(CUTOFF_PADJ),
             linetype = "dashed", color = "grey40", linewidth = 0.4) +
  labs(title    = "Differential expression: FMC vs SMC",
       subtitle = "limma | ComBat-corrected | padj < 0.05, |log2FC| > log2(1.1)",
       x = "log2FC (fast − slow)", y = "-log10(p-value)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50"),
        legend.position = "top")

save_plot(p_volcano, "DEG_Volcano_limma_v2", width = 9, height = 9)

#####################################################################
Script	    Consensus	                    Number of Genes 
04	        limma ∩ Wilcoxon ∩ LR ∩ LSVC	44
05	        limma ∩ LR	                    ~141
06	        limma ∩ Wilcoxon	            ~1338
##############################################################################
> source("04_CSCC_DvP_score_volcano.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

=== Loading Seurat object and DEG results ===
  Cells: 2944 | Patients: CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  Consensus DEGs loaded: 44

=== Loading DvP gene signatures (Bailey et al. 2023) ===
  earlyDiff genes : 156
  lateDiff genes  : 367
  Progenitor genes: 483

=== Calculating DvP score ===
  Using AddModuleScore (Seurat) as DvP proxy
  Differentiated genes in data: 486 / 523
  Progenitor genes in data    : 428 / 483
  DvP score summary:
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-0.3750 -0.2402 -0.1958 -0.1639 -0.1035  0.6294 

=== DvP score violin by treatment ===
  Saved: DvP_violin_byTreatment  [.svg | .pdf | .tiff]

=== DvP score violin by patient ===
  Saved: DvP_violin_byPatient  [.svg | .pdf | .tiff]

=== UMAP coloured by DvP score ===
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: DvP_UMAP_score  [.svg | .pdf | .tiff]

=== Computing gene-DvP correlations (Spearman) ===
  Computing correlations for 23166 genes...
  Done.

=== DvP-annotated volcano ===
  Saved: DvP_Volcano_annotated  [.svg | .pdf | .tiff]

=== Overlap analysis: consensus DEGs vs DvP signatures ===

  Overlap table:
                                     Comparison N
1 Consensus ∩ DvP Differentiated (early + late) 1
2                     Consensus ∩ DvP earlyDiff 0
3                      Consensus ∩ DvP lateDiff 1
4                    Consensus ∩ DvP Progenitor 2
  Saved: DvP_overlap_consensus_vs_signatures.csv

=== UpSet plot: consensus DEGs vs DvP signatures ===
  Saved: DvP_UpSet_consensus_vs_signatures  [.svg | .pdf | .tiff]

=== Heatmap — consensus genes by direction + DvP class ===
  Up in FMC: 26 genes
  Up in SMC: 18 genes
`use_raster` is automatically set to TRUE for a matrix with more than
2000 columns You can control `use_raster` argument by explicitly
setting TRUE/FALSE to it.

Set `ht_opt$message = FALSE` to turn off this message.
  Saved: DvP_Heatmap_consensus_byDirection  [.svg | .pdf | .tiff]

=== Saving updated Seurat object ===

Saved: ./CSCC_6pat_MT10_DvP_v5.rds

=== Summary ===
  DvP score range : -0.375 — 0.629
  Consensus genes : 44

  Overlap with DvP signatures:
                                     Comparison N
1 Consensus ∩ DvP Differentiated (early + late) 1
2                     Consensus ∩ DvP earlyDiff 0
3                      Consensus ∩ DvP lateDiff 1
4                    Consensus ∩ DvP Progenitor 2

  Files generated:
  DvP_violin_byTreatment              [.svg | .pdf | .tiff]
  DvP_violin_byPatient                [.svg | .pdf | .tiff]
  DvP_UMAP_score                      [.svg | .pdf | .tiff]
  DvP_Volcano_annotated               [.svg | .pdf | .tiff]
  DvP_UpSet_consensus_vs_signatures   [.svg | .pdf | .tiff]
  DvP_Heatmap_consensus_byDirection   [.svg | .pdf | .tiff]
  DvP_overlap_consensus_vs_signatures.csv

=== Session information ===
There were 50 or more warnings (use warnings() to see the first 50)


##############################################################################

> source("05_CSCC_DvP_limmaLR_consensus.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

=== Loading Seurat object and DEG results ===
  Cells: 2944 | Patients: CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  limma significant genes : 1908
  LR selected genes       : 211
  limma ∩ LR consensus    : 141
  (4-method consensus was : 44 genes)

=== Loading DvP gene signatures (Bailey et al. 2023) ===
  earlyDiff genes : 156
  lateDiff genes  : 367
  Progenitor genes: 483

=== Calculating DvP score ===
  Using AddModuleScore (Seurat) as DvP proxy
  Differentiated genes in data: 486 / 523
  Progenitor genes in data    : 428 / 483
  DvP score summary:
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-0.3750 -0.2402 -0.1958 -0.1639 -0.1035  0.6294 

=== DvP score violin by treatment ===
  Saved: LimmaLR_DvP_violin_byTreatment  [.svg | .pdf | .tiff]

=== DvP score violin by patient ===
  Saved: LimmaLR_DvP_violin_byPatient  [.svg | .pdf | .tiff]

=== UMAP coloured by DvP score ===
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: LimmaLR_DvP_UMAP_score  [.svg | .pdf | .tiff]

=== Computing gene-DvP correlations (Spearman) ===
  Computing correlations for 23166 genes...
  Done.

=== DvP-annotated volcano ===
  Saved: LimmaLR_DvP_Volcano_annotated  [.svg | .pdf | .tiff]

=== Overlap analysis: consensus DEGs vs DvP signatures ===

  Overlap table:
                                     Comparison  N
1 Consensus ∩ DvP Differentiated (early + late)  4
2                     Consensus ∩ DvP earlyDiff  2
3                      Consensus ∩ DvP lateDiff  2
4                    Consensus ∩ DvP Progenitor 10
  Saved: DvP_overlap_consensus_vs_signatures.csv

=== UpSet plot: consensus DEGs vs DvP signatures ===
  Saved: LimmaLR_DvP_UpSet_consensus_vs_signatures  [.svg | .pdf | .tiff]

=== Heatmap — consensus genes by direction + DvP class ===
  Up in FMC: 82 genes
  Up in SMC: 59 genes
`use_raster` is automatically set to TRUE for a matrix with more than
2000 columns You can control `use_raster` argument by explicitly
setting TRUE/FALSE to it.

Set `ht_opt$message = FALSE` to turn off this message.
  Saved: LimmaLR_DvP_Heatmap_consensus_byDirection  [.svg | .pdf | .tiff]

=== Saving updated Seurat object ===
  Saved: ./CSCC_6pat_MT10_DvP_limmaLR_v5.rds

=== Summary ===
  DvP score range : -0.375 — 0.629
  Consensus genes : 141

  Overlap with DvP signatures:
                                     Comparison  N
1 Consensus ∩ DvP Differentiated (early + late)  4
2                     Consensus ∩ DvP earlyDiff  2
3                      Consensus ∩ DvP lateDiff  2
4                    Consensus ∩ DvP Progenitor 10

  Consensus used: limma ∩ LR (n=141 genes)
  (vs 4-method consensus: n=44 genes)

  Files generated (prefix: LimmaLR_):
  LimmaLR_DvP_violin_byTreatment              [.svg | .pdf | .tiff]
  LimmaLR_DvP_violin_byPatient                [.svg | .pdf | .tiff]
  LimmaLR_DvP_UMAP_score                      [.svg | .pdf | .tiff]
  LimmaLR_DvP_Volcano_annotated               [.svg | .pdf | .tiff]
  LimmaLR_DvP_UpSet_consensus_vs_signatures   [.svg | .pdf | .tiff]
  LimmaLR_DvP_Heatmap_consensus_byDirection   [.svg | .pdf | .tiff]
  LimmaLR_DvP_overlap_consensus_vs_signatures.csv

=== Session information ===
There were 50 or more warnings (use warnings() to see the first 50)

###########################################################################
source("06_CSCC_DvP_limmaWilcoxon_consensus.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

=== Loading Seurat object and DEG results ===
  Cells: 2944 | Patients: CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  limma significant genes    : 1908
  Wilcoxon significant genes : 1532
  limma ∩ Wilcoxon consensus : 1338
  (4-method consensus was    : 44 genes)

=== Loading DvP gene signatures (Bailey et al. 2023) ===
  earlyDiff genes : 156
  lateDiff genes  : 367
  Progenitor genes: 483

=== Calculating DvP score ===
  Using AddModuleScore (Seurat) as DvP proxy
  Differentiated genes in data: 486 / 523
  Progenitor genes in data    : 428 / 483
  DvP score summary:
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-0.3750 -0.2402 -0.1958 -0.1639 -0.1035  0.6294 

=== DvP score violin by treatment ===
  Saved: LimmaWilcoxon_DvP_violin_byTreatment  [.svg | .pdf | .tiff]

=== DvP score violin by patient ===
  Saved: LimmaWilcoxon_DvP_violin_byPatient  [.svg | .pdf | .tiff]

=== UMAP coloured by DvP score ===
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: LimmaWilcoxon_DvP_UMAP_score  [.svg | .pdf | .tiff]

=== Computing gene-DvP correlations (Spearman) ===
  Computing correlations for 23166 genes...
  Done.

=== DvP-annotated volcano ===
  Saved: LimmaWilcoxon_DvP_Volcano_annotated  [.svg | .pdf | .tiff]

=== Overlap analysis: consensus DEGs vs DvP signatures ===

  Overlap table:
                                     Comparison   N
1 Consensus ∩ DvP Differentiated (early + late)  17
2                     Consensus ∩ DvP earlyDiff   3
3                      Consensus ∩ DvP lateDiff  14
4                    Consensus ∩ DvP Progenitor 168
  Saved: DvP_overlap_consensus_vs_signatures.csv

=== UpSet plot: consensus DEGs vs DvP signatures ===
  Saved: LimmaWilcoxon_DvP_UpSet_consensus_vs_signatures  [.svg | .pdf | .tiff]

=== Heatmap — consensus genes by direction + DvP class ===
  Up in FMC: 1219 genes
  Up in SMC: 119 genes
`use_raster` is automatically set to TRUE for a matrix with more than
2000 columns You can control `use_raster` argument by explicitly
setting TRUE/FALSE to it.

Set `ht_opt$message = FALSE` to turn off this message.
  Saved: LimmaWilcoxon_DvP_Heatmap_consensus_byDirection  [.svg | .pdf | .tiff]

=== Saving updated Seurat object ===
  Saved: ./CSCC_6pat_MT10_DvP_limmaWilcoxon_v5.rds

=== Summary ===
  DvP score range : -0.375 — 0.629
  Consensus genes : 1338

  Overlap with DvP signatures:
                                     Comparison   N
1 Consensus ∩ DvP Differentiated (early + late)  17
2                     Consensus ∩ DvP earlyDiff   3
3                      Consensus ∩ DvP lateDiff  14
4                    Consensus ∩ DvP Progenitor 168

  Consensus used: limma ∩ Wilcoxon (n=1338 genes)
  (vs 4-method consensus: n=44 genes)

  Files generated (prefix: LimmaWilcoxon_):
  LimmaWilcoxon_DvP_violin_byTreatment              [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_violin_byPatient                [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_UMAP_score                      [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_Volcano_annotated               [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_UpSet_consensus_vs_signatures   [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_Heatmap_consensus_byDirection   [.svg | .pdf | .tiff]
  LimmaWilcoxon_DvP_overlap_consensus_vs_signatures.csv



###################################################################################

> source("07_CSCC_GSEA_analysis.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

Attaching package: ‘tidyr’

The following object is masked from ‘package:S4Vectors’:

    expand

The following objects are masked from ‘package:Matrix’:

    expand, pack, unpack


=== Loading Seurat object and DEG results ===
  Cells: 2944
  Genes in scores table: 23166

=== Defining three consensus gene sets ===
  Consensus_4methods       : n = 44
  Consensus_LimmaLR        : n = 141
  Consensus_LimmaWilcoxon  : n = 1338

=== Building ranked gene list ===
  Ranked genes: 23166
  Range: -10.47 to 10.41
  Positive (up in FMC): 13001 genes
  Negative (up in SMC): 10165 genes

=== Loading MSigDB gene sets ===
  (First run downloads from MSigDB; subsequent runs use cache)
  Hallmark     : 50 gene sets
  Reactome     : 1839 gene sets
  GO_BP        : 7538 gene sets
  WikiPathways : 925 gene sets
  Oncogenic    : 189 gene sets

=== Running fgsea (nPermSimple = 10000) ===
  This may take 10-20 minutes...
  [Hallmark] running...
  [Reactome] running...
  [GO_BP] running...
  [WikiPathways] running...
  [Oncogenic] running...
  fgsea complete. Total pathways tested: 5890
  Significant (padj < 0.05): 1763

=== Saving result tables ===
  Saved: GSEA_all_results.csv
  Saved: GSEA_all_results_withLeadingEdge.csv

=== Annotating pathways with consensus gene overlap ===
  Saved: GSEA_all_results_consensusAnnotated.csv

=== Generating per-database GSEA figures ===
  Saved: GSEA_Hallmark_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Hallmark_dotplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Reactome_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Reactome_dotplot  [.svg | .pdf | .tiff]
  Saved: GSEA_GO_BP_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_GO_BP_dotplot  [.svg | .pdf | .tiff]
  Saved: GSEA_WikiPathways_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_WikiPathways_dotplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Oncogenic_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Oncogenic_dotplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Hallmark_Reactome_combined  [.svg | .pdf | .tiff]

=== Consensus-specific pathway figures ===

  Processing: Consensus_4methods (n=44)
    Significant pathways with >= 1 consensus gene: 491
    Saved: GSEA_Consensus_4methods_pathways.csv
  Saved: GSEA_Consensus_4methods_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Consensus_4methods_dotplot  [.svg | .pdf | .tiff]

  Processing: Consensus_LimmaLR (n=141)
    Significant pathways with >= 1 consensus gene: 968
    Saved: GSEA_Consensus_LimmaLR_pathways.csv
  Saved: GSEA_Consensus_LimmaLR_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Consensus_LimmaLR_dotplot  [.svg | .pdf | .tiff]

  Processing: Consensus_LimmaWilcoxon (n=1338)
    Significant pathways with >= 1 consensus gene: 1744
    Saved: GSEA_Consensus_LimmaWilcoxon_pathways.csv
  Saved: GSEA_Consensus_LimmaWilcoxon_NES_barplot  [.svg | .pdf | .tiff]
  Saved: GSEA_Consensus_LimmaWilcoxon_dotplot  [.svg | .pdf | .tiff]

=== Cross-consensus pathway comparison ===
  Pathways with genes from all 3 consensus sets: 491
  Saved: GSEA_shared_pathways_all3consensus.csv
Error in tiff(paste0(tmp, ".tiff"), width = width, height = height, units = "in",  : 
  unable to start device 'tiff'
In addition: There were 50 or more warnings (use warnings() to see the first 50)
######################################


> source("08_CSCC_ExternalDatasets_comparison.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)

=== Loading Seurat object and DEG results ===
  Cells: 2944

=== Defining three consensus gene sets ===
  Consensus_4methods       : n = 44
  Consensus_LimmaLR        : n = 141
  Consensus_LimmaWilcoxon  : n = 1338

=== Loading external gene lists ===
  Bailey et al. 2023: 150 total DEGs
    Up in fast (FMC): 115
    Up in slow (SMC): 53
  Immune signatures: 20 cell types | 133 unique genes
  Differentiation genes: 78
  Progenitor genes     : 68

=== Computing overlaps ===

  Overlap summary table:
                Consensus N_consensus Bailey_all Bailey_up_FMC Bailey_up_SMC
1      Consensus_4methods          44          2             1             0
2       Consensus_LimmaLR         141          6             3             0
3 Consensus_LimmaWilcoxon        1338         71            56             0
  Immune_total Diff_genes Prog_genes
1            0          1          1
2            0          2          4
3            3          6         22
  Saved: ExtComp_overlap_summary.csv

=== Detailed Bailey overlap tables ===
  Consensus_4methods ∩ Bailey: n=2 | concordant=1
  Consensus_LimmaLR ∩ Bailey: n=6 | concordant=3
  Consensus_LimmaWilcoxon ∩ Bailey: n=71 | concordant=56

=== UpSet plot — consensus vs external lists ===
  Saved: ExtComp_UpSet_all  [.svg | .pdf | .tiff]

=== Directional concordance with Bailey ===

  Directional concordance:
                Consensus N_overlap N_concordant Pct_concordant
1      Consensus_4methods         2            1           50.0
2       Consensus_LimmaLR         6            3           50.0
3 Consensus_LimmaWilcoxon        71           56           78.9
  Saved: ExtComp_Bailey_directional_concordance  [.svg | .pdf | .tiff]

=== Annotated volcano ===
  Saved: ExtComp_Volcano_annotated  [.svg | .pdf | .tiff]

=== Heatmap — Bailey overlap genes ===
  < 3 genes in 4-method ∩ Bailey — falling back to LimmaLR ∩ Bailey
  Genes in heatmap: 6
  Saved: ExtComp_Heatmap_Bailey_overlap  [.svg | .pdf | .tiff]

=== Immune signature overlap barplot ===
  Saved: ExtComp_Immune_overlap_barplot  [.svg | .pdf | .tiff]

=== Summary ===

  Overlap summary:
                Consensus N_consensus Bailey_all Bailey_up_FMC Bailey_up_SMC
1      Consensus_4methods          44          2             1             0
2       Consensus_LimmaLR         141          6             3             0
3 Consensus_LimmaWilcoxon        1338         71            56             0
  Immune_total Diff_genes Prog_genes
1            0          1          1
2            0          2          4
3            3          6         22

  Directional concordance with Bailey:
                Consensus N_overlap N_concordant Pct_concordant
1      Consensus_4methods         2            1           50.0
2       Consensus_LimmaLR         6            3           50.0
3 Consensus_LimmaWilcoxon        71           56           78.9

  Files generated:
  ExtComp_UpSet_all                     [.svg | .pdf | .tiff]
  ExtComp_Bailey_directional_concordance [.svg | .pdf | .tiff]
  ExtComp_Volcano_annotated              [.svg | .pdf | .tiff]
  ExtComp_Heatmap_Bailey_overlap         [.svg | .pdf | .tiff]
  ExtComp_Immune_overlap_barplot         [.svg | .pdf | .tiff]
  ExtComp_overlap_summary.csv
  ExtComp_Bailey_<consensus>.csv  (x3)

=== Session information ===
There were 50 or more warnings (use warnings() to see the first 50)
##########################################################################

=== Session information ===
There were 50 or more warnings (use warnings() to see the first 50)
#########################################################################################################


> source("09A_CSCC_PublishedSignatures_comparison.R")
Seurat version : 5.5.1
R version      : R version 4.3.3 (2024-02-29)
Loading required package: SeuratObject
Loading required package: sp

Attaching package: ‘SeuratObject’

The following objects are masked from ‘package:base’:

    intersect, t


Attaching package: ‘dplyr’

The following objects are masked from ‘package:stats’:

    filter, lag

The following objects are masked from ‘package:base’:

    intersect, setdiff, setequal, union

Loading required package: grid
========================================
ComplexHeatmap version 2.18.0
Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
Github page: https://github.com/jokergoo/ComplexHeatmap
Documentation: http://jokergoo.github.io/ComplexHeatmap-reference

If you use it in published research, please cite either one:
- Gu, Z. Complex Heatmap Visualization. iMeta 2022.
- Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
    genomic data. Bioinformatics 2016.


The new InteractiveComplexHeatmap package can directly export static 
complex heatmaps into an interactive Shiny app with zero effort. Have a try!

This message can be suppressed by:
  suppressPackageStartupMessages(library(ComplexHeatmap))
========================================

========================================
circlize version 0.4.18
CRAN page: https://cran.r-project.org/package=circlize
Github page: https://github.com/jokergoo/circlize
Documentation: https://jokergoo.github.io/circlize_book/book/

If you use it in published research, please cite:
Gu, Z. circlize implements and enhances circular visualization
  in R. Bioinformatics 2014.

This message can be suppressed by:
  suppressPackageStartupMessages(library(circlize))
========================================


Attaching package: ‘pheatmap’

The following object is masked from ‘package:ComplexHeatmap’:

    pheatmap


=== Loading Seurat object and DEG results ===
  Cells: 2944

=== Defining three consensus gene sets ===
  Consensus_4methods       : n = 44
  Consensus_LimmaLR        : n = 141
  Consensus_LimmaWilcoxon  : n = 1338

=== Loading published cSCC signatures ===
  Signatures loaded:
    Castle_Wysong2021: n = 32
    Wang_2023: n = 17
    Nassir_2025: n = 11
    SkylineDx: n = 23
    Bailey_2023: n = 150

=== Computing overlap matrix ===

  Pairwise intersection matrix:
                       ChienLab_4methods ChienLab_LimmaLR
ChienLab_4methods                     44               44
ChienLab_LimmaLR                      44              141
ChienLab_LimmaWilcoxon                44              120
Castle_Wysong2021                      1                3
Wang_2023                              0                0
Nassir_2025                            0                1
SkylineDx                              0                1
Bailey_2023                            2                6
                       ChienLab_LimmaWilcoxon Castle_Wysong2021 Wang_2023
ChienLab_4methods                          44                 1         0
ChienLab_LimmaLR                          120                 3         0
ChienLab_LimmaWilcoxon                   1338                 3         2
Castle_Wysong2021                           3                32         1
Wang_2023                                   2                 1        17
Nassir_2025                                 3                 0         0
SkylineDx                                   2                 0         0
Bailey_2023                                71                 1         0
                       Nassir_2025 SkylineDx Bailey_2023
ChienLab_4methods                0         0           2
ChienLab_LimmaLR                 1         1           6
ChienLab_LimmaWilcoxon           3         2          71
Castle_Wysong2021                0         0           1
Wang_2023                        0         0           0
Nassir_2025                     11         0           2
SkylineDx                        0        23           0
Bailey_2023                      2         0         150
  Saved: PubSig_intersection_matrix.csv

=== Intersection matrix heatmap ===
  Saved: PubSig_intersection_heatmap  [.svg | .pdf | .tiff]

=== Detailed overlap table ===

  Overlap detail table:
                 Consensus         Signature N_consensus N_signature N_overlap
1       Consensus_4methods Castle_Wysong2021          44          32         1
2       Consensus_4methods       Bailey_2023          44         150         2
3        Consensus_LimmaLR Castle_Wysong2021         141          32         3
4        Consensus_LimmaLR       Nassir_2025         141          11         1
5        Consensus_LimmaLR         SkylineDx         141          23         1
6        Consensus_LimmaLR       Bailey_2023         141         150         6
7  Consensus_LimmaWilcoxon Castle_Wysong2021        1338          32         3
8  Consensus_LimmaWilcoxon         Wang_2023        1338          17         2
9  Consensus_LimmaWilcoxon       Nassir_2025        1338          11         3
10 Consensus_LimmaWilcoxon         SkylineDx        1338          23         2
11 Consensus_LimmaWilcoxon       Bailey_2023        1338         150        71
   Pct_of_consensus Pct_of_signature Bailey_concordance_pct
1               2.3              3.1                     NA
2               4.5              1.3                   50.0
3               2.1              9.4                     NA
4               0.7              9.1                     NA
5               0.7              4.3                     NA
6               4.3              4.0                   50.0
7               0.2              9.4                     NA
8               0.1             11.8                     NA
9               0.2             27.3                     NA
10              0.1              8.7                     NA
11              5.3             47.3                   78.9
  Saved: PubSig_overlap_detail.csv

=== UpSet plot — all sets ===
Error in `geom_bar()`:
! Problem while computing aesthetics.
ℹ Error occurred in the 2nd layer.
Caused by error:
! object 'set' not found
Run `rlang::last_trace()` to see where the error occurred.
Warning message:
Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
ℹ Please use `linewidth` instead.
ℹ The deprecated feature was likely used in the ComplexUpset package.
  Please report the issue at <https://github.com/krassowski/complex-upset/issues>.
This warning is displayed once per session.
Call `lifecycle::last_lifecycle_warnings()` to see where this warning was generated. 
> # Corregir el UpSet — reemplazar upset_set_size con versión simple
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
    subtitle = "Castle/Wysong 2021 | Wang 2023 | Nassir 2025 | SkylineDx | Bailey 2023"
  ) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 11),
    plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 8)
  )

save_plot(p_upset_all, "PubSig_UpSet_allSets",
          width = 18, height = 9)
  Saved: PubSig_UpSet_allSets  [.svg | .pdf | .tiff]
Warning messages:
1: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <e2>
2: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <80>
3: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <94>
4: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <e2>
5: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <80>
6: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <94>
7: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <e2>
8: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <80>
9: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'cSCC gene set intersections — Chien Lab vs Published Signatures' in 'mbcsToSbcs': dot substituted for <94>
> filter(overlap_detail, Consensus == "Consensus_4methods", 
       Signature == "Bailey_2023")$Genes
[1] "CTPS1, PLAUR

PLAUR (uPAR)  urokinase-type plasminogen activator receptor. Directly involved in tumour invasion and cell migration in cSCC. 
                Its presence in both consensus lists (ours and Bailey’s) with the same direction provides strong validation.
CTPS1  CTP synthase 1, involved in nucleotide synthesis and proliferation. It also appears in Bailey’s ‘up in fast’ list.

###################################################################################################################################

wget "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz" \
  -O ./GEO_data/GSE144236_cSCC_counts.txt.gz

> download.file(
  url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz",
  destfile = file.path(GEO_DIR, "GSE144236", "GSE144236_cSCC_counts.txt.gz"),
  mode = "wb"
)

> source("09B_CSCC_GEO_datasets_analysis.R")
R version: R version 4.3.3 (2024-02-29)

=== Loading our DEG results ===
  Consensus_4methods      : n = 44
  Consensus_LimmaLR       : n = 141
  Consensus_LimmaWilcoxon : n = 1338


========================================
PART A: GSE144236 — Ji et al. Cell 2020
========================================

=== Downloading GSE144236 ===
  Note: First download may take 10-30 minutes (~2 GB)
  Attempting direct download from NCBI FTP...
trying URL 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz'
Content type 'application/x-gzip' length 133352523 bytes (127.2 MB)
==================================================
downloaded 127.2 MB

  Download complete: ./GEO_data/GSE144236/GSE144236_cSCC_counts.txt.gz
  Found: ./GEO_data/GSE144236/GSE144236_cSCC_counts.txt.gz

=== Loading GSE144236 count matrix ===
  Matrix dimensions: 32740 genes x 48164 cells
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Data is of class matrix. Coercing to dgCMatrix.
Found 2 file(s)
GSE144236-GPL20301_series_matrix.txt.gz
GSE144236-GPL21103_series_matrix.txt.gz
  Seurat object: 48164 cells
  No annotation file found — using barcode pattern for tissue assignment
  Ji et al. barcodes encode patient + tissue type

=== Normalising GSE144236 and computing module scores ===
Consensus_4methods: 39 / 44 genes in Ji dataset
  Consensus_LimmaLR: 129 / 141 genes in Ji dataset
  Consensus_LimmaWilcoxon: 1261 / 1338 genes in Ji dataset

=== Module scores: Tumour vs Normal (Ji et al.) ===
  Saved: GEO_Ji2020_ModuleScores_TumourVsNormal  [.svg | .pdf | .tiff]
  GSE144236 analysis complete.


========================================
PART B: Bulk microarray datasets
========================================

=== Downloading bulk microarray datasets ===
  This may take 5-15 minutes per dataset on first run...

  Downloading: GSE7553 ...
Found 1 file(s)
GSE7553_series_matrix.txt.gz
Using locally cached version: ./GEO_data/GSE7553_series_matrix.txt.gz
Using locally cached version of GPL570 found here:
./GEO_data/GPL570.annot.gz 
  GSE7553: 54675 probes x 87 samples
  Tumour: 26 | Normal: 5 | Unassigned: 56
  Using gene symbol column: 'Gene symbol'
  Log2-transforming expression matrix (values > 100 detected)
  Genes after collapse: 21755

  Downloading: GSE42677 ...
Found 1 file(s)
GSE42677_series_matrix.txt.gz
Using locally cached version: ./GEO_data/GSE42677_series_matrix.txt.gz
Using locally cached version of GPL571 found here:
./GEO_data/GPL571.annot.gz 
  GSE42677: 22277 probes x 25 samples
  Tumour: 13 | Normal: 10 | Unassigned: 2
  Using gene symbol column: 'Gene symbol'
  Genes after collapse: 13101

  Downloading: GSE45164 ...
Found 1 file(s)
GSE45164_series_matrix.txt.gz
Using locally cached version: ./GEO_data/GSE45164_series_matrix.txt.gz
Using locally cached version of GPL571 found here:
./GEO_data/GPL571.annot.gz 
  GSE45164: 22277 probes x 13 samples
  Tumour: 10 | Normal: 3 | Unassigned: 0
  Using gene symbol column: 'Gene symbol'
  Genes after collapse: 13101

  Downloading: GSE2503 ...
Found 1 file(s)
GSE2503_series_matrix.txt.gz
Using locally cached version: ./GEO_data/GSE2503_series_matrix.txt.gz
Using locally cached version of GPL96 found here:
./GEO_data/GPL96.annot.gz 
  GSE2503: 22283 probes x 15 samples
  Tumour: 4 | Normal: 6 | Unassigned: 5
  Using gene symbol column: 'Gene symbol'
  Log2-transforming expression matrix (values > 100 detected)
  Genes after collapse: 13101

  Downloading: GSE117247 ...
Found 1 file(s)
GSE117247_series_matrix.txt.gz
Using locally cached version: ./GEO_data/GSE117247_series_matrix.txt.gz
Using locally cached version of GPL8300 found here:
./GEO_data/GPL8300.annot.gz 
  GSE117247: 12625 probes x 23 samples
  Tumour: 13 | Normal: 10 | Unassigned: 0
  Using gene symbol column: 'Gene symbol'
  Genes after collapse: 9084

  Successfully processed: GSE7553, GSE42677, GSE45164, GSE2503, GSE117247

=== Running limma DEG analysis per dataset ===
  GSE7553 DEGs (padj<0.05, |FC|>log2(1.5)): 956
  GSE42677 DEGs (padj<0.05, |FC|>log2(1.5)): 5056
  GSE45164 DEGs (padj<0.05, |FC|>log2(1.5)): 474
  GSE2503 DEGs (padj<0.05, |FC|>log2(1.5)): 21
  GSE117247 DEGs (padj<0.05, |FC|>log2(1.5)): 1974
  Saved: GEO_bulk_DEGs_perDataset.csv

=== Merging training set (GSE7553 + GSE42677 + GSE45164) ===
  Common genes across training datasets: 13101
  Merged: 67 samples | 13101 genes
        batch_vec
         GSE42677 GSE45164 GSE7553
  Normal       10        3       5
  Tumour       13       10      26
Found3batches
Adjusting for1covariate(s) or covariate level(s)
Standardizing Data across genes
Fitting L/S model and finding priors
Finding parametric adjustments
Adjusting the Data

  ComBat correction complete.
  Training set meta-DEGs: 2339
  Saved: GEO_training_DEGs_ComBat.csv

=== Validation set (GSE2503 + GSE117247) ===
  Test set: 33 samples | 8926 genes
Found 506 genes with uniform expression within a single batch (all zeros); these will not be adjusted for batch.
Found2batches
Adjusting for1covariate(s) or covariate level(s)
Standardizing Data across genes
Fitting L/S model and finding priors
Finding parametric adjustments
Adjusting the Data

  Test set DEGs: 1571
  Saved: GEO_test_DEGs_ComBat.csv

=== Overlap: consensus DEGs vs bulk tumour-vs-normal DEGs ===

  Training (GSE7553+42677+45164) — Up in tumour: 1243 | Down in tumour: 1096

  Test (GSE2503+117247) — Up in tumour: 810 | Down in tumour: 761

  Overlap results:
                    Bulk_dataset               Consensus FMC_in_bulkUp
1 Training (GSE7553+42677+45164)      Consensus_4methods             3
2 Training (GSE7553+42677+45164)       Consensus_LimmaLR            15
3 Training (GSE7553+42677+45164) Consensus_LimmaWilcoxon           170
4          Test (GSE2503+117247)      Consensus_4methods             6
5          Test (GSE2503+117247)       Consensus_LimmaLR            16
6          Test (GSE2503+117247) Consensus_LimmaWilcoxon           117
  SMC_in_bulkDn
1             1
2             5
3            13
4             0
5             2
6             7
  Saved: GEO_bulk_consensus_overlap.csv

=== Expression boxplots — consensus genes in bulk datasets ===
  Saved: GEO_bulk_consensus4m_boxplots  [.svg | .pdf | .tiff]

=== Bulk volcano annotated with our consensus ===
  Saved: GEO_bulk_volcano_consensusAnnotated  [.svg | .pdf | .tiff]

=== Summary ===

  Bulk datasets processed: GSE7553, GSE42677, GSE45164, GSE2503, GSE117247

  Consensus overlap with bulk tumour-vs-normal DEGs:
                    Bulk_dataset               Consensus FMC_in_bulkUp
1 Training (GSE7553+42677+45164)      Consensus_4methods             3
2 Training (GSE7553+42677+45164)       Consensus_LimmaLR            15
3 Training (GSE7553+42677+45164) Consensus_LimmaWilcoxon           170
4          Test (GSE2503+117247)      Consensus_4methods             6
5          Test (GSE2503+117247)       Consensus_LimmaLR            16
6          Test (GSE2503+117247) Consensus_LimmaWilcoxon           117
  SMC_in_bulkDn
1             1
2             5
3            13
4             0
5             2
6             7
                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                        Genes_FMC_bulkUp
1                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    ASF1B, CTPS1, PLAUR
2                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           AKR1B10, ASF1B, CARHSP1, CEMIP, CTPS1, EPHA2, KCNJ15, KRT18, LTBP1, MCM6, MFAP2, PLAUR, SNRNP25, TGFA, TOP2A
3 ACOT9, AEN, AHCY, AKIP1, AKR1B10, ALDH1A3, ANAPC15, AP2M1, ASF1B, ATAD2, ATP1B1, AURKB, BAK1, BIRC5, BLM, BPGM, BSG, BUB1B, BYSL, C11orf24, CARHSP1, CASP1, CCNB1, CCNB2, CDC20, CDC25B, CDC45, CDCA3, CDCA8, CDK2AP2, CDK4, CENPE, CENPM, CENPN, CEP55, CIB1, CKS1B, CKS2, COTL1, CTPS1, CWF19L1, CYP27B1, DLGAP5, DTYMK, EIF5, EPHA2, ETV4, FAM169A, FOSL1, FOXM1, FST, GALE, GANAB, GGH, GINS2, GNAI2, GOLM1, GOT2, HDAC1, HMGB3, IFRD2, IL4R, IMPDH1, IRF1, ITGA2, KIF14, KIF23, KIF2C, KPNA2, KRT18, KRT75, LFNG, LIPA, LMNB2, LRRC59, LTBP1, MAPRE1, MCM2, MCM6, MCUB, MELK, MFAP2, MKI67, MRPL12, MRPL15, MRPS12, MYBL2, NCAPH, NDC1, NDC80, NDUFA7, NETO2, NOLC1, NUP37, OAS3, PAFAH1B3, PDPN, PDSS1, PGP, PHC2, PHLDA3, PKMYT1, PLAU, PLAUR, PLEK2, PLK1, PNP, POLE2, POLR2G, POLR2H, POLR3K, PRC1, PRDX4, PRKAR1B, PRMT1, PSMB10, PSMB9, PSMD2, PTK7, PTTG1, QSOX1, RAB38, RAC2, RAD54L, RANBP1, RASIP1, RFC4, RPS6KA1, RRM2, RRP9, RUVBL1, SECTM1, SERPINE1, SFRP1, SH2D2A, SH3BP1, SLC5A6, SLC7A5, SLC9A3R1, SNRNP25, SNRPC, SP110, SPRY4, SRM, ST14, ST5, STIL, STMN1, TACC3, TAP2, TDP1, TFDP1, TGFA, TIGAR, TIMM10, TK1, TMEM14A, TOMM22, TOP2A, TPX2, TRIP13, TTK, TUBB, TUBG1, UBE2S, UCHL3, VSNL1, WDR77, XDH, ZWINT
4                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                             CTPS1, EDEM1, PLAUR, PTAFR, SLC30A1, TUBB3
5                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                     AKR1B10, CDK1, CDKN1A, CEMIP, CLP1, CTPS1, EDEM1, EPHA2, KCNJ15, PHLDA2, PLAUR, PTAFR, SLC30A1, TGFA, TOP2A, TUBB3
6                                                                                                                                                                                                                                                                                                                                                                                                          ABCE1, AKR1B10, ALDH1A3, AURKA, BPGM, BTG3, BUB1B, BYSL, CA2, CASP1, CCNA2, CCNB1, CCNB2, CCNE2, CDC20, CDK1, CDKN1A, CENPF, CKS2, CLP1, CTPS1, DLGAP5, DNMT1, DUSP5, EDEM1, EIF2S1, EIF4A3, EIF5, EPHA2, ERI2, EZH2, F2RL1, FGFBP1, FOS, FURIN, G3BP1, GART, GGCT, GGH, GINS1, GYS1, H2AFX, HDAC1, HYOU1, ICMT, IDH3A, IL1RAP, IL4R, IRF1, KIF11, KIF14, KIF2C, KPNA2, KRT75, LMNB2, LYPLA1, MAD2L1, MANF, MAPRE1, MELK, NDC80, NME1, NQO1, PCNA, PFKP, PHLDA2, PLAU, PLAUR, PLK1, PNP, PSMB2, PSMD2, PSMG1, PTAFR, PTK7, PTS, PTTG1, PUDP, QSOX1, RAB27A, RAC2, RCC1, RCN2, RFK, RRM2, SERPINE1, SLC10A3, SLC20A1, SLC30A1, SLC7A5, SLC9A3R1, SMC4, SMNDC1, SPAG5, ST14, STIL, STMN1, TFAM, TFDP1, TGFA, TK1, TMX1, TOP2A, TPX2, TRAF3IP2, TRIAP1, TRIP13, TTK, TUBB3, TUBG1, TYMS, UBE2C, UCHL3, USP1, VSNL1, WDR77, ZWINT

  Files generated:
  GEO_Ji2020_ModuleScores_TumourVsNormal  [.svg | .pdf | .tiff]
  GEO_bulk_consensus4m_boxplots           [.svg | .pdf | .tiff]
  GEO_bulk_volcano_consensusAnnotated     [.svg | .pdf | .tiff]
  GEO_bulk_DEGs_perDataset.csv
  GEO_training_DEGs_ComBat.csv
  GEO_test_DEGs_ComBat.csv
  GEO_bulk_consensus_overlap.csv

=== Session information ===
There were 37 warnings (use warnings() to see them)
##########################################################################################################
> source("10A_CSCC_export_for_scMalignantFinder.R")

[TIMER] Script started: 2026-10-05 15:42:35

Attaching package: ‘Matrix’

The following objects are masked from ‘package:tidyr’:

    expand, pack, unpack


=== Loading Seurat object ===
  Cells loaded       : 2944
  Patients           : CSCC05, CSCC06, CSCC08, CSCC10, CSCC15, CSCC27
  Treatment groups   : fast, slow
  SingleR annotation : 

Epithelial cells      Fibroblasts    Keratinocytes        Pericytes 
             107               22             2813                2 

=== Exporting all cells (no pre-filtering) ===
  Total cells to export: 2944
  (scMalignantFinder performs best on the full dataset)

=== Exporting raw counts ===
  Matrix dimensions: 23170 genes x 2944 cells
  Written: matrix.mtx
  Written: features.tsv  (23170 genes)
  Written: barcodes.tsv  (2944 cells)

=== Exporting metadata ===
  Written: metadata.csv  (2944 cells x 18 columns)
  Columns exported: treatment, patient, batch, sample, nCount_RNA, nFeature_RNA, percentMT, percentRIBO, Phase, S.Score, G2M.Score, CCDifference, singleR_blueprint_main, singleR_blueprint_fine, singleR_hpca_main, singleR_hpca_fine, is_epithelial, seurat_clusters

=== Exporting UMAP coordinates ===
  Written: umap_coordinates.csv  (2944 cells)

=== Export complete ===

  Files in ./scMalignantFinder_input/:
    matrix.mtx      — raw counts (23170 genes x 2944 cells)
    features.tsv    — gene names
    barcodes.tsv    — cell barcodes
    metadata.csv    — cell metadata
    umap_coordinates.csv — UMAP embeddings

=== NEXT STEPS ===

  1. Ensure model files are downloaded:
     mkdir -p pretrained_model
     cd pretrained_model
     wget https://zenodo.org/records/17888140/files/model.joblib
     wget https://zenodo.org/records/17888140/files/ordered_feature.tsv
     cd ..

  2. Run scMalignantFinder (Python):
     pixi run python 10B_CSCC_run_scMalignantFinder.py

  3. Import results and visualise (R):
     source('10C_CSCC_scMalignantFinder_analysis.R')

[TIMER] Script finished : 2026-10-05 15:43:42
[TIMER] Total runtime   : 1 min 7.4 sec  (67.4 sec total)

=== Session information ===

###########################################################################################
cd ~/
pixi init scmalignant_env
cd scmalignant_env
pixi add python=3.10
pixi add --pypi scMalignantFinder scanpy anndata pandas scipy

# 2. Verificar que funciona
pixi run python -c "import anndata; print('anndata OK')"

pixi add python=3.10
pixi add --pypi scMalignantFinder scanpy anndata pandas scipy

# 2. Verificar que funciona
pixi run python -c "import anndata; print('anndata OK')"
✔ Created /home/lopez_cascales/scmalignant_env/pixi.toml
✔ Added python=3.10
✔ Added scMalignantFinder >=1.2.0, <2
✔ Added scanpy >=1.9.3, <2
✔ Added anndata >=0.9.1, <0.10
✔ Added pandas >=2.1.4, <3
✔ Added scipy >=1.13.1, <2
Added these as pypi-dependencies.
anndata OK

# 3. Correr el script desde tu home, apuntando a los datos en SMB
WORK_DIR="/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/cSCC_RGR/Analysis/CSCCsamples"

# Mover los archivos del modelo a local también (SMB da problemas con locks)
mkdir -p ~/pretrained_model
cp "$WORK_DIR/pretrained_model/model.joblib" ~/pretrained_model/
cp "$WORK_DIR/pretrained_model/ordered_feature.tsv" ~/pretrained_model/

# Copiar también el input a local (recomendado — más rápido y sin errores de red)
cp -r "$WORK_DIR/scMalignantFinder_input" ~/scMalignantFinder_input

# 4. Correr el script desde ~/scmalignant_env con paths locales
cd ~/scmalignant_env
pixi run python "$WORK_DIR/10B_CSCC_run_scMalignantFinder.py"


lopez_cascales@BM-581122AEE16D:~/scmalignant_env$ WORK="/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/cSCC_RGR/Analysis/CSCCsamples"

# Copiar input a local
mkdir -p ~/scMalignantFinder_input
cp "$WORK/scMalignantFinder_input/"* ~/scMalignantFinder_input/

# Copiar modelo a local (renombrando los .2)
mkdir -p ~/pretrained_model
cp "$WORK/pretrained_model/model.joblib.2"      ~/pretrained_model/model.joblib
cp "$WORK/pretrained_model/ordered_feature.tsv.2" ~/pretrained_model/ordered_feature.tsv

# Verificar que están todos
ls ~/scMalignantFinder_input/
ls ~/pretrained_model/
barcodes.tsv  features.tsv  matrix.mtx  metadata.csv  umap_coordinates.csv
model.joblib  ordered_feature.tsv

# Copiar el script a local
cp "$WORK/10B_CSCC_run_scMalignantFinder.py" ~/10B_CSCC_run_scMalignantFinder.py

# Correr desde home directamente
cd ~
pixi run --manifest-path ~/scmalignant_env/pixi.toml python ~/10B_CSCC_run_scMalignantFinder.py

[TIMER] Script started: 2026-10-05 15:50:20

=== Checking input files ===
  All input files found.

=== Loading count matrix ===
  Matrix  : 23170 genes x 2944 cells
  Metadata: 2944 cells x 18 columns
  AnnData : 2944 cells x 23170 genes

  Metadata columns available:
    treatment
    patient
    batch
    sample
    nCount_RNA
    nFeature_RNA
    percentMT
    percentRIBO
    Phase
    S.Score
    G2M.Score
    CCDifference
    singleR_blueprint_main
    singleR_blueprint_fine
    singleR_hpca_main
    singleR_hpca_fine
    is_epithelial
    seurat_clusters

  Treatment distribution:
treatment
fast    1476
slow    1468

  Patient distribution:
patient
CSCC10    618
CSCC06    582
CSCC27    455
CSCC08    446
CSCC05    428
CSCC15    415

=== Running scMalignantFinder ===
  Pre-trained model : pretrained_model/
  norm_type = True  (applies sc.pp.normalize_total(target_sum=1e4))
  Using raw counts — normalisation done internally by scMalignantFinder
/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/dask/dataframe/__init__.py:31: FutureWarning: The legacy Dask DataFrame implementation is deprecated and will be removed in a future version. Set the configuration option `dataframe.query-planning` to `True` or None to enable the new Dask Dataframe implementation and silence this warning.
  warnings.warn(
Traceback (most recent call last):
  File "/home/lopez_cascales/10B_CSCC_run_scMalignantFinder.py", line 132, in <module>
    from scMalignantFinder import classifier
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/scMalignantFinder/__init__.py", line 2, in <module>
    from . import spatial 
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/scMalignantFinder/spatial.py", line 3, in <module>
    import squidpy as sq
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/squidpy/__init__.py", line 3, in <module>
    from squidpy import datasets, gr, im, pl, read, tl
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/squidpy/gr/__init__.py", line 2, in <module>
    from squidpy.gr._build import spatial_neighbors
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/squidpy/gr/_build.py", line 24, in <module>
    from spatialdata import SpatialData
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/__init__.py", line 58, in <module>
    from spatialdata import dataloader, datasets, models, transformations
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/datasets.py", line 20, in <module>
    from spatialdata._core.operations.aggregate import aggregate
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/_core/operations/aggregate.py", line 19, in <module>
    from spatialdata._core.operations._utils import _parse_element
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/_core/operations/_utils.py", line 7, in <module>
    from spatialdata.models import SpatialElement, get_axes_names, get_spatial_axes
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/models/__init__.py", line 19, in <module>
    from spatialdata.models.models import (
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/spatialdata/models/models.py", line 26, in <module>
    from xarray_schema.components import (
  File "/home/lopez_cascales/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/xarray_schema/__init__.py", line 1, in <module>
    from pkg_resources import DistributionNotFound, get_distribution
ModuleNotFoundError: No module named 'pkg_resources'

 # Parchear el __init__.py de scMalignantFinder para eliminar la importación de spatial
INIT_FILE=~/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/scMalignantFinder/__init__.py

echo "Contenido actual:"
cat "$INIT_FILE"

# Comentar la línea que importa spatial
sed -i 's/^from \. import spatial/# from . import spatial  # disabled: broken squidpy deps/' "$INIT_FILE"

echo "Contenido después del parche:"
cat "$INIT_FILE"
Contenido actual:
from . import classifier
from . import spatial 
import warnings
import pandas as pd
import logging
from ._version import __version__

warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=pd.errors.PerformanceWarning)
Contenido después del parche:
from . import classifier
# from . import spatial  # disabled: broken squidpy deps 
import warnings
import pandas as pd
import logging
from ._version import __version__

warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=pd.errors.PerformanceWarning)


lopez_cascales@BM-581122AEE16D:~$ cd ~
pixi run --manifest-path ~/scmalignant_env/pixi.toml python ~/10B_CSCC_run_scMalignantFinder.py

[TIMER] Script started: 2026-10-05 15:51:55

=== Checking input files ===
  All input files found.

=== Loading count matrix ===
  Matrix  : 23170 genes x 2944 cells
  Metadata: 2944 cells x 18 columns
  AnnData : 2944 cells x 23170 genes

  Metadata columns available:
    treatment
    patient
    batch
    sample
    nCount_RNA
    nFeature_RNA
    percentMT
    percentRIBO
    Phase
    S.Score
    G2M.Score
    CCDifference
    singleR_blueprint_main
    singleR_blueprint_fine
    singleR_hpca_main
    singleR_hpca_fine
    is_epithelial
    seurat_clusters

  Treatment distribution:
treatment
fast    1476
slow    1468

  Patient distribution:
patient
CSCC10    618
CSCC06    582
CSCC27    455
CSCC08    446
CSCC05    428
CSCC15    415

=== Running scMalignantFinder ===
  Pre-trained model : pretrained_model/
  norm_type = True  (applies sc.pp.normalize_total(target_sum=1e4))
  Using raw counts — normalisation done internally by scMalignantFinder
Model features: 2707
Missing features: 73 (2.70%)

=== scMalignantFinder results ===

  Prediction distribution:
scMalignantFinder_prediction
Malignant    2943
Normal          1

  Malignancy probability summary:
count    2944.000000
mean        0.986110
std         0.028976
min         0.433114
25%         0.986214
50%         0.991030
75%         0.994161
max         0.999655

  scMalignantFinder prediction x Treatment (FMC/SMC):
scMalignantFinder_prediction  Malignant  Normal
treatment                                      
fast                               1476       0
slow                               1467       1

  scMalignantFinder prediction x Patient:
scMalignantFinder_prediction  Malignant  Normal
patient                                        
CSCC05                              427       1
CSCC06                              582       0
CSCC08                              446       0
CSCC10                              618       0
CSCC15                              415       0
CSCC27                              455       0

  scMalignantFinder prediction x singleR_blueprint_main:
scMalignantFinder_prediction  Malignant  Normal
singleR_blueprint_main                         
Epithelial cells                    106       1
Fibroblasts                          22       0
Keratinocytes                      2813       0
Pericytes                             2       0

  Malignancy probability by treatment:
            count      mean       std       min       25%       50%       75%       max
treatment                                                                              
fast       1476.0  0.987818  0.019677  0.525076  0.986702  0.991107  0.993906  0.998739
slow       1468.0  0.984393  0.035906  0.433114  0.985431  0.990999  0.994323  0.999655

  Malignancy probability by patient:
         count      mean       std       min       25%       50%       75%       max
patient                                                                             
CSCC05   428.0  0.987599  0.031227  0.433114  0.987807  0.992229  0.994823  0.998739
CSCC06   582.0  0.989112  0.014851  0.693339  0.987657  0.991382  0.994339  0.999312
CSCC08   446.0  0.986477  0.035983  0.517253  0.987970  0.992542  0.995218  0.998713
CSCC10   618.0  0.986908  0.025347  0.597831  0.986908  0.991257  0.993944  0.999057
CSCC15   415.0  0.984985  0.019503  0.811280  0.983454  0.989320  0.993075  0.997718
CSCC27   455.0  0.980452  0.041309  0.524043  0.981795  0.988400  0.992125  0.999655

=== Saving results ===
  Saved: scMalignantFinder_results.csv
  Saved: CSCC_scMalignantFinder.h5ad

[TIMER] Script finished : 2026-10-05 15:51:57
[TIMER] Total runtime   : 0 min 1.8 sec  (1.8 sec total)

=== Next step ===
  In R, run Script 10C:
    source('10C_CSCC_scMalignantFinder_analysis.R')
  Or import manually:
    res <- read.csv('scMalignantFinder_results.csv', row.names = 1)
    sObj <- AddMetaData(sObj, res)


WORK="/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/cSCC_RGR/Analysis/CSCCsamples"

cp ~/scMalignantFinder_results.csv "$WORK/"
cp ~/CSCC_scMalignantFinder.h5ad "$WORK/"

###########################################################################################################

> source("10C_CSCC_scMalignantFinder_analysis.R")

[TIMER] Script started: 2026-10-05 15:54:16

=== Loading Seurat object ===
  Cells: 2944

=== Importing scMalignantFinder results ===
  Cells in results : 2944
  Prediction distribution:

Malignant    Normal 
     2943         1 

  Added columns: scMalignantFinder_prediction, malignancy_probability

=== Summary tables ===

  Q1 — Malignancy rate per treatment:
# A tibble: 3 × 4
# Groups:   treatment [2]
  treatment scMalignantFinder_prediction     n   pct
  <chr>     <chr>                        <int> <dbl>
1 fast      Malignant                     1476 100  
2 slow      Malignant                     1467  99.9
3 slow      Normal                           1   0.1

  Agreement: SingleR (blueprint_main) vs scMalignantFinder:
                  scMalignant
SingleR            Malignant Normal
  Epithelial cells       106      1
  Fibroblasts             22      0
  Keratinocytes         2813      0
  Pericytes                2      0
  Tables saved.

=== Statistical tests ===

  Global Fisher's test (FMC vs SMC malignancy rate):
  p-value = 0.4986
  Odds ratio = 0
         malignant
treatment FALSE TRUE
     fast     0 1476
     slow     1 1467

  Wilcoxon test (malignancy probability FMC vs SMC):
  p-value = 7.5e-01

  Per-patient Wilcoxon tests:
# A tibble: 6 × 5
  patient   p_value median_fast median_slow    p_adj
  <chr>       <dbl>       <dbl>       <dbl>    <dbl>
1 CSCC05  0.588           0.992       0.992 0.882   
2 CSCC06  0.0000206       0.991       0.993 0.000124
3 CSCC08  0.785           0.992       0.993 0.942   
4 CSCC10  0.993           0.991       0.991 0.993   
5 CSCC15  0.0252          0.990       0.988 0.0595  
6 CSCC27  0.0298          0.989       0.987 0.0595  

=== UMAP plots ===
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: SMF_UMAP_malignancy  [.svg | .pdf | .tiff]

=== Violin plots ===
  Saved: SMF_violin_malignancyProbability  [.svg | .pdf | .tiff]

=== Stacked barplot ===
  Saved: SMF_barplot_malignancy_perPatient  [.svg | .pdf | .tiff]

=== Pairwise agreement heatmap ===
  Saved: SMF_agreement_heatmap  [.svg | .pdf | .tiff]

=== DEG analysis: Malignant FMC vs Malignant SMC ===
  Malignant cells: 2943 / 2944 total
  Malignant FMC: 1476
  Malignant SMC: 1467
  DEGs in malignant cells (padj<0.05): 449
  Saved: SMF_DEGs_malignantFMC_vs_malignantSMC.csv
  Saved: SMF_volcano_malignantFMC_vs_malignantSMC  [.svg | .pdf | .tiff]

=== Saving updated Seurat object ===
  Saved: ./CSCC_6pat_MT10_scMalignantFinder_v5.rds

=== Summary ===

  scMalignantFinder results:
      
       Malignant Normal
  fast      1476      0
  slow      1467      1

  Fisher's test (malignancy rate FMC vs SMC):
  p = 0.4986 | OR = 0

  Wilcoxon (malignancy probability FMC vs SMC):
  p = 7.5e-01

  Files generated:
  SMF_UMAP_malignancy                      [.svg | .pdf | .tiff]
  SMF_violin_malignancyProbability         [.svg | .pdf | .tiff]
  SMF_barplot_malignancy_perPatient        [.svg | .pdf | .tiff]
  SMF_agreement_heatmap                    [.svg | .pdf | .tiff]
  SMF_volcano_malignantFMC_vs_malignantSMC [.svg | .pdf | .tiff]
  SMF_malignancy_byTreatment.csv
  SMF_malignancy_byPatient_treatment.csv
  SMF_agreement_SingleR_vs_scMalignantFinder.csv
  SMF_wilcoxon_perPatient.csv
  SMF_DEGs_malignantFMC_vs_malignantSMC.csv
  CSCC_6pat_MT10_scMalignantFinder_v5.rds

[TIMER] Script finished : 2026-10-05 15:56:37
[TIMER] Total runtime   : 2 min 20.3 sec  (140.3 sec total)

=== Session information ===
There were 18 warnings (use warnings() to see them)


############################################################################################

> source("11_CSCC_CellCycle_analysis.R")

[TIMER] Script started: 2026-10-05 16:03:18

=== Loading Seurat object ===
  Cells: 2944
  Cell cycle phase distribution:
     
      fast slow
  G1   370  565
  G2M  743  610
  S    363  293

=== Computing phase proportions ===

  Phase proportions (%):
  Phase Treatment Percentage   N
1    G1      fast   25.06775 370
2   G2M      fast   50.33875 743
3     S      fast   24.59350 363
4    G1      slow   38.48774 565
5   G2M      slow   41.55313 610
6     S      slow   19.95913 293

=== Plot 1: Stacked barplot ===
  Saved: CC_stacked_barplot  [.svg | .pdf | .tiff]

=== Plot 2: Grouped barplot per patient ===

  Phase tests (FMC vs SMC per patient):
# A tibble: 3 × 4
  Phase p_value p_adj signif
  <fct>   <dbl> <dbl> <chr> 
1 G1      0.240 0.240 ns    
2 S       0.132 0.240 ns    
3 G2M     0.240 0.240 ns    
  Saved: CC_grouped_barplot_perPatient  [.svg | .pdf | .tiff]

=== Computing proliferation score ===
  Proliferation genes in data: 29 / 29
  Proliferation score Wilcoxon p = 1.24e-22
  Saved: CC_proliferation_score_violin  [.svg | .pdf | .tiff]

=== Cycling cells analysis ===

  Cycling cells summary:
# A tibble: 2 × 3
  treatment mean_pct sd_pct
  <chr>        <dbl>  <dbl>
1 fast          72.7   14.3
2 slow          60.2   15.1
  Cycling fraction Wilcoxon p = 0.2403
  Saved: CC_cycling_cells_pct  [.svg | .pdf | .tiff]

=== S.Score and G2M.Score violins ===
  Saved: CC_SG2M_scores_violin  [.svg | .pdf | .tiff]

=== UMAP coloured by cell cycle ===
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: CC_UMAP_cellcycle  [.svg | .pdf | .tiff]

=== Combined panel ===
  Saved: CC_combined_panel  [.svg | .pdf | .tiff]

=== Summary ===

  Phase distribution (%):
# A tibble: 3 × 3
  Phase  fast  slow
  <fct> <dbl> <dbl>
1 G1     25.1  38.5
2 G2M    50.3  41.6
3 S      24.6  20.0

  Cycling cells (S + G2M):
# A tibble: 2 × 3
  treatment mean_pct sd_pct
  <chr>        <dbl>  <dbl>
1 fast          72.7   14.3
2 slow          60.2   15.1
  Wilcoxon p = 0.2403

  Phase Wilcoxon tests (BH-adjusted):
# A tibble: 3 × 4
  Phase p_value p_adj signif
  <fct>   <dbl> <dbl> <chr> 
1 G1      0.240 0.240 ns    
2 S       0.132 0.240 ns    
3 G2M     0.240 0.240 ns    

  Files generated:
  CC_stacked_barplot               [.svg | .pdf | .tiff]
  CC_grouped_barplot_perPatient    [.svg | .pdf | .tiff]
  CC_proliferation_score_violin    [.svg | .pdf | .tiff]
  CC_cycling_cells_pct             [.svg | .pdf | .tiff]
  CC_SG2M_scores_violin            [.svg | .pdf | .tiff]
  CC_UMAP_cellcycle                [.svg | .pdf | .tiff]
  CC_combined_panel                [.svg | .pdf | .tiff]
  CC_phase_proportions.csv
  CC_phase_proportions_perPatient.csv
  CC_cycling_cells_perPatient.csv

[TIMER] Script finished : 2026-10-05 16:03:46
[TIMER] Total runtime   : 0 min 28.1 sec  (28.1 sec total)

=== Session information ===
There were 42 warnings (use warnings() to see them)


##############################################################################


> source("12_CSCC_ReferenceMapping_Ji2020.R")

[TIMER] Script started: 2026-10-05 16:08:34

=== Loading query Seurat object (FMC/SMC) ===
  Query cells: 2944
  FMC: 1476 | SMC: 1468

=== Loading Ji et al. 2020 reference ===
  Building reference from: ./GEO_data/GSE144236/GSE144236_cSCC_counts.txt.gz
  (This will take 10-20 minutes — cached afterwards)
  Loading count matrix...
  Raw matrix: 32740 x 48164
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Data is of class matrix. Coercing to dgCMatrix.
  Tissue distribution:

Normal Tumour 
 21865  26299 
  Cells after QC: 48147
Warning: The default method for RunUMAP has changed from calling Python UMAP via reticulate to the R-native UWOT using the cosine metric
To use Python UMAP via reticulate, set umap.method to 'umap-learn' and metric to 'correlation'
This message will be shown once per session
  Reference clusters: 26
Error: No cell overlap between new meta data and Seurat object
> sObj_ref <- readRDS("./GEO_data/Ji2020_reference_seurat.rds")
message("Clusters: ", length(unique(sObj_ref$seurat_clusters)))
message("Cells: ", ncol(sObj_ref))

# Ver qué columnas tiene
head(colnames(sObj_ref@meta.data))
Error in gzfile(file, "rb") : cannot open the connection
In addition: Warning message:
In gzfile(file, "rb") :
  cannot open compressed file './GEO_data/Ji2020_reference_seurat.rds', probable reason 'No such file or directory'
> exists("sObj_ref")
ncol(sObj_ref)
colnames(sObj_ref@meta.data)
[1] TRUE
[1] 48147
 [1] "orig.ident"             "nCount_RNA"             "nFeature_RNA"          
 [4] "tissue"                 "patient_ji"             "percentMT"             
 [7] "RNA_snn_res.0.5"        "seurat_clusters"        "Score_TSK1"            
[10] "Score_Cycling_TK1"      "Score_Differentiating1" "Score_Basal_TK1"       
[13] "Score_Fibroblasts1"     "Score_Immune1"          "Score_Endothelial1"    
[16] "Score_Melanocytes1"    
> # Los scores ya existen con prefijo "Score_" — usar directamente
score_cols_avail <- c("Score_TSK1","Score_Cycling_TK1","Score_Differentiating1",
                       "Score_Basal_TK1","Score_Fibroblasts1","Score_Immune1",
                       "Score_Endothelial1","Score_Melanocytes1")

scored_types <- c("TSK","Cycling_TK","Differentiating","Basal_TK",
                   "Fibroblasts","Immune","Endothelial","Melanocytes")

# Asignar tipo celular por cluster según score más alto
cluster_scores <- sObj_ref@meta.data %>%
  dplyr::select(seurat_clusters, all_of(score_cols_avail)) %>%
  group_by(seurat_clusters) %>%
  summarise(across(everything(), mean), .groups = "drop")

cluster_scores$best_celltype <- apply(
  cluster_scores[, score_cols_avail, drop = FALSE], 1,
  function(x) scored_types[which.max(x)]
)

cluster_map <- setNames(
  cluster_scores$best_celltype,
  as.character(cluster_scores$seurat_clusters)
)
sObj_ref$celltype_ji <- cluster_map[as.character(sObj_ref$seurat_clusters)]

message("Cell type distribution:")
print(table(sObj_ref$celltype_ji))

# Guardar referencia completa
saveRDS(sObj_ref, "./GEO_data/Ji2020_reference_seurat.rds")
message("Guardado: ./GEO_data/Ji2020_reference_seurat.rds")
Error: No cell overlap between new meta data and Seurat object

> message("Primeros valores de seurat_clusters:")
print(head(sObj_ref$seurat_clusters))
print(class(sObj_ref$seurat_clusters))

message("Nombres del cluster_map:")
print(head(names(cluster_map)))
print(head(cluster_map))

# Ver si hay overlap
print(table(as.character(sObj_ref$seurat_clusters) %in% names(cluster_map)))
Primeros valores de seurat_clusters:
P1_Tumor_AAACCTGAGTCAAGCG P1_Tumor_AAACCTGCAAATTGCC P1_Tumor_AAACCTGGTAGGAGTC 
                        3                         6                         6 
P1_Tumor_AAACGGGAGATGTAAC P1_Tumor_AAACGGGAGCTGCAAG P1_Tumor_AAAGATGAGAAGGTTT 
                        6                         9                         6 
26 Levels: 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 ... 25
[1] "factor"
Nombres del cluster_map:
[1] "0" "1" "2" "3" "4" "5"
                0                 1                 2                 3 
"Differentiating"          "Immune"        "Basal_TK"        "Basal_TK" 
                4                 5 
         "Immune"          "Immune" 

 TRUE 
48147 

> # Asignación directa a meta.data — evita la validación de Seurat
sObj_ref@meta.data$celltype_ji <- cluster_map[
  as.character(sObj_ref@meta.data$seurat_clusters)
]

message("Cell type distribution:")
print(table(sObj_ref@meta.data$celltype_ji))

saveRDS(sObj_ref, "./GEO_data/Ji2020_reference_seurat.rds")
message("Guardado: ./GEO_data/Ji2020_reference_seurat.rds")
Cell type distribution:

       Basal_TK      Cycling_TK Differentiating     Endothelial     Fibroblasts 
          20878             918            8610             452             963 
         Immune     Melanocytes 
          15434             892 


Guardado: ./GEO_data/Ji2020_reference_seurat.rds

# Continuar con el mapping
DefaultAssay(sObj_ref)   <- "RNA"
DefaultAssay(sObj_query) <- "RNA"

sObj_query <- NormalizeData(sObj_query, verbose = FALSE)

message("Finding transfer anchors...")
anchors <- FindTransferAnchors(
  reference           = sObj_ref,
  query               = sObj_query,
  dims                = 1:30,
  reference.reduction = "pca",
  verbose             = FALSE
)
message("Anchors found: ", nrow(anchors@anchors))

message("Mapping query onto reference UMAP...")
sObj_query <- MapQuery(
  anchorset           = anchors,
  query               = sObj_query,
  reference           = sObj_ref,
  refdata             = list(
    celltype_ji = "celltype_ji",
    cluster_ji  = "seurat_clusters"
  ),
  reference.reduction = "pca",
  reduction.model     = "umap",
  verbose             = FALSE
)

message("Mapping complete.")
message("Predicted cell type distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))

message("Mapping complete.")
message("Predicted cell type distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))
Finding transfer anchors...
Anchors found: 507
Mapping query onto reference UMAP...
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Computing nearest neighbors
Running UMAP projection
16:27:12 Read 2944 rows
16:27:12 Processing block 1 of 1
16:27:12 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
16:27:12 Initializing by weighted average of neighbor coordinates using 1 thread
16:27:12 Commencing optimization for 67 epochs, with 88320 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
16:27:13 Finished
Mapping complete.
Predicted cell type distribution:
                 
                  fast slow
  Basal_TK        1440 1394
  Differentiating   27   56
  Endothelial        0    3
  Fibroblasts        9   15


# Paleta para los tipos celulares presentes
ct_present <- unique(sObj_query$predicted.celltype_ji)
pal_ct <- c("Basal_TK"        = "#E41A1C",
             "Differentiating"  = "#FF7F00",
             "Fibroblasts"      = "#4DAF4A",
             "Endothelial"      = "#377EB8",
             "Immune"           = "#984EA3",
             "TSK"              = "#A65628",
             "Cycling_TK"       = "#F781BF",
             "Melanocytes"      = "#999999")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9))

# Plot 1: Reference UMAP coloured by cell type
p_ref <- DimPlot(sObj_ref, group.by = "celltype_ji",
                  cols = pal_ct, pt.size = 0.3, reduction = "umap") +
  labs(title    = "Ji et al. 2020 — Reference UMAP",
       subtitle = paste0("n=", ncol(sObj_ref), " cells")) +
  umap_theme

# Plot 2: Query projected, coloured by treatment
p_query_treat <- DimPlot(sObj_query, group.by = "treatment",
                          cols = c("fast"="#E41A1C","slow"="#377EB8"),
                          pt.size = 0.6, reduction = "ref.umap") +
  labs(title    = "FMC/SMC projected onto Ji 2020 UMAP",
       subtitle = "Red = FMC | Blue = SMC") +
  umap_theme

# Plot 3: Query coloured by predicted cell type
p_query_ct <- DimPlot(sObj_query, group.by = "predicted.celltype_ji",
                       cols = pal_ct, pt.size = 0.6, reduction = "ref.umap") +
  labs(title    = "Predicted cell type (Ji 2020 labels)",
       subtitle = "Label transfer from reference") +
  umap_theme

# Plot 4: Split by treatment
p_split <- DimPlot(sObj_query, group.by = "predicted.celltype_ji",
                    split.by = "treatment", cols = pal_ct,
                    pt.size = 0.5, reduction = "ref.umap") +
  labs(title = "Cell type by treatment") + umap_theme

# Plot 5: Prediction score
p_score <- FeaturePlot(sObj_query, features = "predicted.celltype_ji.score",
                        reduction = "ref.umap", pt.size = 0.5, order = TRUE) +
  scale_color_gradientn(colours = c("grey90","#FCAE91","#B22222"),
                        name = "Prediction\nscore") +
  labs(title = "Label transfer confidence") + umap_theme

# Panel combinado
panel <- (p_ref | p_query_ct) / (p_query_treat | p_score)

save_plot(panel, "RefMap_Ji2020_panel", width = 16, height = 14)
save_plot(p_ref,          "RefMap_Ji2020_reference",     width = 8, height = 7)
save_plot(p_query_treat,  "RefMap_Ji2020_byTreatment",   width = 8, height = 7)
save_plot(p_query_ct,     "RefMap_Ji2020_predictedLabel",width = 8, height = 7)
save_plot(p_split,        "RefMap_Ji2020_split",         width = 12, height = 6)

# Composition barplot
comp_df <- as.data.frame(
  table(sObj_query$predicted.celltype_ji, sObj_query$treatment)
) %>%
  dplyr::rename(CellType = Var1, Treatment = Var2, N = Freq) %>%
  group_by(Treatment) %>%
  mutate(pct = round(100 * N / sum(N), 1)) %>%
  ungroup()

p_comp <- ggplot(comp_df, aes(x = Treatment, y = pct, fill = CellType)) +
  geom_col(width = 0.6, color = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(pct > 1, paste0(pct, "%"), "")),
            position = position_stack(vjust = 0.5),
            size = 3.5, color = "white", fontface = "bold") +
  scale_fill_manual(values = pal_ct, name = "Ji 2020\ncell type") +
  scale_x_discrete(labels = c("fast"="FMCs\n(fast)", "slow"="SMCs\n(slow)")) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 102)) +
  labs(title    = "Ji 2020 cell type composition — FMC vs SMC",
       subtitle = "Label transfer | MapQuery (Seurat v5)",
       x = NULL, y = "Cells (%)") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9),
        axis.text.x   = element_text(size = 11, face = "bold",
                                      color = c("#E41A1C","#377EB8")))

save_plot(p_comp, "RefMap_Ji2020_composition_barplot", width = 6, height = 6)

# Guardar objeto y tabla
saveRDS(sObj_query, "CSCC_6pat_MT10_Ji2020mapped_v5.rds")
write.csv(comp_df, "RefMap_Ji2020_celltype_byTreatment.csv", row.names = FALSE)

# Fisher test: Differentiating FMC vs SMC
diff_mat <- matrix(
  c(sum(sObj_query$predicted.celltype_ji == "Differentiating" & sObj_query$treatment == "fast"),
    sum(sObj_query$predicted.celltype_ji != "Differentiating" & sObj_query$treatment == "fast"),
    sum(sObj_query$predicted.celltype_ji == "Differentiating" & sObj_query$treatment == "slow"),
    sum(sObj_query$predicted.celltype_ji != "Differentiating" & sObj_query$treatment == "slow")),
  nrow = 2
)
fish <- fisher.test(diff_mat)
message("Fisher test Differentiating FMC vs SMC:")
message("  p = ", round(fish$p.value, 4), " | OR = ", round(fish$estimate, 3))

message("Done.")


Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: RefMap_Ji2020_panel  [.svg | .pdf | .tiff]
Warning messages:
1: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
2: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
3: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
4: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
5: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
6: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
7: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
8: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
9: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
  Saved: RefMap_Ji2020_reference  [.svg | .pdf | .tiff]
Warning messages:
1: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
2: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
3: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
4: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
5: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
6: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
7: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <e2>
8: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <80>
9: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji et al. 2020 — Reference UMAP' in 'mbcsToSbcs': dot substituted for <94>
  Saved: RefMap_Ji2020_byTreatment  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_predictedLabel  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_split  [.svg | .pdf | .tiff]
+ 
  Saved: RefMap_Ji2020_composition_barplot  [.svg | .pdf | .tiff]
Warning messages:
1: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <e2>
2: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <80>
3: In grid.Call(C_textBounds, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <94>
4: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <e2>
5: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <80>
6: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <94>
7: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <e2>
8: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <80>
9: In grid.Call.graphics(C_text, as.graphicsAnnot(x$label), x$x, x$y,  :
  conversion failure on 'Ji 2020 cell type composition — FMC vs SMC' in 'mbcsToSbcs': dot substituted for <94>


# Subset reference a solo keratinocytes (elimina immune, fibroblasts, etc.)
sObj_ref_KC <- subset(sObj_ref,
  subset = celltype_ji %in% c("Basal_TK","Cycling_TK",
                               "Differentiating","Melanocytes")
)
message("Reference KC cells: ", ncol(sObj_ref_KC))

# Recomputar UMAP solo con keratinocytes (con return.model = TRUE)
DefaultAssay(sObj_ref_KC) <- "RNA"
sObj_ref_KC <- NormalizeData(sObj_ref_KC, verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 3000, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50, verbose = FALSE) %>%
  RunUMAP(dims = 1:30, verbose = FALSE, return.model = TRUE)

# Usar rpca en lugar de cca — más robusto para plataformas distintas
anchors_KC <- FindTransferAnchors(
  reference           = sObj_ref_KC,
  query               = sObj_query,
  dims                = 1:30,
  reference.reduction = "pca",
  reduction           = "rpca",
  verbose             = FALSE
)
message("Anchors (rpca, KC only): ", nrow(anchors_KC@anchors))

message("Anchors (rpca, KC only): ", nrow(anchors_KC@anchors))
Reference KC cells: 31298
Warning: Different features in new layer data than already exists for scale.data
Anchors (rpca, KC only): 1001

# MapQuery con el reference KC-only
sObj_query <- MapQuery(
  anchorset           = anchors_KC,
  query               = sObj_query,
  reference           = sObj_ref_KC,
  refdata             = list(celltype_ji = "celltype_ji"),
  reference.reduction = "pca",
  reduction.model     = "umap",
  verbose             = FALSE
)

message("Predicted cell type distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))
message("\nPrediction score summary:")
print(summary(sObj_query$predicted.celltype_ji.score))


message("Anchors (rpca, KC only): ", nrow(anchors_KC@anchors))
Reference KC cells: 31298
Warning: Different features in new layer data than already exists for scale.data
Anchors (rpca, KC only): 1001
> # MapQuery con el reference KC-only
sObj_query <- MapQuery(
  anchorset           = anchors_KC,
  query               = sObj_query,
  reference           = sObj_ref_KC,
  refdata             = list(celltype_ji = "celltype_ji"),
  reference.reduction = "pca",
  reduction.model     = "umap",
  verbose             = FALSE
)

message("Predicted cell type distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))
message("\nPrediction score summary:")
print(summary(sObj_query$predicted.celltype_ji.score))
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Computing nearest neighbors
Running UMAP projection
16:53:51 Read 2944 rows
16:53:51 Processing block 1 of 1
16:53:51 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
16:53:51 Initializing by weighted average of neighbor coordinates using 1 thread
16:53:51 Commencing optimization for 67 epochs, with 88320 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
16:53:51 Finished
Warning message:
Different cells and/or features from existing assay prediction.score.celltype_ji 
Predicted cell type distribution:
                 
                  fast slow
  Basal_TK        1435 1387
  Differentiating   32   66
  Melanocytes        9   15

Prediction score summary:
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
 0.4960  0.8517  0.9539  0.9029  0.9937  1.0000 
> # Paleta actualizada con categorías presentes
pal_ct <- c("Basal_TK"        = "#E41A1C",
             "Differentiating"  = "#FF7F00",
             "Melanocytes"      = "#984EA3")

umap_theme <- theme_classic(base_size = 11) +
  theme(aspect.ratio = 1,
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9))

# 1. Reference UMAP KC-only
p_ref_KC <- DimPlot(sObj_ref_KC, group.by = "celltype_ji",
                     cols = c("Basal_TK" = "#E41A1C",
                               "Cycling_TK" = "#F781BF",
                               "Differentiating" = "#FF7F00",
                               "Melanocytes" = "#984EA3"),
                     pt.size = 0.3, reduction = "umap") +
  labs(title    = "Ji et al. 2020 - Keratinocyte reference UMAP",
       subtitle = paste0("n=", ncol(sObj_ref_KC),
                         " cells | rpca alignment")) +
  umap_theme

# 2. Query projected - by treatment
p_query_treat <- DimPlot(sObj_query, group.by = "treatment",
                          cols = c("fast" = "#E41A1C", "slow" = "#377EB8"),
                          pt.size = 0.7, reduction = "ref.umap") +
  labs(title    = "FMC/SMC projected onto Ji 2020 KC UMAP",
       subtitle = "Red = FMC (fast) | Blue = SMC (slow)") +
  umap_theme

# 3. Query projected - by predicted cell type
p_query_ct <- DimPlot(sObj_query, group.by = "predicted.celltype_ji",
                       cols = pal_ct, pt.size = 0.7, reduction = "ref.umap") +
  labs(title    = "Predicted cell type (Ji 2020 labels)",
       subtitle = "rpca | KC-only reference") +
  umap_theme

# 4. Prediction score
p_score <- FeaturePlot(sObj_query, features = "predicted.celltype_ji.score",
                        reduction = "ref.umap", pt.size = 0.6, order = TRUE) +
  scale_color_gradientn(colours = c("grey90","#FCAE91","#B22222"),
                        name = "Prediction\nscore") +
  labs(title = "Label transfer confidence",
message("Done.")f, "RefMap_Ji2020_KC_celltype_byTreatment.csv", row.names = FALSE))
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: RefMap_Ji2020_KC_rpca_panel  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_KC_reference  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_KC_byTreatment  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_KC_predictedLabel  [.svg | .pdf | .tiff]
  Saved: RefMap_Ji2020_KC_split  [.svg | .pdf | .tiff]


###########################################################################
library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggnewscale)
library(svglite)

# Paths
OUT_DIR <- "/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/cSCC_RGR/Analysis/CSCCsamples"

save_plot <- function(plot, name, out_dir = OUT_DIR, width = 10, height = 8, dpi = 300) {
  tmp <- file.path(tempdir(), name); final <- file.path(out_dir, name)
  svglite(paste0(tmp,".svg"), width=width, height=height); print(plot); dev.off()
  file.copy(paste0(tmp,".svg"), paste0(final,".svg"), overwrite=TRUE)
  pdf(paste0(tmp,".pdf"), width=width, height=height); print(plot); dev.off()
  file.copy(paste0(tmp,".pdf"), paste0(final,".pdf"), overwrite=TRUE)
  tiff(paste0(tmp,".tiff"), width=width, height=height, units="in", res=dpi, compression="lzw"); print(plot); dev.off()
  file.copy(paste0(tmp,".tiff"), paste0(final,".tiff"), overwrite=TRUE)
  message("Saved: ", name)
}

# Cargar objetos guardados
setwd(OUT_DIR)
message("Loading reference KC...")
sObj_ref_KC <- readRDS("./GEO_data/Ji2020_KC_reference_seurat.rds")
message("Loading query...")
sObj_query  <- readRDS("CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds")

message("Reference: ", ncol(sObj_ref_KC), " cells")
message("Query    : ", ncol(sObj_query), " cells")
message("Reductions in query: ", paste(names(sObj_query@reductions), collapse=", "))
Loading required package: SeuratObject
Loading required package: sp

Attaching package: ‘SeuratObject’

The following objects are masked from ‘package:base’:

    intersect, t


Attaching package: ‘dplyr’

The following objects are masked from ‘package:stats’:

    filter, lag

The following objects are masked from ‘package:base’:

    intersect, setdiff, setequal, union

Loading reference KC...
Error in gzfile(file, "rb") : cannot open the connection
In addition: Warning message:
In gzfile(file, "rb") :
  cannot open compressed file './GEO_data/Ji2020_KC_reference_seurat.rds', probable reason 'No such file or directory'


> # Ver qué RDS tienes disponibles
list.files(OUT_DIR, pattern = "\\.rds$", ignore.case = TRUE)
list.files(file.path(OUT_DIR, "GEO_data"), pattern = "\\.rds$", ignore.case = TRUE)

[1] "CSCC_6pat_BeforeQC.rds"                    
[2] "CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds"
[3] "CSCC_6pat_MT10_AfterQCandCC_v5.rds"        
[4] "CSCC_6pat_MT10_DEG_v5.rds"                 
[5] "CSCC_6pat_MT10_DvP_limmaLR_v5.rds"         
[6] "CSCC_6pat_MT10_DvP_limmaWilcoxon_v5.rds"   
[7] "CSCC_6pat_MT10_DvP_v5.rds"                 
[8] "CSCC_6pat_MT10_scMalignantFinder_v5.rds"   
[1] "Ji2020_reference_seurat.rds"
> # Cargar reference completo
message("Loading full reference...")
sObj_ref <- readRDS("./GEO_data/Ji2020_reference_seurat.rds")
message("Full reference: ", ncol(sObj_ref))

# Cargar query
message("Loading query...")
sObj_query <- readRDS("CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds")
message("Query: ", ncol(sObj_query))

# Subset KC — ya tenemos celltype_ji en metadata
message("KC annotation distribution:")
print(table(sObj_ref@meta.data$celltype_ji))

sObj_ref_KC <- subset(sObj_ref,
  subset = celltype_ji %in% c("Basal_TK","Cycling_TK",
                               "Differentiating","Melanocytes"))
message("KC reference: ", ncol(sObj_ref_KC), " cells")

# Recomputar UMAP KC con return.model = TRUE
message("Recomputing KC UMAP...")
DefaultAssay(sObj_ref_KC) <- "RNA"
sObj_ref_KC <- NormalizeData(sObj_ref_KC, verbose = FALSE) %>%
  FindVariableFeatures(nfeatures = 3000, verbose = FALSE) %>%
  ScaleData(verbose = FALSE) %>%
  RunPCA(npcs = 50, verbose = FALSE) %>%
  RunUMAP(dims = 1:30, verbose = FALSE, return.model = TRUE)

# Mapping con rpca
message("Finding anchors...")
sObj_query <- NormalizeData(sObj_query, verbose = FALSE)
anchors_KC <- FindTransferAnchors(
  reference = sObj_ref_KC, query = sObj_query,
  dims = 1:30, reference.reduction = "pca",
  reduction = "rpca", verbose = FALSE
)
message("Anchors: ", nrow(anchors_KC@anchors))

message("MapQuery...")
sObj_query <- MapQuery(
  anchorset = anchors_KC, query = sObj_query,
  reference = sObj_ref_KC,
  refdata   = list(celltype_ji = "celltype_ji"),
message("Both RDS saved.")_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds")))
Loading full reference...
Full reference: 48147
Loading query...
Query: 2944
KC annotation distribution:

       Basal_TK      Cycling_TK Differentiating     Endothelial     Fibroblasts 
          20878             918            8610             452             963 
         Immune     Melanocytes 
          15434             892 
KC reference: 31298 cells
Recomputing KC UMAP...
Warning: Different features in new layer data than already exists for scale.data
Warning: The default method for RunUMAP has changed from calling Python UMAP via reticulate to the R-native UWOT using the cosine metric
To use Python UMAP via reticulate, set umap.method to 'umap-learn' and metric to 'correlation'
This message will be shown once per session
Finding anchors...
Error: An SCT assay (SCT) was provided for query.assay but normalization.method was set as LogNormalize

# Forzar RNA como assay en el query antes del mapping
DefaultAssay(sObj_query) <- "RNA"

anchors_KC <- FindTransferAnchors(
  reference           = sObj_ref_KC,
  query               = sObj_query,
  dims                = 1:30,
  reference.reduction = "pca",
  reduction           = "rpca",
  normalization.method = "LogNormalize",
  verbose             = FALSE
)
message("Anchors: ", nrow(anchors_KC@anchors))

sObj_query <- MapQuery(
  anchorset           = anchors_KC,
  query               = sObj_query,
  reference           = sObj_ref_KC,
  refdata             = list(celltype_ji = "celltype_ji"),
  reference.reduction = "pca",
  reduction.model     = "umap",
  verbose             = FALSE
)

message("Done. Predicted distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))

saveRDS(sObj_ref_KC, "./GEO_data/Ji2020_KC_reference_seurat.rds")
saveRDS(sObj_query,  "CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds")
message("Both RDS saved.")


message("Done. Predicted distribution:")
print(table(sObj_query$predicted.celltype_ji, sObj_query$treatment))

saveRDS(sObj_ref_KC, "./GEO_data/Ji2020_KC_reference_seurat.rds")
saveRDS(sObj_query,  "CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds")
message("Both RDS saved.")
Anchors: 1001
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Computing nearest neighbors
Running UMAP projection
17:17:19 Read 2944 rows
17:17:19 Processing block 1 of 1
17:17:19 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
17:17:19 Initializing by weighted average of neighbor coordinates using 1 thread
17:17:19 Commencing optimization for 67 epochs, with 88320 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
17:17:19 Finished
Done. Predicted distribution:
                 
                  fast slow
  Basal_TK        1435 1387
  Differentiating   32   66
  Melanocytes        9   15

Both RDS saved.
######################################################################
library(ggnewscale)

# Extraer coordenadas
ref_coords <- as.data.frame(Embeddings(sObj_ref_KC, "umap")) %>%
  rownames_to_column("cell") %>%
  mutate(celltype = sObj_ref_KC$celltype_ji)

query_coords <- as.data.frame(Embeddings(sObj_query, "ref.umap")) %>%
  rownames_to_column("cell") %>%
  mutate(treatment = sObj_query$treatment,
         predicted  = sObj_query$predicted.celltype_ji)

# Paletas
pal_ref   <- c("Basal_TK"        = "#FCBBA1",
                "Cycling_TK"      = "#FCC5E8",
                "Differentiating"  = "#FDD0A2",
                "Melanocytes"     = "#D9B3E0")
pal_query <- c("fast" = "#E41A1C", "slow" = "#377EB8")

# Plot combinado: fast + slow juntos
p_overlay <- ggplot() +
  geom_point(data = ref_coords,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.3, alpha = 0.15) +
  scale_color_manual(values = pal_ref,
                     name   = "Ji 2020 KC\n(reference)",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 0.7))) +
  new_scale_color() +
  geom_point(data = query_coords,
             aes(x = refUMAP_1, y = refUMAP_2, color = treatment),
             size = 1.2, alpha = 0.85) +
  scale_color_manual(values = pal_query,
                     labels = c("fast" = "FMC (fast)",
                                "slow" = "SMC (slow)"),
                     name   = "Our cells",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 1))) +
  labs(title    = "FMC and SMC projected onto Ji et al. 2020 KC UMAP",
       subtitle = paste0("Reference n=", nrow(ref_coords),
                         " (transparent) | Query n=", nrow(query_coords),
                         " (solid) | rpca")) +
  theme_classic(base_size = 12) +
  theme(aspect.ratio  = 1,
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9))

# Plot split: FMC y SMC en paneles separados (como imagen 2)
p_overlay_split <- ggplot() +
  geom_point(data = ref_coords,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.25, alpha = 0.12) +
  scale_color_manual(values = pal_ref,
                     name   = "Ji 2020 KC\n(reference)",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 0.7))) +
  new_scale_color() +
  geom_point(data = query_coords,
             aes(x = refUMAP_1, y = refUMAP_2, color = treatment),
             size = 1.5, alpha = 0.9) +
  scale_color_manual(values = pal_query,
                     labels = c("fast" = "FMC", "slow" = "SMC"),
                     name   = "Our cells",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 1))) +
  facet_wrap(~ treatment,
             labeller = labeller(treatment = c(
               "fast" = paste0("FMC (fast)  n=",
                                sum(query_coords$treatment == "fast")),
               "slow" = paste0("SMC (slow)  n=",
                                sum(query_coords$treatment == "slow"))
             ))) +
  labs(title    = "FMC and SMC projected onto Ji et al. 2020 KC UMAP",
       subtitle = "Reference (transparent background) | rpca alignment") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio     = 1,
        plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle    = element_text(hjust = 0.5, color = "grey50", size = 9),
        strip.text       = element_text(face = "bold", size = 12),
        strip.background = element_blank())

save_plot(p_overlay,       "RefMap_Ji2020_KC_overlay",       width = 8,  height = 7)
save_plot(p_overlay_split, "RefMap_Ji2020_KC_overlay_split", width = 13, height = 6)
message("Done.")



# Plot split con puntos rodeados de borde negro
p_overlay_split <- ggplot() +
  # Fondo: reference semitransparente
  geom_point(data = ref_coords,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.25, alpha = 0.12) +
  scale_color_manual(values = pal_ref,
                     name   = "Ji 2020 KC\n(reference)",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 0.7))) +
  new_scale_color() +
  # Query: shape 21 = círculo con borde — fill = treatment, color = borde negro
  geom_point(data = query_coords,
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape  = 21,
             size   = 2.0,
             color  = "black",
             stroke = 0.4,
             alpha  = 0.9) +
  scale_fill_manual(values = pal_query,
                    labels = c("fast" = "FMC (fast)",
                               "slow" = "SMC (slow)"),
                    name   = "Our cells",
                    guide  = guide_legend(
                      override.aes = list(size = 4, alpha = 1,
                                          shape = 21, stroke = 0.5))) +
  facet_wrap(~ treatment,
             labeller = labeller(treatment = c(
               "fast" = paste0("FMC (fast)  n=",
                                sum(query_coords$treatment == "fast")),
               "slow" = paste0("SMC (slow)  n=",
                                sum(query_coords$treatment == "slow"))
             ))) +
  labs(title    = "FMC and SMC projected onto Ji et al. 2020 KC UMAP",
       subtitle = "Reference (transparent background) | rpca alignment") +
  theme_classic(base_size = 11) +
  theme(aspect.ratio     = 1,
        plot.title       = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle    = element_text(hjust = 0.5, color = "grey50", size = 9),
        strip.text       = element_text(face = "bold", size = 12),
        strip.background = element_blank())

# Version combinada (FMC + SMC juntas, sin facet)
p_overlay_combined <- ggplot() +
  geom_point(data = ref_coords,
             aes(x = umap_1, y = umap_2, color = celltype),
             size = 0.3, alpha = 0.15) +
  scale_color_manual(values = pal_ref,
                     name   = "Ji 2020 KC\n(reference)",
                     guide  = guide_legend(
                       override.aes = list(size = 4, alpha = 0.7))) +
  new_scale_color() +
  geom_point(data = query_coords %>% arrange(treatment),
             aes(x = refUMAP_1, y = refUMAP_2, fill = treatment),
             shape  = 21,
             size   = 2.0,
             color  = "black",
             stroke = 0.4,
             alpha  = 0.9) +
  scale_fill_manual(values = pal_query,
                    labels = c("fast" = "FMC (fast)",
                               "slow" = "SMC (slow)"),
                    name   = "Our cells",
                    guide  = guide_legend(
                      override.aes = list(size = 4, alpha = 1,
                                          shape = 21, stroke = 0.5))) +
  labs(title    = "FMC and SMC projected onto Ji et al. 2020 KC UMAP",
       subtitle = paste0("Reference n=", nrow(ref_coords),
                         " | Query n=", nrow(query_coords),
                         " | rpca alignment")) +
  theme_classic(base_size = 12) +
  theme(aspect.ratio  = 1,
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle = element_text(hjust = 0.5, color = "grey50", size = 9))

save_plot(p_overlay_combined, "RefMap_Ji2020_KC_overlay_combined",
          width = 8, height = 7)
save_plot(p_overlay_split,    "RefMap_Ji2020_KC_overlay_split",
          width = 13, height = 6)
message("Done.")

message("Done.")= 13, height = 6)fMap_Ji2020_KC_overlay_split",d",, size = 9))
Saved: RefMap_Ji2020_KC_overlay_combined
Saved: RefMap_Ji2020_KC_overlay_split
Done.

###########################################################################################

  source("13_CSCC_Bailey2023_DvP_comparison.R")

[TIMER] Script started: 2026-10-07 11:04:05
Loading required package: grid
========================================
ComplexHeatmap version 2.18.0
Bioconductor page: http://bioconductor.org/packages/ComplexHeatmap/
Github page: https://github.com/jokergoo/ComplexHeatmap
Documentation: http://jokergoo.github.io/ComplexHeatmap-reference

If you use it in published research, please cite either one:
- Gu, Z. Complex Heatmap Visualization. iMeta 2022.
- Gu, Z. Complex heatmaps reveal patterns and correlations in multidimensional 
    genomic data. Bioinformatics 2016.


The new InteractiveComplexHeatmap package can directly export static 
complex heatmaps into an interactive Shiny app with zero effort. Have a try!

This message can be suppressed by:
  suppressPackageStartupMessages(library(ComplexHeatmap))
========================================

========================================
circlize version 0.4.18
CRAN page: https://cran.r-project.org/package=circlize
Github page: https://github.com/jokergoo/circlize
Documentation: https://jokergoo.github.io/circlize_book/book/

If you use it in published research, please cite:
Gu, Z. circlize implements and enhances circular visualization
  in R. Bioinformatics 2014.

This message can be suppressed by:
  suppressPackageStartupMessages(library(circlize))
========================================


=== Loading our DEG results ===
  Consensus_4methods      : n = 44
  Consensus_LimmaLR       : n = 141
  Consensus_LimmaWilcoxon : n = 1338

=== Downloading Bailey 2023 supplementary data ===
  Downloading Supplementary Data File 2 (DEGs)...
trying URL 'https://pmc.ncbi.nlm.nih.gov/articles/instance/10457401/bin/41467_2023_40822_MOESM5_ESM.xlsx'
Content type 'text/html; charset=utf-8' length 5581 bytes
==================================================
  Downloading Supplementary Data File 5 (DvP signatures)...
trying URL 'https://pmc.ncbi.nlm.nih.gov/articles/instance/10457401/bin/41467_2023_40822_MOESM8_ESM.xlsx'
Content type 'text/html; charset=utf-8' length 5581 bytes
==================================================

=== Loading Bailey 2023 DEG data ===
Error: Evaluation error: zip file './Bailey2023_data/Bailey2023_SupplDataFile2_DEGs.xlsx' cannot be opened.
> # Verificar qué hay en el directorio
list.files("./Bailey2023_data/")

# Ver tamaño del archivo
file.info("./Bailey2023_data/Bailey2023_SupplDataFile2_DEGs.xlsx")$size
[1] "Bailey2023_SupplDataFile2_DEGs.xlsx" "Bailey2023_SupplDataFile5_DvP.xlsx" 


# Borrar archivos corruptos
unlink("./Bailey2023_data/", recursive = TRUE)
dir.create("./Bailey2023_data/")

# Correr el script — detectará que los xlsx no existen y usará
# los gene lists hardcodeados del paper
source("13_CSCC_Bailey2023_DvP_comparison.R")
> source("13_CSCC_Bailey2023_DvP_comparison.R")

[TIMER] Script started: 2026-10-07 11:12:21

=== Loading our DEG results ===
  Consensus_4methods      : n = 44
  Consensus_LimmaLR       : n = 141
  Consensus_LimmaWilcoxon : n = 1338

=== Downloading Bailey 2023 supplementary data ===
  Removing corrupt DEG file (5581 bytes)
  Removing corrupt DvP file (5581 bytes)
  Downloading Supplementary Data File 2 (DEGs)...
trying URL 'https://pmc.ncbi.nlm.nih.gov/articles/instance/10457401/bin/41467_2023_40822_MOESM5_ESM.xlsx'
Content type 'text/html; charset=utf-8' length 5581 bytes
==================================================
  Downloading Supplementary Data File 5 (DvP signatures)...
trying URL 'https://pmc.ncbi.nlm.nih.gov/articles/instance/10457401/bin/41467_2023_40822_MOESM8_ESM.xlsx'
Content type 'text/html; charset=utf-8' length 5581 bytes
==================================================

=== Loading Bailey 2023 DEG data ===
  [WARNING] DEG file not found or too small (likely HTML error) —
           using hardcoded gene lists from Bailey 2023 paper

=== Loading Bailey 2023 DvP signature genes ===
  [WARNING] DvP file not found or too small (likely HTML error) —
           using hardcoded DvP gene sets from Bailey 2023 paper
  DvP signature genes loaded (hardcoded from Bailey 2023):
    Late differentiation : 68
    Early differentiation: 30
    Progenitor          : 88

=== PART A: DEG overlap with Bailey 2023 ===
  Using published Bailey DEGs (hardcoded from paper)
  Bailey DEGs (hardcoded): Up SCC=90 | Up Normal=55

  DEG overlap results:
                Consensus N_FMC N_SMC FMC_concordant_prog SMC_concordant_diff
1      Consensus_4methods    26    18                   2                   0
2       Consensus_LimmaLR    82    59                   5                   1
3 Consensus_LimmaWilcoxon  1219   119                  45                   3
  FMC_discordant SMC_discordant
1              0              0
2              0              1
3              0              3
  Saved: Bailey_DEG_overlap_results.csv

=== PART B: GSEA with Bailey DvP gene sets ===
  Gene sets available for GSEA:
    Bailey_Progenitor: n = 88
    Bailey_Late_Diff: n = 59
    Bailey_Early_Diff: n = 26
    Bailey_Diff_All: n = 82
    Bailey_SCC_up: n = 90
    Bailey_Normal_up: n = 52

  GSEA results (DvP gene sets vs FMC/SMC ranking):
             pathway       NES         pval         padj  size
              <char>     <num>        <num>        <num> <int>
1:  Bailey_Late_Diff -2.732766 8.283781e-11 1.242567e-10    59
2:  Bailey_Normal_up -2.715070 1.231188e-09 1.477426e-09    52
3:   Bailey_Diff_All -2.714090 4.412930e-12 8.825860e-12    82
4: Bailey_Early_Diff -1.936388 9.101758e-04 9.101758e-04    26
5:     Bailey_SCC_up  2.619703 4.272329e-24 1.281699e-23    90
6: Bailey_Progenitor  2.790248 8.868785e-31 5.321271e-30    88
  Saved: Bailey_GSEA_DvP_genesets.csv

=== GSEA plots ===
  Saved: Bailey_GSEA_DvP_NES_barplot  [.svg | .pdf | .tiff]

=== PART C: Gene set overlap UpSet plot ===
  Saved: Bailey_UpSet_consensus_vs_DvP  [.svg | .pdf | .tiff]

=== Concordance barplot ===
  Saved: Bailey_concordance_barplot  [.svg | .pdf | .tiff]

=== Annotated volcano: our DEGs coloured by Bailey DvP class ===
  Saved: Bailey_Volcano_DEGs_annotated  [.svg | .pdf | .tiff]

=== Summary ===

  Overlap summary:
                                      Consensus N_genes Bailey_prog_overlap
Consensus_4methods           Consensus_4methods      44                   2
Consensus_LimmaLR             Consensus_LimmaLR     141                   7
Consensus_LimmaWilcoxon Consensus_LimmaWilcoxon    1338                  55
                        Bailey_diff_overlap Bailey_SCC_up_overlap
Consensus_4methods                        0                     2
Consensus_LimmaLR                         4                     6
Consensus_LimmaWilcoxon                   9                    48
                        Bailey_Normal_up_overlap
Consensus_4methods                             0
Consensus_LimmaLR                              1
Consensus_LimmaWilcoxon                        3

  GSEA results:
             pathway       NES         pval         padj
              <char>     <num>        <num>        <num>
1:  Bailey_Late_Diff -2.732766 8.283781e-11 1.242567e-10
2:  Bailey_Normal_up -2.715070 1.231188e-09 1.477426e-09
3:   Bailey_Diff_All -2.714090 4.412930e-12 8.825860e-12
4: Bailey_Early_Diff -1.936388 9.101758e-04 9.101758e-04
5:     Bailey_SCC_up  2.619703 4.272329e-24 1.281699e-23
6: Bailey_Progenitor  2.790248 8.868785e-31 5.321271e-30

  Files generated:
  Bailey_GSEA_DvP_NES_barplot     [.svg | .pdf | .tiff]
  Bailey_UpSet_consensus_vs_DvP   [.svg | .pdf | .tiff]
  Bailey_concordance_barplot       [.svg | .pdf | .tiff]
  Bailey_Volcano_DEGs_annotated    [.svg | .pdf | .tiff]
  Bailey_DEG_overlap_results.csv
  Bailey_GSEA_DvP_genesets.csv
  Bailey_overlap_summary.csv

[TIMER] Script finished : 2026-10-07 11:12:46
[TIMER] Total runtime   : 0 min 25.5 sec  (25.5 sec total)

=== Session information ===
Warning message:
Using `size` aesthetic for lines was deprecated in ggplot2 3.4.0.
ℹ Please use `linewidth` instead.
ℹ The deprecated feature was likely used in the ComplexUpset package.
  Please report the issue at <https://github.com/krassowski/complex-upset/issues>.
This warning is displayed once per session.
Call `lifecycle::last_lifecycle_warnings()` to see where this warning was generated. 
########################################################################################################


library(harmony)
Loading required package: Rcpp
• This is Harmony2 version 2.0.5
• Read the guide: run vignette("quickstart", package="harmony")
• Get help: Visit the website at <https://korsunskylab.github.io/harmony2/> and report issues on
<https://github.com/immunogenomics/harmony/issues>


#############################################################################
> source("15_CSCC_Melanoma_Atlas_Comparison.R")

[TIMER] Script started: 2026-10-07 18:39:53

=== Loading FMC/SMC query data ===
  Query: 2944 cells | FMC=1476 | SMC=1468
  4m consensus: FMC-up=26 | SMC-up=18

========================================
PART A: Reference Atlas
========================================
Loading cached reference atlas...
  Atlas: 59978 cells

GSE115978_JerbyArnon2018      GSE72056_Tirosh2016              Ji2020_cSCC 
                    7186                     4645                    48147 

              ?          B.cell        Basal_TK             CAF      Cycling_TK 
            307            1333           20878             167             918 
Differentiating           Endo.     Endothelial     Fibroblasts          Immune 
           8610             104             517             963           15434 
     Macrophage             Mal   Malignant_Mel     Melanocytes              NK 
            545            2018            1257             892             144 
          T.CD4           T.CD8          T.cell         Unknown 
            856            1759            2770             506 

========================================
PART B: MapQuery projection
========================================
Running MapQuery (rpca)...
  Common genes ref-query: 15015
Warning: Different features in new layer data than already exists for scale.data
  Finding transfer anchors (rpca)...
Anchors: 645
  Running MapQuery...
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Feature names cannot have underscores ('_'), replacing with dashes ('-')
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Warning: Layer counts isn't present in the assay object; returning NULL
Computing nearest neighbors
Running UMAP projection
18:44:08 Read 2944 rows
18:44:08 Processing block 1 of 1
18:44:08 Commencing smooth kNN distance calibration using 1 thread with target n_neighbors = 30
18:44:08 Initializing by weighted average of neighbor coordinates using 1 thread
18:44:08 Commencing optimization for 67 epochs, with 88320 positive edges
Using method 'umap'
0%   10   20   30   40   50   60   70   80   90   100%
[----|----|----|----|----|----|----|----|----|----|
**************************************************|
18:44:08 Finished
  Done. Predicted labels:
                 
                  fast slow
  Basal_TK        1313 1148
  Cycling_TK         1    0
  Differentiating  120  219
  Endothelial        0   20
  Fibroblasts        9   16
  Immune            31   62
  Macrophage         2    3
  Prediction score: median = 0.668
  Saved: ./CSCC_6pat_MT10_SkinAtlas_mapped_v5.rds
========================================
PART C: Visualisation
========================================
  Saved: Atlas15_reference_byDataset  [.svg | .pdf | .tiff]
  Saved: Atlas15_reference_byCelltype  [.svg | .pdf | .tiff]
  Saved: Atlas15_query_byTreatment  [.svg | .pdf | .tiff]
  Saved: Atlas15_query_split  [.svg | .pdf | .tiff]
  Saved: Atlas15_query_predictedLabel  [.svg | .pdf | .tiff]
  Saved: Atlas15_query_predScore  [.svg | .pdf | .tiff]
  Saved: Atlas15_main_panel  [.svg | .pdf | .tiff]

  Composition FMC vs SMC:
# A tibble: 7 × 5
  predicted_ct    n_fast n_slow pct_fast pct_slow
  <chr>            <int>  <int>    <dbl>    <dbl>
1 Basal_TK          1313   1148     89       78.2
2 Cycling_TK           1      0      0.1      0  
3 Differentiating    120    219      8.1     14.9
4 Endothelial          0     20      0        1.4
5 Fibroblasts          9     16      0.6      1.1
6 Immune              31     62      2.1      4.2
7 Macrophage           2      3      0.1      0.2
  Saved: Atlas15_composition_barplot  [.svg | .pdf | .tiff]

========================================
PART D: Module scores + DEG overlap
========================================
  Scoring MITF_programme: 14 / 15 genes
  Scoring AXL_programme: 20 / 20 genes
  Scoring FMC_consensus: 24 / 26 genes
  Scoring SMC_consensus: 15 / 18 genes
  Saved: Atlas15_violin_programmes  [.svg | .pdf | .tiff]

  DEG overlap with melanoma programmes:
                Consensus      Programme N_consensus N_programme N_overlap Pct
1      Consensus_4methods MITF_programme          44          15         0 0.0
2      Consensus_4methods  AXL_programme          44          20         0 0.0
3       Consensus_LimmaLR MITF_programme         141          15         0 0.0
4       Consensus_LimmaLR  AXL_programme         141          20         0 0.0
5 Consensus_LimmaWilcoxon MITF_programme        1338          15         0 0.0
6 Consensus_LimmaWilcoxon  AXL_programme        1338          20         4 0.3

=== Summary ===
  Reference atlas: 59978 cells

GSE115978_JerbyArnon2018      GSE72056_Tirosh2016              Ji2020_cSCC 
                    7186                     4645                    48147 

  Query mapped: 2944 cells
  Predicted cell type distribution:
                 
                  fast slow
  Basal_TK        1313 1148
  Cycling_TK         1    0
  Differentiating  120  219
  Endothelial        0   20
  Fibroblasts        9   16
  Immune            31   62
  Macrophage         2    3

  Files generated:
  Atlas15_reference_byDataset       [.svg | .pdf | .tiff]
  Atlas15_reference_byCelltype      [.svg | .pdf | .tiff]
  Atlas15_query_byTreatment         [.svg | .pdf | .tiff]
  Atlas15_query_split               [.svg | .pdf | .tiff]
  Atlas15_query_predictedLabel      [.svg | .pdf | .tiff]
  Atlas15_query_predScore           [.svg | .pdf | .tiff]
  Atlas15_main_panel                [.svg | .pdf | .tiff]
  Atlas15_composition_barplot       [.svg | .pdf | .tiff]
  Atlas15_violin_programmes         [.svg | .pdf | .tiff]
  Atlas15_query_composition.csv
  Atlas15_DEG_overlap_melanoma.csv
  GEO_data/SkinCancer_Reference_Atlas.rds
  CSCC_6pat_MT10_SkinAtlas_mapped_v5.rds

[TIMER] Script finished : 2026-10-07 18:46:06
[TIMER] Total runtime   : 6 min 13.3 sec  (373.3 sec total)

=== Session information ===

############################################################################
# source("16_CSCC_MetastaticRiskScore.R")p_FMC

[TIMER] Script started: 2026-10-09 11:29:23

=== Loading DEG data ===
  4m consensus: FMC-up=26 | SMC-up=18

========================================
PART A: DvP gene sets
========================================
  Late diff   : n = 87
  Early diff  : n = 22
  Progenitor  : n = 103
  Total unique: n = 206

========================================
PART B: Training data
========================================
Loading cached training matrix...
  Matrix: 13101 genes x 67 samples

Normal Tumour 
    18     49 

========================================
PART C: Elastic net model
========================================
Loading cached model...
  DvP selected   : 16
  Non-DvP selected: 20
  DvP genes selected (top 10 by |coef|):
      S100A2         TPX2       S100A9        WNT5A        CDCA8        KRT16 
 0.082128613  0.077971608  0.058152853  0.048593382  0.042642301  0.042361684 
        DSG3        KRT6C        KRT6A         MMP1      S100A12        KRT6B 
 0.034651986  0.027889164  0.027371447  0.024550528  0.019822967  0.017375962 
       MMP10         E2F1       S100A8       CTNNB1 
 0.017265850  0.006599162  0.001638640 -0.015111091 

========================================
PART D: DvP axis in FMC/SMC cells
========================================
  Progenitor genes in data: 103
  Differentiation genes in data: 94

  DvP axis summary by treatment:
# A tibble: 2 × 4
  treatment Progenitor_mean Diff_mean DvP_axis_mean
  <chr>               <dbl>     <dbl>         <dbl>
1 fast               0.141      0.306         0.165
2 slow               0.0937     0.342         0.249
  Progenitor   Wilcoxon p = 9.18e-23
  Diff         Wilcoxon p = 9.57e-16
  DvP axis     Wilcoxon p = 2.13e-26

========================================
PART E: DvP axis visualisation
========================================
  Saved: DvP_axis_violin_panel  [.svg | .pdf | .tiff]
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: DvP_axis_UMAP  [.svg | .pdf | .tiff]

========================================
PART F: Validation in Ji 2020
========================================
  Ji 2020 DvP axis by tissue:
# A tibble: 2 × 2
  tissue DvP_axis_mean
  <chr>          <dbl>
1 Normal         0.390
2 Tumour         0.231
  Wilcoxon tumour vs normal: p = 0e+00
  Saved: DvP_Ji2020_validation  [.svg | .pdf | .tiff]

========================================
PART G: Migration vs DvP orthogonality
========================================
  Pearson R (DvP axis vs FMC migration): -0.112 | p = 1.14e-09
`geom_smooth()` using formula = 'y ~ x'
`geom_smooth()` using formula = 'y ~ x'
`geom_smooth()` using formula = 'y ~ x'
  Saved: DvP_vs_migration_scatter  [.svg | .pdf | .tiff]

========================================
PART H: Marker candidate heatmap
========================================
  FMC-up genes (4m)  : 26
  SMC-up genes (4m)  : 18
  DvP risk genes added: 16
  Total heatmap genes : 60
`use_raster` is automatically set to TRUE for a matrix with more than
2000 columns You can control `use_raster` argument by explicitly
setting TRUE/FALSE to it.

Set `ht_opt$message = FALSE` to turn off this message.
  Saved: DvP_Heatmap_MarkerCandidates  [.svg | .pdf | .tiff]

========================================
PART I: Consensus vs DvP gene overlap
========================================

  Overlap results:
                Consensus N_consensus N_in_DvP_all N_in_DvP_progenitor
1      Consensus_4methods          44            2                   2
2       Consensus_LimmaLR         141           11                   7
3 Consensus_LimmaWilcoxon        1338           67                  58
  N_in_DvP_diff N_in_selected_dvp
1             0                 0
2             4                 1
3             9                 7
  Saved: DvP_consensus_overlap_barplot  [.svg | .pdf | .tiff]

=== Summary ===

  DvP axis FMC vs SMC:
# A tibble: 2 × 4
  treatment Progenitor  Diff DvP_axis
  <chr>          <dbl> <dbl>    <dbl>
1 fast          0.141  0.306    0.165
2 slow          0.0937 0.342    0.249
  DvP axis Wilcoxon p = 2.13e-26
  Migration vs DvP: R = -0.112

  Heatmap genes:
    FMC-up (4m): 26
    SMC-up (4m): 18
    DvP risk   : 16

  Files generated:
  DvP_axis_violin_panel          [.svg | .pdf | .tiff]
  DvP_axis_UMAP                  [.svg | .pdf | .tiff]
  DvP_Ji2020_validation          [.svg | .pdf | .tiff]
  DvP_vs_migration_scatter       [.svg | .pdf | .tiff]
  DvP_Heatmap_MarkerCandidates   [.svg | .pdf | .tiff]
  DvP_consensus_overlap_barplot  [.svg | .pdf | .tiff]
  DvP_consensus_overlap.csv
  DvP_vs_migration_correlation.csv

[TIMER] Script finished : 2026-10-09 11:31:04
[TIMER] Total runtime   : 1 min 40.4 sec  (100.4 sec total)

=== Session information ===
There were 50 or more warnings (use warnings() to see the first 50)

###########################################################################
> file.remove("./GEO_data/Model3_Progression.rds")
source("17_CSCC_ThreeRiskScoreModels.R")
[1] FALSE
Warning message:
In file.remove("./GEO_data/Model3_Progression.rds") :
  cannot remove file './GEO_data/Model3_Progression.rds', reason 'No such file or directory'

[TIMER] Script started: 2026-10-09 12:04:24

=== Loading our DEG data ===
  Consensus 4m genes: 44
  Limma padj<0.2 genes: 4100


========================================
MODEL 1: Tumour vs Normal
Training: GSE7553 + GSE42677 + GSE45164
========================================
Loading cached Model 1...
  Model 1 selected genes (n=28):
 [1] "KRT16"    "PI3"      "AKR1B10"  "TPX2"     "KRT6C"    "DSC2"    
 [7] "IL4R"     "MMP1"     "S100A9"   "SIK2"     "CDC25B"   "SYBU"    
[13] "CDKN2A"   "CYP27B1"  "NUP85"    "ERP29"    "RETSAT"   "KRT6B"   
[19] "DSG3"     "TUBB6"    "HDAC1"    "TXNRD1"   "PRPF40A"  "RNASE4"  
[25] "HNRNPC"   "SERPINB4" "YWHAQ"    "RELN"    


========================================
MODEL 2: Metastasising vs Non-metastasising cSCC
Training: Wang et al. 2023 (GEO)
========================================
Loading cached Model 2...
  Model 2 selected genes (n=27):
 [1] "PI3"      "ID2"      "PLS3"     "PDPN"     "ZNF48"    "ACSBG1"  
 [7] "CEP76"    "SLC1A3"   "BBC3"     "MSANTD4"  "RUNX3"    "GTPBP2"  
[13] "ATP6V0E2" "MMP10"    "RNF135"   "HDDC3"    "ZNF496"   "TAF6L"   
[19] "SPP1"     "LIME1"   


========================================
MODEL 3: Disease progression continuum
Training: Bailey 2023 (normal/AK/primary/metastatic)
========================================
  Bailey 2023 data (PRJNA844527) requires SRA download.
  Using published progression gene signatures from Bailey 2023
  as training signal (Nat Commun 14:5211, Suppl Data File 2)

  Progression genes (up along normal->AK->primary->metastatic):
  Progression up genes  : n = 100
  Progression down genes: n = 50
  Cached: ./GEO_data/Model3_Progression.rds
  Model 3 genes (n=150)

========================================
Applying all 3 models to FMC/SMC cells
========================================

  Model 1 — Tumour vs Normal:
    Score_M1_TumourNormal: 28 / 28 genes in scRNA-seq
  Model 2 — Metastasising vs Non-met:
    Score_M2_MetastaticRisk: 27 / 27 genes in scRNA-seq
  Model 3 — Disease progression:
    Score_M3_Progression: 145 / 150 genes in scRNA-seq

  Score summary by treatment:
# A tibble: 2 × 4
  treatment M1_TumourNormal M2_MetastaticRisk M3_Progression
  <chr>               <dbl>             <dbl>          <dbl>
1 fast                 1.12              6.35          0.624
2 slow                 1.14              4.87          0.586

  Wilcoxon test results:
                    Score FMC_mean SMC_mean Direction Wilcoxon_p
1   Score_M1_TumourNormal  1.12409  1.13641 SMC > FMC   2.23e-02
2 Score_M2_MetastaticRisk  6.35100  4.86859 FMC > SMC   2.69e-19
3    Score_M3_Progression  0.62371  0.58611 FMC > SMC   1.37e-17

========================================
Visualisation
========================================
  Saved: ThreeModels_violin_comparison  [.svg | .pdf | .tiff]
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
Scale for colour is already present.
Adding another scale for colour, which will replace the existing scale.
  Saved: ThreeModels_UMAP_panel  [.svg | .pdf | .tiff]
  Saved: ThreeModels_perPatient_violin  [.svg | .pdf | .tiff]

========================================
Validation in Ji 2020 (tumour vs normal)
========================================
    Score_M1_TumourNormal: 28 / 28 genes in scRNA-seq
    Score_M2_MetastaticRisk: 27 / 27 genes in scRNA-seq
    Score_M3_Progression: 147 / 150 genes in scRNA-seq

  Ji 2020 score summary (tumour vs normal):
# A tibble: 2 × 4
  tissue    M1    M2    M3
  <chr>  <dbl> <dbl> <dbl>
1 Normal 0.637  5.56 0.270
2 Tumour 0.777  5.20 0.162
  Saved: ThreeModels_Ji2020_validation  [.svg | .pdf | .tiff]

========================================
Gene overlap: consensus vs model genes
========================================

  Overlap results:
                  Model               Consensus N_consensus N_model N_overlap
1   Model1_TumourNormal      Consensus_4methods          44      28         1
2   Model1_TumourNormal       Consensus_LimmaLR         141      28         3
3   Model1_TumourNormal Consensus_LimmaWilcoxon        1338      28        14
4 Model2_MetastaticRisk      Consensus_4methods          44      27         1
5 Model2_MetastaticRisk       Consensus_LimmaLR         141      27         3
6 Model2_MetastaticRisk Consensus_LimmaWilcoxon        1338      27         3
7    Model3_Progression      Consensus_4methods          44     150         2
8    Model3_Progression       Consensus_LimmaLR         141     150         7
9    Model3_Progression Consensus_LimmaWilcoxon        1338     150        51
  Pct
1 2.3
2 2.1
3 1.0
4 2.3
5 2.1
6 0.2
7 4.5
8 5.0
9 3.8
  Saved: ThreeModels_consensus_overlap_barplot  [.svg | .pdf | .tiff]

=== Summary ===

  Model 1 (Tumour vs Normal):
    Training AUC: 1
    Genes selected: 28

  Model 2 (Metastatic Risk):
    Training AUC: N/A (fallback)
    Genes used: 27
    Source: Castle2021_fallback

  Model 3 (Disease Progression):
    Source: Bailey2023_progression_signature
    Genes: 150

  FMC vs SMC direction per model:
                    Score Direction Wilcoxon_p
1   Score_M1_TumourNormal SMC > FMC   2.23e-02
2 Score_M2_MetastaticRisk FMC > SMC   2.69e-19
3    Score_M3_Progression FMC > SMC   1.37e-17

  Files generated:
  ThreeModels_violin_comparison          [.svg | .pdf | .tiff]
  ThreeModels_UMAP_panel                 [.svg | .pdf | .tiff]
  ThreeModels_perPatient_violin          [.svg | .pdf | .tiff]
  ThreeModels_Ji2020_validation          [.svg | .pdf | .tiff]
  ThreeModels_consensus_overlap_barplot  [.svg | .pdf | .tiff]
  ThreeModels_wilcoxon_results.csv
  ThreeModels_consensus_overlap.csv

[TIMER] Script finished : 2026-10-09 12:06:20
[TIMER] Total runtime   : 1 min 56.0 sec  (116.0 sec total)

=== Session information ===
There were 30 warnings (use warnings() to see them)
#####################################################################################

> file.remove("./GEO_data/Model3_Progression.rds")
source("18_CSCC_Bailey2023_StateAssignment.R")
[1] TRUE

[TIMER] Script started: 2026-10-09 18:49:09

=== Loading data ===
  FMC/SMC cells: 2944
  FMC=1476 | SMC=1468

========================================
PART A: Bailey 2023 state signatures
========================================
  Bailey state signatures:
    Normal      : n=60 (56 found in scRNA-seq)
    AK          : n=50 (45 found in scRNA-seq)
    Primary     : n=80 (80 found in scRNA-seq)
    Metastatic  : n=54 (53 found in scRNA-seq)

========================================
PART B: AddModuleScore per state
========================================
  Scored: Bailey_Normal (56 genes)
  Scored: Bailey_AK (45 genes)
  Scored: Bailey_Primary (80 genes)
  Scored: Bailey_Metastatic (53 genes)

  Score means by treatment:
# A tibble: 2 × 5
  treatment Bailey_Normal Bailey_AK Bailey_Primary Bailey_Metastatic
  <chr>             <dbl>     <dbl>          <dbl>             <dbl>
1 fast             0.0357    0.0847         0.141             0.0516
2 slow             0.0732    0.107          0.0924            0.0494

========================================
PART C: Winner-takes-all state assignment
========================================
  State counts per treatment:
            
             fast slow
  Normal       95  185
  AK          289  428
  Primary    1003  725
  Metastatic   89  130

  Chi-square (state ~ treatment):
    X2=108.255 | df=3 | p=2.61e-23

========================================
PART D: Figures
========================================

  Composition (%):
# A tibble: 4 × 5
  Bailey_state n_fast n_slow pct_fast pct_slow
  <fct>         <int>  <int>    <dbl>    <dbl>
1 Normal           95    185      6.4     12.6
2 AK              289    428     19.6     29.2
3 Primary        1003    725     68       49.4
4 Metastatic       89    130      6        8.9
  Saved: Bailey_StateAssignment_stacked  [.svg | .pdf | .tiff]
  Saved: Bailey_StateAssignment_dodge  [.svg | .pdf | .tiff]

  Wilcoxon per Bailey score:
       State FMC_mean SMC_mean Direction Wilcoxon_p
1     Normal   0.0357   0.0732 SMC > FMC   7.75e-16
2         AK   0.0847   0.1071 SMC > FMC   4.63e-09
3    Primary   0.1407   0.0924 FMC > SMC    2.9e-21
4 Metastatic   0.0516   0.0494 FMC > SMC   2.49e-01
  Saved: Bailey_StateScores_violin  [.svg | .pdf | .tiff]
  Saved: Bailey_StateAssignment_UMAP_panel  [.svg | .pdf | .tiff]
  Saved: Bailey_StateAssignment_UMAP  [.svg | .pdf | .tiff]
  Saved: Bailey_StateAssignment_perPatient  [.svg | .pdf | .tiff]

========================================
PART E: Overlap with consensus DEGs
========================================
  Overlap:
       State N_sig N_FMC_overlap N_SMC_overlap
1     Normal    60             0             0
2         AK    50             0             0
3    Primary    80             2             0
4 Metastatic    54             0             0
  Saved: Bailey_StateSignature_overlap_barplot  [.svg | .pdf | .tiff]

=== SUMMARY ===

  State assignment:
            
             fast slow
  Normal       95  185
  AK          289  428
  Primary    1003  725
  Metastatic   89  130

  Chi-square: X2=108.255 | p=2.61e-23

  Score direction per state:
       State Direction Wilcoxon_p
1     Normal SMC > FMC   7.75e-16
2         AK SMC > FMC   4.63e-09
3    Primary FMC > SMC    2.9e-21
4 Metastatic FMC > SMC   2.49e-01

  Consensus gene overlap:
       State N_FMC_overlap N_SMC_overlap
1     Normal             0             0
2         AK             0             0
3    Primary             2             0
4 Metastatic             0             0

  Files generated:
  Bailey_StateAssignment_stacked        [.svg | .pdf | .tiff]
  Bailey_StateAssignment_dodge          [.svg | .pdf | .tiff]
  Bailey_StateScores_violin             [.svg | .pdf | .tiff]
  Bailey_StateAssignment_UMAP_panel     [.svg | .pdf | .tiff]
  Bailey_StateAssignment_UMAP           [.svg | .pdf | .tiff]
  Bailey_StateAssignment_perPatient     [.svg | .pdf | .tiff]
  Bailey_StateSignature_overlap_barplot [.svg | .pdf | .tiff]
  Bailey_StateScores_wilcoxon.csv
  Bailey_StateSignature_overlap.csv

[TIMER] Finished : 2026-10-09 18:50:09
[TIMER] Runtime  : 1 min 0.0 sec  (60.0 sec total)

=== Session info ===
There were 48 warnings (use warnings() to see them)
#######################################################################################
