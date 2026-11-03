# cSCC scRNA-seq — FMC vs SMC (6 pacientes)

Pipeline de análisis de células de carcinoma escamoso cutáneo (cSCC) separadas por velocidad de migración: **FMC** (*fast-migrating cells*, `fast`) frente a **SMC** (*slow-migrating cells*, `slow`).

---

## Entorno

| Componente | Versión |
|---|---|
| R | 4.3.3 (2024-02-29) |
| Seurat | 5.5.1 |
| SeuratObject | 5.4.0 |
| ComplexHeatmap | 2.18.0 |
| circlize | 0.4.18 |
| Harmony | 2.0.5 |
| Python (scMalignantFinder) | 3.10, entorno `pixi` en `~/scmalignant_env` |

**Directorio de trabajo (SMB):**
```
/run/user/1000/gvfs/smb-share:server=smb01.isi01-rx.erasmusmc.nl,share=chien_data/Lab/Data_and_Analysis/Mayte Lopez-Cascales/cSCC_RGR/Analysis/CSCCsamples
```

---

## Diseño experimental

12 placas (384 pocillos cada una), 2 por paciente (una `fast`, una `slow`).

| Placa | Paciente |
|---|---|
| 204, 205 | CSCC05 |
| 206, 207 | CSCC06 |
| 228, 229 | CSCC27 |
| 232, 233 | CSCC15 |
| 234, 235 | CSCC08 |
| 238, 239 | CSCC10 |

Genes del ciclo celular: `Macoscko_CellCycleGenes.txt` (columnas IG1.S, S, G2.M, M, M.G1).

---

## Resumen del pipeline

| Script | Contenido | Objeto RDS de salida |
|---|---|---|
| 01 | QC, filtrado, ciclo celular, SCTransform, clustering | `CSCC_6pat_MT10_AfterQCandCC_v5.rds` |
| 02 | Anotación SingleR | `CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds` |
| 03 | DEG con 4 métodos + consenso | `CSCC_6pat_MT10_DEG_v5.rds` |
| 04 | DvP score — consenso 4 métodos | `CSCC_6pat_MT10_DvP_v5.rds` |
| 05 | DvP score — consenso limma ∩ LR | `CSCC_6pat_MT10_DvP_limmaLR_v5.rds` |
| 06 | DvP score — consenso limma ∩ Wilcoxon | `CSCC_6pat_MT10_DvP_limmaWilcoxon_v5.rds` |
| 07 | GSEA (fgsea, MSigDB) | — |
| 08 | Comparación con listas externas | — |
| 09A | Firmas publicadas de cSCC | — |
| 09B | Datasets GEO (Ji 2020 + microarrays bulk) | — |
| 10A/B/C | scMalignantFinder | `CSCC_6pat_MT10_scMalignantFinder_v5.rds` |
| 11 | Análisis del ciclo celular | — |
| 12 | Reference mapping sobre Ji 2020 | `CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds` |
| 13 | Comparación DvP Bailey 2023 | — |
| 15 | Atlas cSCC + melanoma | `CSCC_6pat_MT10_SkinAtlas_mapped_v5.rds` |
| 16 | DvP axis / metastatic risk score | — |
| 17 | Tres modelos de riesgo | — |
| 18 | Asignación de estado Bailey 2023 | — |

Todas las figuras se guardan en `.svg`, `.pdf` y `.tiff` mediante `save_plot()`.

---

## 01 — QC y preprocesado

`01_CSCC_SeuratObject_QC_Preprocessing.R`

- Matriz combinada: 36601 genes × 4608 células (0 ERCC, 0 pocillos vacíos).
- Métricas antes del filtrado (medianas): %MT 4.3, %RIBO 10.74, genes 4520, UMIs 14507.

**Criterios de filtrado:**
```r
nFeature_RNA > 1500 & nFeature_RNA < 12000 &
nCount_RNA   > 2500 & nCount_RNA   < 150000 &
percentMT    < 10
```

- Antes: 4608 → después: **2944 células** (1664 eliminadas).

| Paciente | fast | slow |
|---|---|---|
| CSCC05 | 231 | 197 |
| CSCC06 | 303 | 279 |
| CSCC08 | 236 | 210 |
| CSCC10 | 310 | 308 |
| CSCC15 | 194 | 221 |
| CSCC27 | 202 | 253 |
| **Total** | **1476** | **1468** |

**Ciclo celular:** 133 genes S, 201 genes G2M (18 símbolos antiguos no encontrados, p. ej. MLF1IP, FAM64A, HN1). CC genes presentes: 314/332.

| Fase | CSCC05 | CSCC06 | CSCC08 | CSCC10 | CSCC15 | CSCC27 |
|---|---|---|---|---|---|---|
| G1 | 123 | 114 | 215 | 99 | 161 | 223 |
| G2M | 219 | 320 | 152 | 359 | 170 | 133 |
| S | 86 | 148 | 79 | 160 | 84 | 99 |

**Normalización:** SCTransform v2 (20735 genes × 2944 células), regresión de `CCDifference`. Clustering: 12 clusters.

Figuras: `QC_beforeFiltering_violins`, `QC_beforeFiltering_scatter`, `QC_CellCycleCorrection_PCA`, `UMAP_6patients_overview`.

---

## 02 — Anotación SingleR

`02_CSCC_SingleR_CellTypeAnnotation.R`

Referencias: BlueprintEncode (25 tipos) y HumanPrimaryCellAtlas (36 tipos), `label.main` y `label.fine`. Células podadas (baja confianza): 0/2944 en ambas.

| BlueprintEncode main | n | HPCA main | n |
|---|---|---|---|
| Keratinocytes | 2813 | Epithelial_cells | 2774 |
| Epithelial cells | 107 | Keratinocytes | 146 |
| Fibroblasts | 22 | Fibroblasts | 9 |
| Pericytes | 2 | Tissue_stem_cells | 9 |
| | | MSC | 6 |

**Flag epitelial** (`is_epithelial`, cualquiera de las dos referencias):
- Epiteliales/queratinocitos: 2920 (99.2%)
- Contaminantes: 24 (0.8%)

Figuras: `SingleR_UMAP_annotations`, `SingleR_UMAP_blueprint_byTreatment`, `SingleR_ScoreHeatmap_*`, `SingleR_DeltaScore_Blueprint`, `SingleR_CelltypeComposition_perPatient`.

---

## 03 — Expresión diferencial (FMC vs SMC)

`03_CSCC_DEG_analysis.R`

- Matriz log-normalizada, 23166/23170 genes tras filtro de varianza.
- Corrección de batch con **ComBat** (12 placas como batch).

| Método | Criterio | n genes |
|---|---|---|
| limma | padj < 0.05, \|log2FC\| > log2(1.1) | 1908 |
| Wilcoxon | padj < 0.05, \|log2FC\| > log2(1.1) | 1532 |
| LASSO-LR | coeficiente ≠ 0 (λ.min = 0.02283) | 211 |
| LSVC | top 200 por \|peso\| (11583 genes, top 50% varianza) | 200 |

**Conjuntos de consenso usados en el resto del pipeline:**

| Nombre | Definición | n |
|---|---|---|
| Consensus_4methods | limma ∩ Wilcoxon ∩ LR ∩ LSVC | 44 |
| Consensus_LimmaLR | limma ∩ LR | 141 |
| Consensus_LimmaWilcoxon | limma ∩ Wilcoxon | 1338 |

**Genes del consenso de 4 métodos (n = 44):**
AL590617.2, ASF1B, CEMIP2, CRIP2, CTPS1, DCAF15, EDEM1, EGR1, ELL2, FAM110C, FAR1, GULP1, HSPA1A, HSPA1B, KANK1, KDM7A.DT, MAGI2.AS3, MCAM, MDM2, MT1X, NEAT1, NIPA1, NOTCH1, PI3, PLAUR, PLCG2, POLR2A, PPM1K, PRTFDC1, PTAFR, PTPN1, SGCB, SLC30A1, SLC5A3, SLC9A1, SNHG12, SOCS2, SUPT20H, TMEM127, TMEM173, TRIB3, TSPAN14, TUBB3, TUBGCP5

Dirección: 26 up en FMC, 18 up en SMC.

Salidas: `CSCC_DEG_scores_all_methods.csv`, `CSCC_DEG_consensus_genes.csv`, `CSCC_DEG_consensus_table.csv`. Figuras: `DEG_Euler_4methods`, `DEG_logFC_correlation_limma_wilcoxon`, `DEG_Volcano_limma` (+ `DEG_Volcano_limma_v2` con más etiquetas), `DEG_Heatmap_consensus_genes`.

---

## 04 / 05 / 06 — DvP score (Bailey et al. 2023)

Mismo análisis con los tres consensos (prefijos: ninguno, `LimmaLR_`, `LimmaWilcoxon_`).

- Firmas: earlyDiff 156, lateDiff 367, Progenitor 483.
- En los datos: diferenciación 486/523, progenitor 428/483.
- Score calculado con `AddModuleScore` (proxy de DvP).
- DvP score: min −0.375, mediana −0.1958, media −0.1639, max 0.6294.
- Correlación de Spearman gen–DvP para 23166 genes.

**Solapamiento consenso ∩ firmas DvP:**

| Comparación | 4m (44) | limma∩LR (141) | limma∩Wilcoxon (1338) |
|---|---|---|---|
| Differentiated (early + late) | 1 | 4 | 17 |
| earlyDiff | 0 | 2 | 3 |
| lateDiff | 1 | 2 | 14 |
| Progenitor | 2 | 10 | 168 |
| Up en FMC / up en SMC | 26 / 18 | 82 / 59 | 1219 / 119 |

Figuras por consenso: `DvP_violin_byTreatment`, `DvP_violin_byPatient`, `DvP_UMAP_score`, `DvP_Volcano_annotated`, `DvP_UpSet_consensus_vs_signatures`, `DvP_Heatmap_consensus_byDirection`.

---

## 07 — GSEA

`07_CSCC_GSEA_analysis.R`

- Lista ordenada: 23166 genes (rango −10.47 a 10.41; 13001 positivos/FMC, 10165 negativos/SMC).
- fgsea, `nPermSimple = 10000`.

| Base de datos | Gene sets |
|---|---|
| Hallmark | 50 |
| Reactome | 1839 |
| GO_BP | 7538 |
| WikiPathways | 925 |
| Oncogenic | 189 |

- Pathways testados: 5890; significativos (padj < 0.05): 1763.
- Pathways significativos con ≥ 1 gen del consenso: 4m = 491, LimmaLR = 968, LimmaWilcoxon = 1744.
- Pathways con genes de los 3 consensos: 491.

Salidas: `GSEA_all_results.csv`, `GSEA_all_results_withLeadingEdge.csv`, `GSEA_all_results_consensusAnnotated.csv`, `GSEA_Consensus_*_pathways.csv`, `GSEA_shared_pathways_all3consensus.csv`.

> El script terminó con `unable to start device 'tiff'` al guardar la última figura (comparación cross-consensus). El CSV sí se guardó.

---

## 08 — Comparación con listas externas

`08_CSCC_ExternalDatasets_comparison.R`

Listas: Bailey 2023 (150 DEGs; 115 up FMC, 53 up SMC), firmas inmunes (20 tipos, 133 genes), diferenciación (78), progenitor (68).

| Consenso | n | Bailey (todos) | Bailey up FMC | Bailey up SMC | Inmune | Diff | Prog |
|---|---|---|---|---|---|---|---|
| 4methods | 44 | 2 | 1 | 0 | 0 | 1 | 1 |
| LimmaLR | 141 | 6 | 3 | 0 | 0 | 2 | 4 |
| LimmaWilcoxon | 1338 | 71 | 56 | 0 | 3 | 6 | 22 |

**Concordancia direccional con Bailey:** 4m 1/2 (50.0%), LimmaLR 3/6 (50.0%), LimmaWilcoxon 56/71 (78.9%).

Heatmap: < 3 genes en 4m ∩ Bailey → se usa LimmaLR ∩ Bailey (6 genes).

---

## 09A — Firmas publicadas de cSCC

`09A_CSCC_PublishedSignatures_comparison.R`

Firmas: Castle/Wysong 2021 (32), Wang 2023 (17), Nassir 2025 (11), SkylineDx (23), Bailey 2023 (150).

| Consenso | Castle | Wang | Nassir | SkylineDx | Bailey |
|---|---|---|---|---|---|
| 4methods (44) | 1 | 0 | 0 | 0 | 2 |
| LimmaLR (141) | 3 | 0 | 1 | 1 | 6 |
| LimmaWilcoxon (1338) | 3 | 2 | 3 | 2 | 71 |

Genes 4m ∩ Bailey: **CTPS1, PLAUR**.
- **PLAUR** (uPAR): receptor del activador de plasminógeno tipo uroquinasa; implicado en invasión y migración en cSCC. Misma dirección en ambas listas.
- **CTPS1**: CTP sintasa 1 (síntesis de nucleótidos, proliferación); también en la lista "up in fast" de Bailey.

Salidas: `PubSig_intersection_matrix.csv`, `PubSig_overlap_detail.csv`, `PubSig_intersection_heatmap`, `PubSig_UpSet_allSets`.

> El UpSet original falló (`object 'set' not found` en `geom_bar`). Se corrigió usando `upset_set_size()` sin argumentos.

---

## 09B — Datasets GEO

`09B_CSCC_GEO_datasets_analysis.R`

### Parte A — GSE144236 (Ji et al., *Cell* 2020)

Descarga:
```bash
wget "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144236/suppl/GSE144236%5FcSCC%5Fcounts%2Etxt%2Egz" \
  -O ./GEO_data/GSE144236_cSCC_counts.txt.gz
```
- 32740 genes × 48164 células (127.2 MB). Tejido asignado por patrón de barcode.
- Genes del consenso presentes: 4m 39/44, LimmaLR 129/141, LimmaWilcoxon 1261/1338.

### Parte B — Microarrays bulk (tumor vs normal)

| Dataset | Plataforma | Tumor | Normal | Genes tras colapso | DEGs* |
|---|---|---|---|---|---|
| GSE7553 | GPL570 | 26 | 5 | 21755 | 956 |
| GSE42677 | GPL571 | 13 | 10 | 13101 | 5056 |
| GSE45164 | GPL571 | 10 | 3 | 13101 | 474 |
| GSE2503 | GPL96 | 4 | 6 | 13101 | 21 |
| GSE117247 | GPL8300 | 13 | 10 | 9084 | 1974 |

\* limma, padj < 0.05, \|FC\| > log2(1.5)

- **Training** (GSE7553 + GSE42677 + GSE45164, ComBat): 67 muestras, 13101 genes → 2339 meta-DEGs (1243 up, 1096 down en tumor).
- **Test** (GSE2503 + GSE117247, ComBat): 33 muestras, 8926 genes → 1571 DEGs (810 up, 761 down).

| Bulk | Consenso | FMC-up ∩ bulk up | SMC-up ∩ bulk down |
|---|---|---|---|
| Training | 4methods | 3 (ASF1B, CTPS1, PLAUR) | 1 |
| Training | LimmaLR | 15 | 5 |
| Training | LimmaWilcoxon | 170 | 13 |
| Test | 4methods | 6 (CTPS1, EDEM1, PLAUR, PTAFR, SLC30A1, TUBB3) | 0 |
| Test | LimmaLR | 16 | 2 |
| Test | LimmaWilcoxon | 117 | 7 |

Salidas: `GEO_bulk_DEGs_perDataset.csv`, `GEO_training_DEGs_ComBat.csv`, `GEO_test_DEGs_ComBat.csv`, `GEO_bulk_consensus_overlap.csv`.

---

## 10 — scMalignantFinder

### 10A — Exportación (R)
`10A_CSCC_export_for_scMalignantFinder.R` → `./scMalignantFinder_input/`: `matrix.mtx` (cuentas crudas, 23170 genes × 2944 células), `features.tsv`, `barcodes.tsv`, `metadata.csv` (18 columnas), `umap_coordinates.csv`.

### 10B — Clasificación (Python)

Instalación del entorno:
```bash
cd ~
pixi init scmalignant_env
cd scmalignant_env
pixi add python=3.10
pixi add --pypi scMalignantFinder scanpy anndata pandas scipy
```

Modelo (Zenodo 17888140): `model.joblib`, `ordered_feature.tsv`.

Ejecución en local (el SMB da problemas de locks):
```bash
WORK="<ruta SMB>"
mkdir -p ~/scMalignantFinder_input ~/pretrained_model
cp "$WORK/scMalignantFinder_input/"* ~/scMalignantFinder_input/
cp "$WORK/pretrained_model/model.joblib.2"        ~/pretrained_model/model.joblib
cp "$WORK/pretrained_model/ordered_feature.tsv.2" ~/pretrained_model/ordered_feature.tsv
cp "$WORK/10B_CSCC_run_scMalignantFinder.py" ~/
cd ~
pixi run --manifest-path ~/scmalignant_env/pixi.toml python ~/10B_CSCC_run_scMalignantFinder.py
cp ~/scMalignantFinder_results.csv ~/CSCC_scMalignantFinder.h5ad "$WORK/"
```

> **Fix necesario:** `ModuleNotFoundError: No module named 'pkg_resources'` (cadena squidpy → spatialdata → xarray_schema). Se desactivó el import del módulo espacial:
> ```bash
> INIT_FILE=~/scmalignant_env/.pixi/envs/default/lib/python3.10/site-packages/scMalignantFinder/__init__.py
> sed -i 's/^from \. import spatial/# from . import spatial  # disabled: broken squidpy deps/' "$INIT_FILE"
> ```

Resultados: features del modelo 2707, ausentes 73 (2.70%). `norm_type = True` (normalize_total 1e4 interno).

| | Malignant | Normal |
|---|---|---|
| fast | 1476 | 0 |
| slow | 1467 | 1 |

Probabilidad de malignidad: media 0.986, mediana 0.991, min 0.433, max 0.9997. La única célula "Normal" es de CSCC05, anotada como Epithelial cells por SingleR.

### 10C — Análisis (R)
`10C_CSCC_scMalignantFinder_analysis.R`

- Fisher (tasa de malignidad FMC vs SMC): p = 0.4986, OR = 0.
- Wilcoxon (probabilidad FMC vs SMC): p = 0.75.

| Paciente | p | mediana fast | mediana slow | p adj (BH) |
|---|---|---|---|---|
| CSCC05 | 0.588 | 0.992 | 0.992 | 0.882 |
| CSCC06 | 2.06e-05 | 0.991 | 0.993 | 1.24e-04 |
| CSCC08 | 0.785 | 0.992 | 0.993 | 0.942 |
| CSCC10 | 0.993 | 0.991 | 0.991 | 0.993 |
| CSCC15 | 0.0252 | 0.990 | 0.988 | 0.0595 |
| CSCC27 | 0.0298 | 0.989 | 0.987 | 0.0595 |

- DEGs malignant FMC (1476) vs malignant SMC (1467), padj < 0.05: 449.

---

## 11 — Ciclo celular

`11_CSCC_CellCycle_analysis.R`

| Fase | fast n (%) | slow n (%) |
|---|---|---|
| G1 | 370 (25.1) | 565 (38.5) |
| S | 363 (24.6) | 293 (20.0) |
| G2M | 743 (50.3) | 610 (41.6) |

- Test por paciente (Wilcoxon, BH): G1 p adj 0.240, S 0.240, G2M 0.240 (ns).
- Score de proliferación (29/29 genes): Wilcoxon p = 1.24e-22.
- Células en ciclo (S + G2M), media ± SD por paciente: fast 72.7 ± 14.3%, slow 60.2 ± 15.1%; Wilcoxon p = 0.2403.

---

## 12 — Reference mapping sobre Ji 2020

### Construcción de la referencia
- 48147 células tras QC (Normal 21865, Tumor 26299 antes de QC), 26 clusters.
- Tipo celular por cluster = score de módulo medio más alto (`Score_*1`).

| Tipo | n |
|---|---|
| Basal_TK | 20878 |
| Immune | 15434 |
| Differentiating | 8610 |
| Fibroblasts | 963 |
| Cycling_TK | 918 |
| Melanocytes | 892 |
| Endothelial | 452 |

> `sObj_ref$celltype_ji <- ...` dio `No cell overlap between new meta data and Seurat object` (vector sin nombres de célula). Solución: asignar directamente en `sObj_ref@meta.data$celltype_ji`.

Guardado: `./GEO_data/Ji2020_reference_seurat.rds`.

### Mapping con referencia completa (CCA)
Anchors: 507.

| | fast | slow |
|---|---|---|
| Basal_TK | 1440 | 1394 |
| Differentiating | 27 | 56 |
| Endothelial | 0 | 3 |
| Fibroblasts | 9 | 15 |

### Mapping con referencia solo KC (rpca) — versión final
- Referencia KC (Basal_TK, Cycling_TK, Differentiating, Melanocytes): 31298 células; UMAP recalculado con `return.model = TRUE`.
- `FindTransferAnchors(reduction = "rpca", normalization.method = "LogNormalize")`, assay del query = `RNA`.
- Anchors: 1001.

| | fast | slow |
|---|---|---|
| Basal_TK | 1435 | 1387 |
| Differentiating | 32 | 66 |
| Melanocytes | 9 | 15 |

Prediction score: min 0.496, Q1 0.852, mediana 0.954, media 0.903, max 1.000.

> Error `An SCT assay (SCT) was provided for query.assay but normalization.method was set as LogNormalize`. Solución: `DefaultAssay(sObj_query) <- "RNA"` antes de `FindTransferAnchors`.

Guardado: `./GEO_data/Ji2020_KC_reference_seurat.rds`, `CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds`.

Figuras: `RefMap_Ji2020_*` (referencia completa), `RefMap_Ji2020_KC_*` (KC rpca), `RefMap_Ji2020_KC_overlay_combined`, `RefMap_Ji2020_KC_overlay_split` (query con borde negro, `shape = 21`, referencia de fondo con `ggnewscale`).

---

## 13 — Comparación DvP Bailey 2023

`13_CSCC_Bailey2023_DvP_comparison.R`

> La descarga de los suplementarios desde PMC devuelve HTML (5581 bytes), no xlsx. El script detecta el tamaño y usa las listas codificadas del paper.

Listas: Late diff 68, Early diff 30, Progenitor 88; Bailey SCC up 90, Normal up 55.

**GSEA con gene sets Bailey (ranking FMC/SMC):**

| Gene set | NES | padj | size |
|---|---|---|---|
| Bailey_Progenitor | 2.790 | 5.32e-30 | 88 |
| Bailey_SCC_up | 2.620 | 1.28e-23 | 90 |
| Bailey_Early_Diff | −1.936 | 9.10e-04 | 26 |
| Bailey_Diff_All | −2.714 | 8.83e-12 | 82 |
| Bailey_Normal_up | −2.715 | 1.48e-09 | 52 |
| Bailey_Late_Diff | −2.733 | 1.24e-10 | 59 |

| Consenso | n | Prog | Diff | SCC up | Normal up |
|---|---|---|---|---|---|
| 4methods | 44 | 2 | 0 | 2 | 0 |
| LimmaLR | 141 | 7 | 4 | 6 | 1 |
| LimmaWilcoxon | 1338 | 55 | 9 | 48 | 3 |

---

## 15 — Atlas cSCC + melanoma

`15_CSCC_Melanoma_Atlas_Comparison.R`

Atlas: 59978 células — Ji2020_cSCC 48147, GSE115978 (Jerby-Arnon 2018) 7186, GSE72056 (Tirosh 2016) 4645.

- Genes comunes ref–query: 15015; anchors (rpca): 645; prediction score mediana 0.668.

| Tipo predicho | fast n (%) | slow n (%) |
|---|---|---|
| Basal_TK | 1313 (89.0) | 1148 (78.2) |
| Differentiating | 120 (8.1) | 219 (14.9) |
| Immune | 31 (2.1) | 62 (4.2) |
| Fibroblasts | 9 (0.6) | 16 (1.1) |
| Endothelial | 0 (0) | 20 (1.4) |
| Macrophage | 2 (0.1) | 3 (0.2) |
| Cycling_TK | 1 (0.1) | 0 (0) |

Programas de melanoma: MITF (14/15 genes), AXL (20/20). Solapamiento con consensos: 0, salvo LimmaWilcoxon ∩ AXL = 4 (0.3%).

---

## 16 — DvP axis / metastatic risk score

`16_CSCC_MetastaticRiskScore.R`

- Gene sets DvP: late diff 87, early diff 22, progenitor 103 (206 únicos).
- Training: 13101 genes × 67 muestras (18 Normal, 49 Tumor).
- Elastic net: 16 genes DvP + 20 no-DvP seleccionados. Top DvP por \|coef\|: S100A2, TPX2, S100A9, WNT5A, CDCA8, KRT16, DSG3, KRT6C, KRT6A, MMP1.

| | Progenitor | Diff | DvP axis |
|---|---|---|---|
| fast | 0.141 | 0.306 | 0.165 |
| slow | 0.0937 | 0.342 | 0.249 |
| Wilcoxon p | 9.18e-23 | 9.57e-16 | 2.13e-26 |

- Ji 2020 DvP axis: Normal 0.390, Tumor 0.231 (Wilcoxon p ≈ 0).
- DvP axis vs FMC migration score: Pearson R = −0.112, p = 1.14e-09.
- Heatmap de candidatos: 26 FMC-up + 18 SMC-up + 16 DvP risk = 60 genes.

| Consenso | n | en DvP | Progenitor | Diff | Seleccionados DvP |
|---|---|---|---|---|---|
| 4methods | 44 | 2 | 2 | 0 | 0 |
| LimmaLR | 141 | 11 | 7 | 4 | 1 |
| LimmaWilcoxon | 1338 | 67 | 58 | 9 | 7 |

---

## 17 — Tres modelos de riesgo

`17_CSCC_ThreeRiskScoreModels.R`

| Modelo | Entrenamiento | Genes | Fuente |
|---|---|---|---|
| M1 Tumor vs Normal | GSE7553 + GSE42677 + GSE45164 | 28 | Elastic net (AUC training = 1) |
| M2 Metastatic risk | Wang 2023 | 27 | Fallback Castle 2021 |
| M3 Progresión | Bailey 2023 | 150 (100 up, 50 down) | Firma publicada |

Genes M1: KRT16, PI3, AKR1B10, TPX2, KRT6C, DSC2, IL4R, MMP1, S100A9, SIK2, CDC25B, SYBU, CDKN2A, CYP27B1, NUP85, ERP29, RETSAT, KRT6B, DSG3, TUBB6, HDAC1, TXNRD1, PRPF40A, RNASE4, HNRNPC, SERPINB4, YWHAQ, RELN.

| Score | FMC media | SMC media | Dirección | Wilcoxon p |
|---|---|---|---|---|
| M1 TumourNormal | 1.124 | 1.136 | SMC > FMC | 2.23e-02 |
| M2 MetastaticRisk | 6.351 | 4.869 | FMC > SMC | 2.69e-19 |
| M3 Progression | 0.624 | 0.586 | FMC > SMC | 1.37e-17 |

Validación en Ji 2020:

| Tejido | M1 | M2 | M3 |
|---|---|---|---|
| Normal | 0.637 | 5.56 | 0.270 |
| Tumor | 0.777 | 5.20 | 0.162 |

Solapamiento consenso ∩ modelo: M1 1/3/14, M2 1/3/3, M3 2/7/51 (4m / LimmaLR / LimmaWilcoxon).

---

## 18 — Asignación de estado Bailey 2023

`18_CSCC_Bailey2023_StateAssignment.R`

Firmas de estado (genes encontrados): Normal 56/60, AK 45/50, Primary 80/80, Metastatic 53/54. `AddModuleScore` + asignación *winner-takes-all*.

| Estado | fast n (%) | slow n (%) |
|---|---|---|
| Normal | 95 (6.4) | 185 (12.6) |
| AK | 289 (19.6) | 428 (29.2) |
| Primary | 1003 (68.0) | 725 (49.4) |
| Metastatic | 89 (6.0) | 130 (8.9) |

Chi-cuadrado (estado ~ tratamiento): X² = 108.255, df = 3, p = 2.61e-23.

| Score | FMC media | SMC media | Dirección | Wilcoxon p |
|---|---|---|---|---|
| Normal | 0.0357 | 0.0732 | SMC > FMC | 7.75e-16 |
| AK | 0.0847 | 0.1071 | SMC > FMC | 4.63e-09 |
| Primary | 0.1407 | 0.0924 | FMC > SMC | 2.90e-21 |
| Metastatic | 0.0516 | 0.0494 | FMC > SMC | 0.249 |

Solapamiento con consenso 4m: solo Primary (2 genes FMC-up).

---

## Problemas conocidos y soluciones

| Problema | Script | Solución |
|---|---|---|
| Warnings `conversion failure ... mbcsToSbcs` | 01, 09A, 12 | Raya larga (—) en títulos con dispositivo PDF. Sustituir `—` por `-` o usar `cairo_pdf` |
| `unable to start device 'tiff'` | 07 | Pendiente; probable límite de tamaño/ruta en SMB. Guardar en `tempdir()` y copiar (ya en `save_plot`) o reducir dimensiones |
| UpSet `object 'set' not found` | 09A | `upset_set_size()` sin mapeo personalizado |
| `pkg_resources` no encontrado | 10B | Comentar `from . import spatial` en `__init__.py` |
| Locks en SMB / modelo con sufijo `.2` | 10B | Copiar input y modelo a `~/` y renombrar |
| `No cell overlap between new meta data` | 12 | Asignar en `@meta.data` directamente |
| Query con assay SCT en LogNormalize | 12 | `DefaultAssay(sObj_query) <- "RNA"` |
| Suplementarios Bailey descargan HTML | 13 | Borrar `./Bailey2023_data/`; el script usa listas codificadas |
| `size` deprecado en ComplexUpset | 09A, 13 | Warning del paquete, sin efecto |

---

## Objetos RDS disponibles

```
CSCC_6pat_BeforeQC.rds
CSCC_6pat_MT10_AfterQCandCC_v5.rds
CSCC_6pat_MT10_AfterQCandCC_SingleR_v5.rds
CSCC_6pat_MT10_DEG_v5.rds
CSCC_6pat_MT10_DvP_v5.rds
CSCC_6pat_MT10_DvP_limmaLR_v5.rds
CSCC_6pat_MT10_DvP_limmaWilcoxon_v5.rds
CSCC_6pat_MT10_scMalignantFinder_v5.rds
CSCC_6pat_MT10_Ji2020mapped_KC_rpca_v5.rds
CSCC_6pat_MT10_SkinAtlas_mapped_v5.rds
GEO_data/Ji2020_reference_seurat.rds
GEO_data/Ji2020_KC_reference_seurat.rds
GEO_data/SkinCancer_Reference_Atlas.rds
GEO_data/Model3_Progression.rds
```

**Retomar desde el QC:**
```r
sObj_bfQC <- readRDS("CSCC_6pat_BeforeQC.rds")
sObj_afQC <- subset(
  sObj_bfQC,
  subset = nFeature_RNA > 1500 & nFeature_RNA < 12000 &
           nCount_RNA   > 2500 & nCount_RNA   < 150000 &
           percentMT    < 10
)
```
