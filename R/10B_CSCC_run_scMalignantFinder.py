"""
Script 10B: CSCC scRNA-seq — Run scMalignantFinder
===================================================
Project  : Cutaneous Squamous Cell Carcinoma (cSCC)
           Fast Migrating Cells (FMCs) vs Slow Migrating Cells (SMCs)
Author   : Mayte Lopez-Cascales | Chien Lab
Date     : 2025-10-02
Requires : Output from Script 10A (scMalignantFinder_input/)
           Pre-trained model in pretrained_model/

SETUP (one-off, using pixi — no conda needed)
----------------------------------------------
    # 1. Install pixi:
    curl -fsSL https://pixi.sh/install.sh | bash
    # Reopen terminal so 'pixi' is in PATH

    # 2. Create environment:
    pixi init scmalignant && cd scmalignant
    pixi add python=3.10
    pixi add --pypi scMalignantFinder scanpy anndata pandas scipy

    # 3. Download pre-trained model (one-off):
    mkdir -p pretrained_model
    cd pretrained_model
    wget https://zenodo.org/records/17888140/files/model.joblib
    wget https://zenodo.org/records/17888140/files/ordered_feature.tsv
    cd ..

    # 4. Run this script:
    pixi run python 10B_CSCC_run_scMalignantFinder.py

BIOLOGICAL CONTEXT
------------------
scMalignantFinder is a pan-cancer pre-trained classifier that assigns
each cell a malignancy probability and a binary label (Malignant / Normal).
It was trained across multiple carcinoma types and applies well to cSCC
without tissue-specific adjustments.

Reference: https://zenodo.org/records/17888140
"""

import time
import pandas as pd
import anndata as ad
from scipy.io import mmread
from scipy.sparse import csr_matrix
import os

# =============================================================================
# PATHS
# =============================================================================
INPUT_DIR    = "scMalignantFinder_input"
PRETRAIN_DIR = "pretrained_model"
OUT_CSV      = "scMalignantFinder_results.csv"
OUT_H5AD     = "CSCC_scMalignantFinder.h5ad"

# =============================================================================
# TIMER START
# =============================================================================
t_start = time.time()
from datetime import datetime
print(f"\n[TIMER] Script started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

# =============================================================================
# 1. CHECK INPUT FILES
# =============================================================================
required_files = [
    os.path.join(INPUT_DIR, "matrix.mtx"),
    os.path.join(INPUT_DIR, "features.tsv"),
    os.path.join(INPUT_DIR, "barcodes.tsv"),
    os.path.join(INPUT_DIR, "metadata.csv"),
    os.path.join(PRETRAIN_DIR, "model.joblib"),
    os.path.join(PRETRAIN_DIR, "ordered_feature.tsv"),
]

print("\n=== Checking input files ===")
missing = [f for f in required_files if not os.path.exists(f)]
if missing:
    raise FileNotFoundError(
        f"Missing files:\n" + "\n".join(f"  {f}" for f in missing) +
        "\nRun Script 10A first and download the pre-trained model."
    )
print("  All input files found.")

# =============================================================================
# 2. LOAD COUNT MATRIX AND METADATA
# =============================================================================
print("\n=== Loading count matrix ===")

mat      = mmread(os.path.join(INPUT_DIR, "matrix.mtx")).tocsr()  # genes x cells
genes    = pd.read_csv(os.path.join(INPUT_DIR, "features.tsv"),
                        header=None)[0].astype(str).values
barcodes = pd.read_csv(os.path.join(INPUT_DIR, "barcodes.tsv"),
                        header=None)[0].astype(str).values
meta     = pd.read_csv(os.path.join(INPUT_DIR, "metadata.csv"), index_col=0)

print(f"  Matrix  : {mat.shape[0]} genes x {mat.shape[1]} cells")
print(f"  Metadata: {meta.shape[0]} cells x {meta.shape[1]} columns")

# Build AnnData (cells x genes — AnnData convention)
adata = ad.AnnData(
    X   = csr_matrix(mat.T),
    obs = pd.DataFrame(index=barcodes),
    var = pd.DataFrame(index=genes),
)
adata.obs = adata.obs.join(meta)
adata.var_names_make_unique()

print(f"  AnnData : {adata.n_obs} cells x {adata.n_vars} genes")

# Print metadata summary
print("\n  Metadata columns available:")
for col in adata.obs.columns:
    print(f"    {col}")

if "treatment" in adata.obs.columns:
    print("\n  Treatment distribution:")
    print(adata.obs["treatment"].value_counts().to_string())

if "patient" in adata.obs.columns:
    print("\n  Patient distribution:")
    print(adata.obs["patient"].value_counts().to_string())

# =============================================================================
# 3. RUN scMalignantFinder
# =============================================================================
print("\n=== Running scMalignantFinder ===")
print(f"  Pre-trained model : {PRETRAIN_DIR}/")
print("  norm_type = True  (applies sc.pp.normalize_total(target_sum=1e4))")
print("  Using raw counts — normalisation done internally by scMalignantFinder")

from scMalignantFinder import classifier

model = classifier.scMalignantFinder(
    test_input  = adata,
    pretrain_dir = PRETRAIN_DIR,
    norm_type   = True,   # True = apply normalize_total internally
                           # set False if X is already normalised
    n_thread    = 4,
)

model.load()
result_adata = model.predict()

# =============================================================================
# 4. INSPECT RESULTS
# =============================================================================
print("\n=== scMalignantFinder results ===")
print("\n  Prediction distribution:")
print(result_adata.obs["scMalignantFinder_prediction"].value_counts().to_string())

print("\n  Malignancy probability summary:")
print(result_adata.obs["malignancy_probability"].describe().to_string())

# Cross-reference with treatment (fast/slow)
if "treatment" in result_adata.obs.columns:
    print("\n  scMalignantFinder prediction x Treatment (FMC/SMC):")
    print(pd.crosstab(
        result_adata.obs["treatment"],
        result_adata.obs["scMalignantFinder_prediction"]
    ).to_string())

# Cross-reference with patient
if "patient" in result_adata.obs.columns:
    print("\n  scMalignantFinder prediction x Patient:")
    print(pd.crosstab(
        result_adata.obs["patient"],
        result_adata.obs["scMalignantFinder_prediction"]
    ).to_string())

# Cross-reference with SingleR annotation
CELLTYPE_COL = "singleR_blueprint_main"
if CELLTYPE_COL in result_adata.obs.columns:
    print(f"\n  scMalignantFinder prediction x {CELLTYPE_COL}:")
    print(pd.crosstab(
        result_adata.obs[CELLTYPE_COL],
        result_adata.obs["scMalignantFinder_prediction"]
    ).to_string())

# Malignancy probability by treatment
if "treatment" in result_adata.obs.columns:
    print("\n  Malignancy probability by treatment:")
    print(result_adata.obs.groupby("treatment")["malignancy_probability"]
          .describe().to_string())

# Malignancy probability by patient
if "patient" in result_adata.obs.columns:
    print("\n  Malignancy probability by patient:")
    print(result_adata.obs.groupby("patient")["malignancy_probability"]
          .describe().to_string())

# =============================================================================
# 5. SAVE RESULTS
# =============================================================================
print("\n=== Saving results ===")

# CSV: just prediction + probability (to import in R with AddMetaData)
out_cols = ["scMalignantFinder_prediction", "malignancy_probability"]
result_adata.obs[out_cols].to_csv(OUT_CSV)
print(f"  Saved: {OUT_CSV}")

# Full h5ad with all metadata
result_adata.write(OUT_H5AD)
print(f"  Saved: {OUT_H5AD}")

# =============================================================================
# TIMER END
# =============================================================================
t_elapsed = time.time() - t_start
t_min     = int(t_elapsed // 60)
t_sec     = t_elapsed % 60
print(f"\n[TIMER] Script finished : {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
print(f"[TIMER] Total runtime   : {t_min} min {t_sec:.1f} sec  ({t_elapsed:.1f} sec total)")

print("\n=== Next step ===")
print("  In R, run Script 10C:")
print("    source('10C_CSCC_scMalignantFinder_analysis.R')")
print(f"  Or import manually:")
print(f"    res <- read.csv('{OUT_CSV}', row.names = 1)")
print(f"    sObj <- AddMetaData(sObj, res)")
