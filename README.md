#!/usr/bin/env Rscript
# scRNA_analysis.R
# End-to-end scRNA-seq analysis with Seurat, GSVA, and Random Forest
# for spermatogonial stem cells (SSC) vs spermatids.

# --------------------------
# 1. Load packages
# --------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(GSVA)
  library(GSEABase)
  library(randomForest)
  library(pROC)
})

set.seed(1234)

# --------------------------
# 2. Input paths (edit these for your data)
# --------------------------
counts_file   <- "data/counts_matrix.tsv.gz"  # genes x cells
metadata_file <- "data/metadata.tsv"         # cell_id, cell_type, etc.
geneset_file  <- "data/pathways.gmt"         # optional, for GSVA
output_dir    <- "results"

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

# --------------------------
# 3. Load data
# --------------------------
message("Loading count matrix...")
counts <- read.table(counts_file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
message("Loading metadata...")
meta   <- read.table(metadata_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Ensure that column names (cells) match metadata
common_cells <- intersect(colnames(counts), meta$cell_id)
counts <- counts[, common_cells]
meta   <- meta[match(common_cells, meta$cell_id), ]

# --------------------------
# 4. Create Seurat object
# --------------------------
sce <- CreateSeuratObject(counts = counts, meta.data = meta)

# Basic QC filters (tune thresholds for your dataset)
sce[["percent.mt"]] <- PercentageFeatureSet(sce, pattern = "^MT-")

sce <- subset(
  sce,
  subset = nFeature_RNA > 200 &
           nFeature_RNA < 6000 &
           percent.mt < 20
)

# --------------------------
# 5. Normalization & clustering
# --------------------------
sce <- NormalizeData(sce)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)
sce <- ScaleData(sce)
sce <- RunPCA(sce, npcs = 30)
sce <- FindNeighbors(sce, dims = 1:20)
sce <- FindClusters(sce, resolution = 0.5)
sce <- RunUMAP(sce, dims = 1:20)

# --------------------------
# 6. UMAP plot with clusters
# --------------------------
p_umap <- DimPlot(sce, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  ggtitle("UMAP of all cells (Seurat clusters)")
ggsave(file.path(output_dir, "UMAP_clusters.png"), p_umap, width = 7, height = 6, dpi = 300)

# --------------------------
# 7. Feature plots for key markers
# --------------------------
markers_of_interest <- c("VIM", "POU5F1", "SOX2", "KLF4", "DAZL")

for (g in markers_of_interest) {
  if (g %in% rownames(sce)) {
    p <- FeaturePlot(sce, features = g, reduction = "umap") +
      ggtitle(paste("Expression of", g))
    ggsave(file.path(output_dir, paste0("UMAP_", g, ".png")), p, width = 6, height = 5, dpi = 300)
  } else {
    message("Gene not found in dataset: ", g)
  }
}

# --------------------------
# 8. GSVA pathway activity (optional)
# --------------------------
if (file.exists(geneset_file)) {
  message("Running GSVA...")
  genesets <- getGmt(geneset_file)
  # Expression matrix for GSVA (genes x cells, non-log)
  expr_mat <- as.matrix(sce@assays$RNA@data) # log-normalized
  # For GSVA, often use non-log; here we can exponentiate if needed
  # expr_mat_raw <- 2^expr_mat - 1
  gsva_res <- gsva(expr = expr_mat, gset.idx.list = genesets, method = "gsva")
  
  # Save GSVA scores
  saveRDS(gsva_res, file.path(output_dir, "GSVA_scores.rds"))
}

# --------------------------
# 9. Prepare data for ML (SSC vs spermatid classification)
# --------------------------
# We assume metadata has a "cell_type" column with labels like "SSC", "Spermatid"
if (!"cell_type" %in% colnames(sce@meta.data)) {
  stop("Metadata must contain a 'cell_type' column for ML classification.")
}

# Keep only SSC and spermatid for binary classification
sce_sub <- subset(sce, subset = cell_type %in% c("SSC", "Spermatid"))

# Extract expression matrix (e.g. highly variable genes)
hvgs <- VariableFeatures(sce_sub)
expr_ml <- t(as.matrix(sce_sub@assays$RNA@data[hvgs, ]))  # cells x genes
labels  <- sce_sub@meta.data$cell_type

# --------------------------
# 10. Train/test split
# --------------------------
set.seed(1234)
train_idx <- sample(seq_len(nrow(expr_ml)), size = floor(0.7 * nrow(expr_ml)))
x_train <- expr_ml[train_idx, ]
y_train <- factor(labels[train_idx])
x_test  <- expr_ml[-train_idx, ]
y_test  <- factor(labels[-train_idx])

# --------------------------
# 11. Random Forest classifier
# --------------------------
message("Training Random Forest classifier...")
rf_model <- randomForest(
  x = x_train,
  y = y_train,
  ntree = 500,
  importance = TRUE
)

saveRDS(rf_model, file.path(output_dir, "RF_model_SSC_vs_Spermatid.rds"))

# Predict on test set
rf_probs <- predict(rf_model, x_test, type = "prob")
rf_pred  <- predict(rf_model, x_test, type = "response")

# --------------------------
# 12. Performance metrics
# --------------------------
conf_mat <- table(Predicted = rf_pred, True = y_test)
print(conf_mat)

# Binary AUC (assuming 2 classes)
if (length(levels(y_test)) == 2) {
  pos_class <- levels(y_test)[2]
  roc_obj <- roc(response = y_test, predictor = rf_probs[, pos_class])
  auc_val <- auc(roc_obj)
  message("AUC (Random Forest, SSC vs Spermatid): ", round(auc_val, 3))
  
  png(file.path(output_dir, "RF_ROC_SSC_vs_Spermatid.png"), width = 800, height = 600)
  plot(roc_obj, main = "ROC Curve – Random Forest (SSC vs Spermatid)")
  dev.off()
}

# --------------------------
# 13. Feature importance
# --------------------------
imp <- importance(rf_model)
imp_df <- data.frame(
  gene = rownames(imp),
  MeanDecreaseGini = imp[, "MeanDecreaseGini"],
  stringsAsFactors = FALSE
) %>%
  arrange(desc(MeanDecreaseGini))

write.table(
  imp_df,
  file = file.path(output_dir, "RF_feature_importance.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Highlight key genes of interest
imp_key <- imp_df[imp_df$gene %in% markers_of_interest, ]
print(imp_key)

message("Analysis completed. Results saved in: ", output_dir)
3. Python code – Scanpy + ML + (optional) spatial
Save as: python/ml_spatial_analysis.py

This script:

Uses scanpy for scRNA

Trains a RandomForestClassifier

Plots UMAP, ROC, and feature importance

Shows how to load Visium spatial data (optional block)

#!/usr/bin/env python
# ml_spatial_analysis.py
# Single-cell analysis and machine learning (Python / Scanpy / scikit-learn)
# with optional spatial transcriptomics integration.

import os
import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve, confusion_matrix, classification_report
from sklearn.model_selection import train_test_split

# --------------------------
# 1. Paths (edit for your repo)
# --------------------------
adata_file = "data/scRNA.h5ad"         # processed AnnData object
spatial_dir = "data/spatial/"          # Visium-style folder (optional)
output_dir = "results/python"

os.makedirs(output_dir, exist_ok=True)

# --------------------------
# 2. Load scRNA data
# --------------------------
print("Loading AnnData...")
adata = sc.read_h5ad(adata_file)

# Expect adata.obs to contain a "cell_type" column with SSC / Spermatid labels
if "cell_type" not in adata.obs:
    raise ValueError("adata.obs must contain a 'cell_type' column for ML.")

# Basic preprocessing (if not already done)
if "X_pca" not in adata.obsm_keys():
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=2000, subset=True)
    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, n_comps=30)
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20)
    sc.tl.umap(adata)

# --------------------------
# 3. UMAP plot
# --------------------------
sc.pl.umap(
    adata,
    color=["cell_type", "VIM", "POU5F1", "SOX2", "KLF4", "DAZL"],
    wspace=0.4,
    save="_celltype_markers.png"
)
# This saves to `figures` directory under scanpy default. Move if needed.

# --------------------------
# 4. Prepare data for ML (SSC vs Spermatid)
# --------------------------
ct = adata.obs["cell_type"].astype(str)
mask = ct.isin(["SSC", "Spermatid"])
adata_ml = adata[mask].copy()

X = adata_ml.X
y = adata_ml.obs["cell_type"].astype(str).values

# Train-test split
X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=0.3, random_state=42, stratify=y
)

# --------------------------
# 5. Random Forest classifier
# --------------------------
rf = RandomForestClassifier(
    n_estimators=500,
    max_depth=None,
    random_state=42,
    n_jobs=-1
)

print("Training Random Forest...")
rf.fit(X_train, y_train)

y_prob = rf.predict_proba(X_test)
y_pred = rf.predict(X_test)

# --------------------------
# 6. Performance metrics
# --------------------------
print("Confusion matrix:")
print(confusion_matrix(y_test, y_pred))
print("Classification report:")
print(classification_report(y_test, y_pred))

# AUC (binary)
classes = np.unique(y_test)
if len(classes) == 2:
    # assume second class is positive
    pos_class = classes[1]
    pos_idx = list(rf.classes_).index(pos_class)
    auc_val = roc_auc_score((y_test == pos_class).astype(int), y_prob[:, pos_idx])
    print(f"AUC (Random Forest, SSC vs Spermatid): {auc_val:.3f}")

    fpr, tpr, _ = roc_curve((y_test == pos_class).astype(int), y_prob[:, pos_idx])
    plt.figure()
    plt.plot(fpr, tpr, label=f"RF (AUC = {auc_val:.3f})")
    plt.plot([0, 1], [0, 1], linestyle="--", color="grey")
    plt.xlabel("False Positive Rate")
    plt.ylabel("True Positive Rate")
    plt.title("ROC – Random Forest (SSC vs Spermatid)")
    plt.legend(loc="lower right")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, "RF_ROC_SSC_vs_Spermatid.png"), dpi=300)
    plt.close()

# --------------------------
# 7. Feature importance
# --------------------------
if hasattr(rf, "feature_importances_"):
    import pandas as pd

    imp = pd.DataFrame({
        "feature": adata_ml.var_names,
        "importance": rf.feature_importances_
    }).sort_values("importance", ascending=False)

    imp.to_csv(os.path.join(output_dir, "RF_feature_importance.tsv"), sep="\t", index=False)

    # Highlight genes of interest
    genes_of_interest = ["VIM", "POU5F1", "SOX2", "KLF4", "DAZL"]
    imp_interest = imp[imp["feature"].isin(genes_of_interest)]
    print("\nFeature importance for key genes:")
    print(imp_interest)

# --------------------------
# 8. Optional: Load spatial transcriptomics (Visium) and plot VIM/DAZL
# --------------------------
if os.path.isdir(spatial_dir):
    print("Loading spatial data...")
    adata_sp = sc.read_visium(spatial_dir)
    sc.pp.normalize_total(adata_sp, target_sum=1e4)
    sc.pp.log1p(adata_sp)

    # Plot spatial expression of VIM and DAZL
    for gene in ["VIM", "DAZL"]:
        if gene in adata_sp.var_names:
            sc.pl.spatial(
                adata_sp,
                color=gene,
                cmap="viridis",
                save=f"_{gene}.png"
            )
        else:
            print(f"Gene {gene} not found in spatial dataset.")

print("Python analysis completed. Outputs written to:", output_dir)
