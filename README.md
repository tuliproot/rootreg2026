# Plant AI Lab

AI-assisted reanalysis platform for plant single-cell and single-nucleus RNA-seq data.

## Main goal

Reanalyse `.h5ad` and `.rds` files using Scanpy and Seurat, then generate interpretable outputs for manuscript writing.

## First modules

1. h5ad reanalysis using Scanpy
2. RDS reanalysis using Seurat
3. Marker gene summary
4. Cluster annotation support
5. Figure and table export

## Folder structure

- `data/raw/`: input `.h5ad`, `.rds`, count matrices
- `data/processed/`: processed objects
- `outputs/figures/`: UMAP, marker plots, QC plots
- `outputs/tables/`: marker genes, cluster summaries
- `scripts/python/`: Scanpy scripts
- `scripts/R/`: Seurat scripts
- `notebooks/`: interactive analysis notebooks
