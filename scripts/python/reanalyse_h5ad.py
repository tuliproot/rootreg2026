#!/usr/bin/env python

import argparse
from pathlib import Path

import scanpy as sc
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description="Reanalyse a single-cell/single-nucleus h5ad file using Scanpy.")
    parser.add_argument("--input", required=True, help="Input h5ad file")
    parser.add_argument("--output_dir", default="outputs", help="Output directory")
    parser.add_argument("--cluster_key", default="leiden", help="Cluster key name")
    parser.add_argument("--resolution", type=float, default=0.8, help="Leiden clustering resolution")
    parser.add_argument("--n_top_genes", type=int, default=3000, help="Number of highly variable genes")
    args = parser.parse_args()

    input_path = Path(args.input)
    output_dir = Path(args.output_dir)
    fig_dir = output_dir / "figures"
    table_dir = output_dir / "tables"
    processed_dir = Path("data/processed")

    fig_dir.mkdir(parents=True, exist_ok=True)
    table_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)

    print(f"Reading: {input_path}")
    adata = sc.read_h5ad(input_path)
    print(adata)

    # Basic QC if raw counts are present.
    if "mt" not in adata.var.columns:
        adata.var["mt"] = adata.var_names.str.upper().str.startswith(("MT-", "MT_"))

    try:
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True)
    except Exception:
        print("QC metrics could not be calculated. Continuing.")

    # Keep a copy of raw counts if possible.
    if adata.raw is None:
        adata.raw = adata

    # Standard Scanpy workflow.
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    sc.pp.highly_variable_genes(adata, n_top_genes=args.n_top_genes)
    adata = adata[:, adata.var["highly_variable"]].copy()

    sc.pp.scale(adata, max_value=10)
    sc.tl.pca(adata, svd_solver="arpack")
    sc.pp.neighbors(adata, n_neighbors=15, n_pcs=30)
    sc.tl.umap(adata)
    sc.tl.leiden(adata, resolution=args.resolution, key_added=args.cluster_key)

    sc.tl.rank_genes_groups(adata, groupby=args.cluster_key, method="wilcoxon")

    # Export marker gene table.
    markers = sc.get.rank_genes_groups_df(adata, group=None)
    marker_path = table_dir / "marker_genes_by_cluster.csv"
    markers.to_csv(marker_path, index=False)

    # Export cluster summary.
    cluster_summary = adata.obs[args.cluster_key].value_counts().sort_index().reset_index()
    cluster_summary.columns = ["cluster", "n_cells"]
    cluster_summary.to_csv(table_dir / "cluster_summary.csv", index=False)

    # Save figures.
    sc.settings.figdir = fig_dir
    sc.pl.umap(adata, color=args.cluster_key, save="_clusters.pdf", show=False)

    # Save processed object.
    out_h5ad = processed_dir / f"{input_path.stem}_reanalysed.h5ad"
    adata.write_h5ad(out_h5ad)

    print("Done.")
    print(f"Processed object: {out_h5ad}")
    print(f"Markers: {marker_path}")
    print(f"Figures: {fig_dir}")


if __name__ == "__main__":
    main()
