"""
extract_rowsums_from_h5ad.py — Extract per-spot UMIs and gene detection summary directly from .h5ad.

Usage:
    python extract_rowsums_from_h5ad.py <h5ad_file_or_prefix>
"""
import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse
import os
import re
import sys

# 1. Resolve h5ad path (same logic as the filter script)
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <h5ad_file_or_prefix>", file=sys.stderr)
    sys.exit(1)

h5ad_arg = sys.argv[1]
h5ad_dir = "h5ad_files"
if os.path.exists(h5ad_arg):
    h5ad_path = h5ad_arg
else:
    candidate = os.path.join(h5ad_dir, h5ad_arg)
    if os.path.exists(candidate):
        h5ad_path = candidate
    elif not h5ad_arg.endswith(".h5ad") and os.path.exists(candidate + ".h5ad"):
        h5ad_path = candidate + ".h5ad"
    else:
        matches = [os.path.join(h5ad_dir, f) for f in os.listdir(h5ad_dir)
                   if f.startswith(h5ad_arg) and f.endswith(".h5ad")]
        if not matches:
            print(f"Error: Could not find .h5ad matching '{h5ad_arg}'", file=sys.stderr)
            sys.exit(1)
        h5ad_path = matches[0]

# 2. Extract sample ID
base_name = os.path.basename(h5ad_path)
sample_id = re.split(r'_?[Aa]nnotated\.h5ad$', base_name)[0]
if not sample_id:
    sample_id = base_name.replace(".h5ad", "")

print(f"Reading {h5ad_path}...")
adata = sc.read_h5ad(h5ad_path)

# 3. Get or compute rowsums (per-spot stats)
X = adata.X
is_sparse = sparse.issparse(X)

# Some h5ad files have QC metrics in obs; others don't.
# Compute from the count matrix if missing — WITHOUT densifying the sparse matrix.
has_total_counts = "total_counts" in adata.obs.columns
has_n_genes = "n_genes_by_counts" in adata.obs.columns

if has_total_counts and has_n_genes:
    print("  Using existing QC metrics from obs...")
    total_counts = adata.obs["total_counts"]
    n_genes = adata.obs["n_genes_by_counts"]
else:
    missing = []
    if not has_total_counts:
        missing.append("total_counts")
    if not has_n_genes:
        missing.append("n_genes_by_counts")
    print(f"  QC metrics missing ({', '.join(missing)}) — computing from count matrix...")

    if not has_total_counts:
        if is_sparse:
            # sum(axis=1) on sparse: returns (n_spots, 1) matrix — tiny, no densification
            total_counts = pd.Series(np.asarray(X.sum(axis=1)).ravel(), index=adata.obs.index)
        else:
            total_counts = pd.Series(X.sum(axis=1), index=adata.obs.index)

    if not has_n_genes:
        if is_sparse:
            # getnnz(axis=1): counts non-zero entries per row — O(1) per row, no densification
            n_genes = pd.Series(X.getnnz(axis=1), index=adata.obs.index)
        else:
            n_genes = pd.Series((X > 0).sum(axis=1), index=adata.obs.index)

# Handle NaN values: fill with 0 before int conversion
n_nan_counts = total_counts.isna().sum()
n_nan_genes = n_genes.isna().sum()
if n_nan_counts > 0 or n_nan_genes > 0:
    print(f"  Warning: {n_nan_counts} NaN in total_counts, {n_nan_genes} NaN in n_genes_by_counts — filling with 0")

rowsum_df = pd.DataFrame({
    "barcode": adata.obs.index.astype(str),
    "total": total_counts.fillna(0).astype(int),
    "n": n_genes.fillna(0).astype(int)
}).reset_index(drop=True)

# 4. Save spot stats
out_dir = "Stats_underTissue"
os.makedirs(out_dir, exist_ok=True)
out_path = os.path.join(out_dir, f"{sample_id}_stats.csv")
rowsum_df.to_csv(out_path, index=False)

print(f"Done! {len(rowsum_df)} spots written to {out_path}")
print(f"Total UMIs: {rowsum_df['total'].sum():,}")
print(rowsum_df.head())

# 5. Compute and save gene summary (detected genes & detection frequency under tissue)
print("\nComputing gene detection summary under tissue...")
if is_sparse:
    # sum(axis=0): total counts / UMIs per gene without densifying
    gene_total_counts = np.asarray(X.sum(axis=0)).ravel()
    # getnnz(axis=0): count of spots where each gene is detected without densifying
    gene_n_spots = np.asarray(X.getnnz(axis=0)).ravel()
else:
    gene_total_counts = np.asarray(X.sum(axis=0)).ravel()
    gene_n_spots = np.asarray((X > 0).sum(axis=0)).ravel()

gene_total_counts = np.nan_to_num(gene_total_counts, nan=0.0)
gene_n_spots = np.nan_to_num(gene_n_spots, nan=0.0)

# Identify detected genes (genes detected at least once, count > 0)
detected_mask = gene_total_counts > 0
total_genes_detected = int(detected_mask.sum())

gene_df = pd.DataFrame({
    "gene": adata.var_names[detected_mask].astype(str),
    "times_detected": gene_total_counts[detected_mask].astype(int),
    "n_spots": gene_n_spots[detected_mask].astype(int)
}).reset_index(drop=True)

gene_out_dir = "gene_summary_underTissue"
os.makedirs(gene_out_dir, exist_ok=True)
gene_out_path = os.path.join(gene_out_dir, f"{sample_id}_gene_summary.csv")
gene_df.to_csv(gene_out_path, index=False)

print(f"Total different genes detected: {total_genes_detected:,} (out of {adata.n_vars:,} total genes)")
print(f"Done! {len(gene_df):,} detected genes written to {gene_out_path}")
print(gene_df.head())
