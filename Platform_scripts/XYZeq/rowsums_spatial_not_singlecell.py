#!/usr/bin/env python3
"""
Aggregate XYZeq h5ad data to well-level stats.
Well = everything before the first '.' in the cell barcode (adata.obs_names),
  e.g. "I10.TCAACAGAACCACCGA" -> well "I10"

Output CSV columns: barcode,total,n
  - barcode: well id (e.g. I10)
  - total  : summed UMI counts across all cells in the well
  - n      : number of genes detected in the well (union of nonzero genes
             across all cells in that well - each gene counted once,
             not summed per-cell)

Gene summary CSV columns: gene,times_detected,n_spots
  - gene           : gene symbol / identifier
  - times_detected : total UMI counts for that gene
  - n_spots        : number of distinct wells detecting that gene
"""
import sys
import os
import glob
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse


def process_h5ad(h5ad_filename, base_dir):
    output_basename = os.path.basename(h5ad_filename)
    if output_basename.endswith(".h5ad"):
        output_basename = output_basename[:-len(".h5ad")]

    print(f"\n{'='*60}")
    print(f"Processing XYZeq sample: {output_basename}")
    print(f"  Input: {h5ad_filename}")
    print(f"{'='*60}")

    stats_under_tissue_dir = os.path.join(base_dir, "Stats_underTissue")
    gene_summary_dir = os.path.join(base_dir, "gene_summary_underTissue")

    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_summary_dir, exist_ok=True)

    try:
        print(f"Loading data from {h5ad_filename}...")
        adata = sc.read_h5ad(h5ad_filename)

        X = adata.X
        if not sparse.issparse(X):
            X = sparse.csr_matrix(X)
        else:
            X = X.tocsr()

        n_cells, n_genes = X.shape

        # well = prefix before the first '.' in the barcode
        wells = pd.Series(adata.obs_names).astype(str).str.split(".").str[0]
        unique_wells = sorted(wells.unique())

        print(f"Found {len(unique_wells)} wells across {n_cells:,} cells and {n_genes:,} genes.")

        gene_totals = np.zeros(n_genes, dtype=np.int64)
        gene_n_spots = np.zeros(n_genes, dtype=np.int32)
        records = []

        for well in unique_wells:
            idx = np.where(wells.values == well)[0]
            sub = X[idx, :]                      # cells in this well x genes
            gene_sums = np.asarray(sub.sum(axis=0)).ravel()
            total = float(gene_sums.sum())       # total UMIs in the well
            n_genes_det = int(np.count_nonzero(gene_sums))
            records.append((well, total, n_genes_det))

            # Accumulate gene totals and well detections
            gene_totals += gene_sums.astype(np.int64)
            gene_n_spots += (gene_sums > 0).astype(np.int32)

        well_df = pd.DataFrame(records, columns=["barcode", "total", "n"])
        # Filter for non-zero wells
        well_df_nonzero = well_df[well_df["total"] > 0].copy()

        # Save spot/well metrics
        out_under_tissue = os.path.join(stats_under_tissue_dir, f"{output_basename}_stats.csv")

        well_df_nonzero.to_csv(out_under_tissue, index=False)

        print(f"Spot (well) stats saved to:")
        print(f"  - {out_under_tissue}")
        print(f"  Total wells with counts > 0: {len(well_df_nonzero):,} / {len(well_df):,}")
        print(f"  Total UMIs retained: {well_df_nonzero['total'].sum():,}")
        print(well_df_nonzero.head())

        # Build gene summary output (all wells under tissue)
        g_mask = gene_totals > 0
        gene_df = pd.DataFrame({
            "gene": adata.var_names[g_mask],
            "times_detected": gene_totals[g_mask],
            "n_spots": gene_n_spots[g_mask]
        })

        if gene_df["gene"].duplicated().any():
            gene_df = gene_df.groupby("gene", as_index=False).agg({
                "times_detected": "sum",
                "n_spots": "sum"
            })

        gene_df = gene_df.sort_values(by="times_detected", ascending=False).reset_index(drop=True)
        out_gene_summary = os.path.join(gene_summary_dir, f"{output_basename}_gene_summary.csv")
        gene_df.to_csv(out_gene_summary, index=False)

        print(f"\nTotal distinct genes detected: {len(gene_df):,}")
        print(f"Gene summary saved to: {out_gene_summary}")
        print(gene_df.head())
        return True

    except FileNotFoundError:
        print(f"Error: H5AD file not found at '{h5ad_filename}'", file=sys.stderr)
        return False
    except Exception as e:
        print(f"An error occurred while processing {output_basename}: {e}", file=sys.stderr)
        return False


def main():
    if len(sys.argv) < 2:
        print("Usage: python rowsums_spatial_not_singlecell.py <H5AD_FILENAME_OR_DIR>...", file=sys.stderr)
        sys.exit(1)

    inputs = []
    for arg in sys.argv[1:]:
        if os.path.isdir(arg):
            inputs.extend(sorted(glob.glob(os.path.join(arg, "*.h5ad"))))
        elif os.path.isfile(arg):
            inputs.append(arg)
        else:
            inputs.extend(sorted(glob.glob(arg)))

    if not inputs:
        print(f"Error: No valid H5AD files found.", file=sys.stderr)
        sys.exit(1)

    for h5ad_file in inputs:
        # Determine base directory
        parent_dir = os.path.dirname(os.path.abspath(h5ad_file))
        if os.path.basename(parent_dir) == "Input":
            base_dir = os.path.dirname(parent_dir)
        elif os.path.exists("/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq"):
            base_dir = "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq"
        elif os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq"):
            base_dir = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq"
        else:
            base_dir = "."

        process_h5ad(h5ad_file, base_dir)


if __name__ == "__main__":
    main()