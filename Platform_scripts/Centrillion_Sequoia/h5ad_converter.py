import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse
import sys
import os
import glob
import re


def find_inflection_file(prefix, base_dir="."):
    """Locate the *INFLECTION*.csv filter file for a sample."""
    gsm_match = re.search(r'(GSM\d+)', prefix)
    gsm_id = gsm_match.group(1) if gsm_match else prefix.split('_')[0]

    search_dirs = [
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/filter/Output_inflection",
        "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/filter/Output_inflection",
        os.path.join(base_dir, "filter", "Output_inflection"),
        os.path.join(base_dir, "..", "filter", "Output_inflection"),
        "filter/Output_inflection",
        base_dir,
        "."
    ]

    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        cands = [
            os.path.join(sdir, f"filtered_{prefix}_stats_INFLECTION.csv"),
            os.path.join(sdir, f"filtered_{prefix}_INFLECTION.csv"),
            os.path.join(sdir, f"{prefix}_stats_INFLECTION.csv"),
            os.path.join(sdir, f"filtered_{gsm_id}_stats_INFLECTION.csv"),
        ]
        for c in cands:
            if os.path.isfile(c):
                return c
        for f in glob.glob(os.path.join(sdir, f"*{prefix}*INFLECTION*.csv")):
            if os.path.isfile(f):
                return f
        for f in glob.glob(os.path.join(sdir, f"*{gsm_id}*INFLECTION*.csv")):
            if os.path.isfile(f):
                return f
    return None


def load_under_tissue_barcodes(filter_file):
    """Load barcodes from the first column of the inflection filter file."""
    under_tissue = set()
    with open(filter_file, "r") as f:
        header = f.readline()
        if not header:
            return under_tissue
        first_val = header.strip().split(",")[0].strip()
        if first_val.lower() not in ["barcode", "bc", "spot"]:
            under_tissue.add(first_val)
        for line in f:
            line = line.strip()
            if line:
                bc = line.split(",")[0].strip()
                if bc:
                    under_tissue.add(bc)
    return under_tissue


def process_h5ad(h5ad_filename):
    if h5ad_filename.endswith('.h5ad'):
        output_basename = os.path.basename(h5ad_filename[:-5])
    else:
        output_basename = os.path.basename(h5ad_filename)

    print(f"\n--- Processing: {output_basename} ---")
    try:
        print(f"Loading data from {h5ad_filename}...")
        adata = sc.read_h5ad(h5ad_filename)

        # Extract spatial coordinates from adata.obs
        if 'array_col' in adata.obs and 'array_row' in adata.obs:
            array_col = adata.obs['array_col'].values
            array_row = adata.obs['array_row'].values
            print(f"Found spatial coordinates: array_col ({array_col.min()}-{array_col.max()}), "
                  f"array_row ({array_row.min()}-{array_row.max()})")
        else:
            coord_cols = [c for c in adata.obs.columns if 'col' in c.lower() or 'row' in c.lower()
                          or 'x' in c.lower() or 'y' in c.lower()]
            if coord_cols:
                print(f"Warning: 'array_col'/'array_row' not found. Using {coord_cols[0]}, {coord_cols[1]}")
                array_col = adata.obs[coord_cols[0]].values
                array_row = adata.obs[coord_cols[1]].values
            else:
                print("Error: no spatial coordinate columns found in adata.obs.", file=sys.stderr)
                return False

        # Create barcode as col_row
        barcodes = [f"{c}_{r}" for c, r in zip(array_col, array_row)]
        n_total_spots = len(barcodes)

        # Look up inflection under-tissue filter file
        filter_file = find_inflection_file(output_basename, os.path.dirname(h5ad_filename) or ".")
        if filter_file:
            print(f"Found inflection filter file: {filter_file}")
            under_tissue_barcodes = load_under_tissue_barcodes(filter_file)
            print(f"Loaded {len(under_tissue_barcodes):,} barcodes under tissue from filter.")
            is_under_tissue = np.fromiter((b in under_tissue_barcodes for b in barcodes), dtype=bool, count=n_total_spots)
            n_kept = is_under_tissue.sum()
            print(f"Retained {n_kept:,} / {n_total_spots:,} spots under tissue.")
            adata_sub = adata[is_under_tissue, :]
            barcodes_sub = np.array(barcodes)[is_under_tissue]
        else:
            print("Notice: No inflection filter file found. Treating all spots as under tissue.")
            adata_sub = adata
            barcodes_sub = np.array(barcodes)

        # Compute spot stats
        row_sums = np.array(adata_sub.X.sum(axis=1)).ravel()
        if sparse.issparse(adata_sub.X):
            nonzero_counts = adata_sub.X.getnnz(axis=1)
        else:
            nonzero_counts = np.count_nonzero(adata_sub.X, axis=1)

        mask = row_sums > 0
        spot_df = pd.DataFrame({
            "barcode": barcodes_sub[mask],
            "total": row_sums[mask],
            "n": nonzero_counts[mask]
        })

        # Compute distinct gene summary under tissue
        gene_totals = np.array(adata_sub.X.sum(axis=0)).ravel().astype(np.int64)
        if sparse.issparse(adata_sub.X):
            gene_spots = adata_sub.X.getnnz(axis=0)
        else:
            gene_spots = np.count_nonzero(adata_sub.X, axis=0)

        # Determine gene identifiers
        if 'gene_name' in adata_sub.var:
            genes = adata_sub.var['gene_name'].values
        elif 'gene_symbol' in adata_sub.var:
            genes = adata_sub.var['gene_symbol'].values
        else:
            genes = np.array(adata_sub.var_names)

        g_mask = gene_totals > 0
        gene_df = pd.DataFrame({
            "gene": genes[g_mask],
            "times_detected": gene_totals[g_mask],
            "n_spots": gene_spots[g_mask]
        })
        total_genes_detected = len(gene_df)

        # Output directories
        os.makedirs("Stats_underTissue", exist_ok=True)
        os.makedirs("gene_summary_underTissue", exist_ok=True)

        stats_under_tissue = f"Stats_underTissue/{output_basename}_stats.csv"
        gene_output = f"gene_summary_underTissue/{output_basename}_gene_summary.csv"

        spot_df.to_csv(stats_under_tissue, index=False)
        gene_df.to_csv(gene_output, index=False)

        print(f"Done! Spot stats ({len(spot_df):,} spots) saved to:")
        print(f"  - {stats_under_tissue}")
        print(f"Gene summary ({total_genes_detected:,} distinct genes) saved to:")
        print(f"  - {gene_output}")
        print(gene_df.head())
        return True

    except Exception as e:
        print(f"Error processing {output_basename}: {e}", file=sys.stderr)
        return False


def main():
    if len(sys.argv) < 2:
        print("Usage: python h5ad_converter.py <file.h5ad> [file2.h5ad ...]", file=sys.stderr)
        sys.exit(1)

    for file_arg in sys.argv[1:]:
        if os.path.exists(file_arg):
            process_h5ad(file_arg)
        else:
            print(f"Error: file not found: {file_arg}", file=sys.stderr)


if __name__ == "__main__":
    main()