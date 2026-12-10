import scanpy as sc
import numpy as np
import pandas as pd
from scipy import sparse
import sys
import os
import glob


def load_under_tissue_barcodes(filter_file):
    """Load barcodes from the first column of the filter CSV."""
    barcodes = set()
    with open(filter_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            sep = "," if "," in line else ("\t" if "\t" in line else None)
            col0 = line.split(sep)[0].strip() if sep else line.split()[0].strip()
            if col0.lower() == "barcode":
                continue
            barcodes.add(col0)
    return barcodes


def find_filter_file(basename, filter_dir):
    """Locate the manual filter file for a given sample basename."""
    if not os.path.exists(filter_dir):
        return None

    # 1. Exact match candidates
    exact_candidates = [
        os.path.join(filter_dir, f"{basename}_rowsums_nonzero_filtered.csv"),
        os.path.join(filter_dir, f"{basename}_filtered.csv"),
        os.path.join(filter_dir, f"{basename}.csv"),
    ]
    for cand in exact_candidates:
        if os.path.exists(cand):
            return cand

    # 2. Glob match by full basename
    matches = glob.glob(os.path.join(filter_dir, f"*{basename}*"))
    if matches:
        return matches[0]

    # 3. Match by GSM identifier (e.g. GSM6320933)
    gsm_id = basename.split("_")[0]
    if gsm_id.startswith("GSM"):
        matches = glob.glob(os.path.join(filter_dir, f"*{gsm_id}*"))
        if matches:
            return matches[0]

    return None


def process_h5ad(h5ad_filename, filter_dir, base_dir):
    basename = os.path.basename(h5ad_filename)
    if basename.endswith(".h5ad"):
        basename = basename[:-len(".h5ad")]

    print(f"\n{'='*60}")
    print(f"Processing xDBiT sample: {basename}")
    print(f"  Input: {h5ad_filename}")
    print(f"{'='*60}")

    stats_under_tissue_dir = os.path.join(base_dir, "Stats_underTissue")
    gene_summary_dir = os.path.join(base_dir, "gene_summary_underTissue")

    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_summary_dir, exist_ok=True)

    try:
        print(f"Loading AnnData from {h5ad_filename}...")
        adata = sc.read_h5ad(h5ad_filename)
        n_orig_spots, n_genes = adata.shape
        print(f"  Loaded matrix: {n_orig_spots:,} spots x {n_genes:,} genes")

        # Locate manual filter file
        filter_file = find_filter_file(basename, filter_dir)
        if filter_file and os.path.exists(filter_file):
            print(f"Applying manual tissue filter from: {os.path.basename(filter_file)}")
            tissue_barcodes = load_under_tissue_barcodes(filter_file)
            print(f"  Found {len(tissue_barcodes):,} under-tissue barcodes in filter file")

            obs_mask = adata.obs_names.isin(tissue_barcodes)
            n_matched = int(obs_mask.sum())
            print(f"  Matched under-tissue spots in matrix: {n_matched:,} / {len(tissue_barcodes):,}")

            if n_matched == 0:
                print(f"Warning: No barcodes matched between filter file and adata.obs_names!", file=sys.stderr)
            else:
                adata = adata[obs_mask].copy()
        else:
            print(f"Warning: No manual filter file found in '{filter_dir}' for sample '{basename}'. Treating all barcodes as under tissue.")

        # Compute spot stats (under tissue)
        print("Computing spot statistics...")
        row_sums = np.array(adata.X.sum(axis=1)).ravel()
        if sparse.issparse(adata.X):
            nonzero_counts = adata.X.getnnz(axis=1)
        else:
            nonzero_counts = np.count_nonzero(adata.X, axis=1)

        mask = row_sums > 0
        spot_df = pd.DataFrame({
            "barcode": adata.obs_names[mask],
            "total": row_sums[mask],
            "n": nonzero_counts[mask]
        })

        out_under_tissue = os.path.join(stats_under_tissue_dir, f"{basename}_stats.csv")

        spot_df.to_csv(out_under_tissue, index=False)

        print(f"Spot stats saved to:")
        print(f"  - {out_under_tissue}")
        print(f"  Total non-zero spots retained: {len(spot_df):,}")
        print(f"  Total reads retained: {spot_df['total'].sum():,}")

        # Compute gene summary (under tissue)
        print("Computing gene summary under tissue...")
        gene_totals = np.array(adata.X.sum(axis=0)).ravel()
        if sparse.issparse(adata.X):
            gene_n_spots = adata.X.getnnz(axis=0)
        else:
            gene_n_spots = np.count_nonzero(adata.X, axis=0)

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
        out_gene_summary = os.path.join(gene_summary_dir, f"{basename}_gene_summary.csv")
        gene_df.to_csv(out_gene_summary, index=False)

        print(f"Total distinct genes detected under tissue: {len(gene_df):,}")
        print(f"Gene summary saved to: {out_gene_summary}")
        print(gene_df.head())
        return True

    except FileNotFoundError:
        print(f"Error: H5AD file not found at '{h5ad_filename}'", file=sys.stderr)
        return False
    except Exception as e:
        print(f"An error occurred while processing {basename}: {e}", file=sys.stderr)
        return False


def main():
    # Resolve base project directory
    if os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT"):
        project_root = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT"
    else:
        project_root = "."

    filter_dir = os.path.join(project_root, "filter", "manual_filter")

    # Discover files to process
    if len(sys.argv) > 1:
        inputs = []
        for arg in sys.argv[1:]:
            if os.path.isdir(arg):
                h5ad_in_dir = sorted(glob.glob(os.path.join(arg, "*.h5ad")))
                inputs.extend(h5ad_in_dir)
            elif os.path.isfile(arg):
                inputs.append(arg)
            else:
                matches = sorted(glob.glob(arg))
                inputs.extend(matches)
    else:
        # Default scan
        inputs = sorted(glob.glob(os.path.join(project_root, "Input", "*.h5ad")))
        if not inputs:
            inputs = sorted(glob.glob(os.path.join(project_root, "*.h5ad")))

    if not inputs:
        print("Usage: python h5ad_converter_JAN.py <H5AD_FILENAME_OR_DIR>...", file=sys.stderr)
        sys.exit(1)

    print(f"Found {len(inputs)} H5AD file(s) to process:")
    for inp in inputs:
        print(f"  - {inp}")

    for inp in inputs:
        process_h5ad(inp, filter_dir, project_root)


if __name__ == "__main__":
    main()