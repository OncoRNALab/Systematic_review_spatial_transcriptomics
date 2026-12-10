import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread
import sys
import os
import gzip


def open_file(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename, "r")


def find_file(directory, base_names):
    for name in base_names:
        p = os.path.join(directory, name)
        if os.path.exists(p):
            return p
    return None


def load_first_column(filename):
    with open_file(filename) as f:
        return [line.strip().split()[0] for line in f if line.strip()]


def load_gene_identifiers(filename):
    """Load gene identifiers. If multi-column with gene symbol in col 1, prefer symbol;
    otherwise use col 0."""
    genes = []
    with open_file(filename) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) == 1:
                parts = line.split()
            # In 10x features.tsv: col 0 is ID (e.g. ENSMUSG...), col 1 is symbol
            if len(parts) >= 2 and parts[1].strip():
                genes.append(parts[1].strip())
            else:
                genes.append(parts[0].strip())
    return genes


def process_directory(input_dir):
    input_dir = input_dir.rstrip("/\\")
    abs_input = os.path.abspath(input_dir)
    folder_name = os.path.basename(abs_input)

    # Determine Salus root and sample ID
    parent = os.path.dirname(abs_input)
    if os.path.basename(parent) == "Salus":
        salus_root = parent
    elif os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Salus"):
        salus_root = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Salus"
    elif os.path.exists("/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Salus"):
        salus_root = "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Salus"
    else:
        salus_root = parent or "."

    sample_id = folder_name if folder_name not in ["Salus", ""] else "salus_sample"
    print(f"\n--- Processing Salus sample: {sample_id} ({input_dir}) ---")

    barcode_file = find_file(input_dir, ["barcodes.tsv", "barcodes.tsv.gz"])
    features_file = find_file(input_dir, ["features.tsv", "features.tsv.gz", "genes.tsv", "genes.tsv.gz"])
    matrix_file = find_file(input_dir, ["matrix.mtx", "matrix.mtx.gz"])

    missing = []
    if not barcode_file:
        missing.append("barcodes.tsv[.gz]")
    if not features_file:
        missing.append("features.tsv[.gz]")
    if not matrix_file:
        missing.append("matrix.mtx[.gz]")

    if missing:
        print(f"Error: Missing files in {input_dir}: {missing}", file=sys.stderr)
        return False

    print("Loading barcodes and genes...")
    barcodes = load_first_column(barcode_file)
    genes = load_gene_identifiers(features_file)
    n_barcodes = len(barcodes)
    n_genes = len(genes)
    print(f"  {n_barcodes:,} barcodes, {n_genes:,} genes")

    print("Reading matrix (sparse)...")
    mat = mmread(matrix_file).tocsc()  # genes x barcodes

    print("Computing spot statistics...")
    total_reads = np.asarray(mat.sum(axis=0)).flatten().astype(np.int64)
    unique_genes = np.diff(mat.indptr)  # nnz per column = unique genes per barcode

    mask = total_reads > 0
    rowsum_df = pd.DataFrame({
        "barcode": np.array(barcodes)[mask],
        "total": total_reads[mask],
        "n": unique_genes[mask]
    })

    print("Computing gene summary...")
    gene_totals = np.asarray(mat.sum(axis=1)).flatten().astype(np.int64)
    gene_spots = mat.getnnz(axis=1)

    gene_mask = gene_totals > 0
    gene_summary = pd.DataFrame({
        "gene": np.array(genes)[gene_mask],
        "times_detected": gene_totals[gene_mask],
        "n_spots": gene_spots[gene_mask]
    })
    total_genes_detected = len(gene_summary)
    print(f"Total distinct genes detected: {total_genes_detected:,}")

    # Output directories
    stats_hvd_dir = os.path.join(salus_root, "Stats_files_HVD")
    stats_under_tissue_dir = os.path.join(salus_root, "Stats_underTissue")
    gene_summary_dir = os.path.join(salus_root, "gene_summary_underTissue")

    for out_d in [stats_hvd_dir, stats_under_tissue_dir, gene_summary_dir]:
        os.makedirs(out_d, exist_ok=True)

    out_hvd_path = os.path.join(stats_hvd_dir, f"{sample_id}_rowsums.csv")
    out_under_tissue_path = os.path.join(stats_under_tissue_dir, f"{sample_id}_stats.csv")
    gene_summary_path = os.path.join(gene_summary_dir, f"{sample_id}_gene_summary.csv")

    rowsum_df.to_csv(out_hvd_path, index=False)
    rowsum_df.to_csv(out_under_tissue_path, index=False)
    gene_summary.to_csv(gene_summary_path, index=False)

    print(f"Done! {mask.sum():,} spots written to:")
    print(f"  - {out_hvd_path}")
    print(f"  - {out_under_tissue_path}")
    print(f"Gene summary written to:")
    print(f"  - {gene_summary_path}")
    print(gene_summary.head())
    return True


def main():
    if len(sys.argv) < 2:
        print("Usage: python Barcode_features_matrix_to_rowsums.py <directory> [dir2 ...]", file=sys.stderr)
        sys.exit(1)

    success = True
    for input_dir in sys.argv[1:]:
        try:
            if not process_directory(input_dir):
                success = False
        except Exception as e:
            print(f"An error occurred while processing {input_dir}: {e}", file=sys.stderr)
            success = False

    if not success:
        sys.exit(1)


if __name__ == '__main__':
    main()
