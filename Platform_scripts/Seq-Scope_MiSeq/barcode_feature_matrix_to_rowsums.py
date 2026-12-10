import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread
import sys
import os
import glob
import re
import gzip


def open_file(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename, "r")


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
            if len(parts) >= 2 and parts[1].strip():
                genes.append(parts[1].strip())
            else:
                genes.append(parts[0].strip())
    return genes


def find_tissue_file(prefix, input_dir):
    """Search for the *tissuecovered.csv file associated with prefix."""
    gsm_match = re.search(r'(GSM\d+)', prefix)
    gsm_id = gsm_match.group(1) if gsm_match else prefix.split('_')[0]

    search_dirs = [
        "Stats_files",
        os.path.join(input_dir, "Stats_files"),
        os.path.join(input_dir, "..", "Stats_files"),
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG/Stats_files",
        "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG/Stats_files",
        input_dir,
        "."
    ]

    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        cands = [
            os.path.join(sdir, f"{prefix}_rowsums_tissuecovered.csv"),
            os.path.join(sdir, f"{prefix}_tissuecovered.csv"),
            os.path.join(sdir, f"{gsm_id}_rowsums_tissuecovered.csv"),
            os.path.join(sdir, f"{gsm_id}_tissuecovered.csv"),
        ]
        for c in cands:
            if os.path.isfile(c):
                return c
        for f in glob.glob(os.path.join(sdir, f"{prefix}*tissuecovered.csv")):
            if os.path.isfile(f):
                return f
        for f in glob.glob(os.path.join(sdir, f"*{gsm_id}*tissuecovered.csv")):
            if os.path.isfile(f):
                return f
    return None


def load_under_tissue_barcodes(tissue_file):
    """Load barcodes from the first column of the *tissuecovered.csv file."""
    under_tissue = set()
    with open_file(tissue_file) as f:
        header = f.readline()
        if not header:
            return under_tissue
        first_col_name = header.strip().split(',')[0].strip()
        if first_col_name.lower() not in ['barcode', 'bc', 'spot']:
            under_tissue.add(first_col_name)
        for line in f:
            line = line.strip()
            if line:
                bc = line.split(',')[0].strip()
                if bc:
                    under_tissue.add(bc)
    return under_tissue


def process_sample(barcode_file, input_dir):
    base_name = os.path.basename(barcode_file)
    prefix = base_name.replace("_barcode.tsv.gz", "").replace("_barcode.tsv", "")
    sample_dir = os.path.dirname(barcode_file) or input_dir

    features_file = os.path.join(sample_dir, f"{prefix}_features.tsv")
    if not os.path.exists(features_file):
        features_file = os.path.join(sample_dir, f"{prefix}_features.tsv.gz")

    matrix_file = os.path.join(sample_dir, f"{prefix}_matrix.mtx")
    if not os.path.exists(matrix_file):
        matrix_file = os.path.join(sample_dir, f"{prefix}_matrix.mtx.gz")

    missing = [f for f in [barcode_file, features_file, matrix_file] if not os.path.exists(f)]
    if missing:
        print(f"[{prefix}] Skipping — missing files: {missing}", file=sys.stderr)
        return False

    print(f"\n=== Sample: {prefix} ===")
    print("Loading barcodes and genes...")
    barcodes = load_first_column(barcode_file)
    genes = load_gene_identifiers(features_file)
    n_barcodes = len(barcodes)
    n_genes = len(genes)
    print(f"  {n_barcodes:,} barcodes, {n_genes:,} genes")

    # Locate tissue annotation file
    tissue_file = find_tissue_file(prefix, input_dir)
    under_tissue_barcodes = None
    if tissue_file:
        print(f"  Found tissue annotation file: {tissue_file}")
        under_tissue_barcodes = load_under_tissue_barcodes(tissue_file)
        print(f"  Loaded {len(under_tissue_barcodes):,} barcodes under tissue from annotation.")
    else:
        print("  Notice: No *tissuecovered.csv file found. Processing all barcodes.")

    print("Reading matrix (sparse)...")
    mat = mmread(matrix_file).tocsc()  # genes x barcodes

    # Filter barcodes if under-tissue annotation is available
    if under_tissue_barcodes:
        tissue_indices = [
            i for i, bc in enumerate(barcodes)
            if bc in under_tissue_barcodes or bc.split('-')[0] in under_tissue_barcodes
        ]
        if tissue_indices:
            print(f"  Tissue filtering: {len(tissue_indices):,} / {len(barcodes):,} barcodes are under tissue.")
            mat_sub = mat[:, tissue_indices]
            barcodes_sub = [barcodes[i] for i in tissue_indices]
        else:
            print("  Warning: No matching barcodes found in tissue annotation. Proceeding with all barcodes.")
            mat_sub = mat
            barcodes_sub = barcodes
    else:
        mat_sub = mat
        barcodes_sub = barcodes

    print("Computing under-tissue spot stats...")
    total_reads = np.asarray(mat_sub.sum(axis=0)).flatten().astype(np.int64)
    unique_genes = np.diff(mat_sub.indptr)  # nnz per column = unique genes per barcode

    mask = total_reads > 0
    rowsum_df = pd.DataFrame({
        "barcode": np.array(barcodes_sub)[mask],
        "total": total_reads[mask],
        "n": unique_genes[mask]
    })

    print("Computing gene summary under tissue...")
    gene_totals = np.asarray(mat_sub.sum(axis=1)).flatten().astype(np.int64)
    gene_spots = mat_sub.getnnz(axis=1)

    gene_mask = gene_totals > 0
    gene_summary = pd.DataFrame({
        "gene": np.array(genes)[gene_mask],
        "times_detected": gene_totals[gene_mask],
        "n_spots": gene_spots[gene_mask]
    })
    total_genes_detected = len(gene_summary)
    print(f"Total distinct genes detected under tissue: {total_genes_detected:,}")

    # Ensure output directories exist
    os.makedirs("Stats_files", exist_ok=True)
    os.makedirs("Stats_underTissue", exist_ok=True)
    os.makedirs("gene_summary_underTissue", exist_ok=True)

    out_stats_covered = f"Stats_files/{prefix}_rowsums_tissuecovered.csv"
    out_under_tissue = f"Stats_underTissue/{prefix}_stats.csv"
    out_gene_summary = f"gene_summary_underTissue/{prefix}_gene_summary.csv"

    rowsum_df.to_csv(out_stats_covered, index=False)
    rowsum_df.to_csv(out_under_tissue, index=False)
    gene_summary.to_csv(out_gene_summary, index=False)

    print(f"Done! {mask.sum():,} under-tissue spots written to:")
    print(f"  - {out_stats_covered}")
    print(f"  - {out_under_tissue}")
    print(f"Gene summary written to:")
    print(f"  - {out_gene_summary}")
    print(gene_summary.head())
    return True


def main():
    if len(sys.argv) < 2:
        input_args = ["."]
    else:
        input_args = sys.argv[1:]

    all_barcode_files = []
    input_dir = "."

    for arg in input_args:
        arg = arg.rstrip("/\\")
        if os.path.isdir(arg):
            input_dir = arg
            bcs = sorted(glob.glob(os.path.join(arg, "*_barcode.tsv")) + glob.glob(os.path.join(arg, "*_barcode.tsv.gz")))
            all_barcode_files.extend(bcs)
        elif os.path.isfile(arg):
            all_barcode_files.append(arg)
            input_dir = os.path.dirname(arg) or "."
        else:
            cand1 = f"{arg}_barcode.tsv"
            cand2 = f"{arg}_barcode.tsv.gz"
            if os.path.isfile(cand1):
                all_barcode_files.append(cand1)
            elif os.path.isfile(cand2):
                all_barcode_files.append(cand2)
            else:
                print(f"Error: path or prefix not found: {arg}", file=sys.stderr)

    seen = set()
    barcode_files = []
    for f in all_barcode_files:
        if f not in seen:
            seen.add(f)
            barcode_files.append(f)

    if not barcode_files:
        print(f"No *_barcode.tsv[.gz] files found for input(s): {input_args}", file=sys.stderr)
        sys.exit(1)

    print(f"Found {len(barcode_files)} sample(s) to process")

    success_count = 0
    for bf in barcode_files:
        try:
            if process_sample(bf, input_dir):
                success_count += 1
        except Exception as e:
            print(f"Error processing {bf}: {e}", file=sys.stderr)

    print(f"\nAll processed: {success_count}/{len(barcode_files)} succeeded.")


if __name__ == '__main__':
    main()
