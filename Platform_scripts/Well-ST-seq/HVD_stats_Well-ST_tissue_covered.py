"""
count_table_tissue.py — Compute per-spot UMI and gene counts for tissue-covered spots only.

Same as count_table.py, but filters to in_tissue=1 spots using a tissue_positions_list.csv
file. Background spots are skipped during matrix processing (not just filtered at the end),
so memory and runtime are reduced.

Usage:
    # Single sample:
    python HVD_stats_Well-ST_tissue_covered.py <prefix> <tissue_positions_list.csv>

    # All samples in current or specified directory:
    python HVD_stats_Well-ST_tissue_covered.py [base_dir]

Example:
    python HVD_stats_Well-ST_tissue_covered.py GSM8308910_Well-ST-seq_10_2_spatial/GSM8308910_Well-ST-seq_10_2_spatial \
        GSM8308910_Well-ST-seq_10_2_spatial/tissue_positions_list.csv

Expects per sample:
    <prefix>_features.tsv[.gz]     — gene names (first or second column)
    <prefix>_barcodes.tsv[.gz]     — barcode/spot IDs (first column)
    <prefix>_matrix.[mtx|tsv][.gz] — sparse matrix in Matrix Market format (1-indexed)
    <tissue_positions_list.csv>    — columns: barcode, in_tissue, ...
"""
import numpy as np
import pandas as pd
import sys
import os
import glob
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
            parts = line.split('\t') if '\t' in line else line.split()
            if len(parts) >= 2 and parts[1].strip():
                genes.append(parts[1].strip())
            else:
                genes.append(parts[0].strip())
    return genes


def discover_samples(base_dir="."):
    """Discover all Well-ST samples where each sample folder contains its
    matrix/features/barcodes files and tissue_positions_list.csv."""
    samples = []
    if not os.path.exists(base_dir):
        return samples

    ignore_dirs = {
        "Scripts", "Stats_files", "Stats_underTissue", "gene_summary_underTissue",
        "__pycache__", ".git", ".system_generated"
    }

    for entry in sorted(os.listdir(base_dir)):
        if entry in ignore_dirs:
            continue
        dir_path = os.path.join(base_dir, entry)
        if os.path.isdir(dir_path):
            # Locate tissue_positions file
            tp_file = os.path.join(dir_path, "tissue_positions_list.csv")
            if not os.path.exists(tp_file):
                candidates = glob.glob(os.path.join(dir_path, "*tissue_positions*"))
                if candidates:
                    tp_file = candidates[0]
                else:
                    continue

            # Locate matrix file
            mtx_candidates = (
                glob.glob(os.path.join(dir_path, "*_matrix.mtx*")) +
                glob.glob(os.path.join(dir_path, "*_matrix.tsv*"))
            )
            if not mtx_candidates:
                continue

            mtx_file = mtx_candidates[0]
            prefix = mtx_file
            for sfx in ["_matrix.mtx.gz", "_matrix.mtx", "_matrix.tsv.gz", "_matrix.tsv"]:
                if prefix.endswith(sfx):
                    prefix = prefix[:-len(sfx)]
                    break

            samples.append((prefix, tp_file))

    return samples


def process_sample(prefix, positions_file):
    sample_name = os.path.basename(prefix)
    print(f"\n{'='*60}")
    print(f"Processing Well-ST sample: {sample_name}")
    print(f"  Prefix: {prefix}")
    print(f"  Tissue positions: {positions_file}")
    print(f"{'='*60}")

    # Derive file paths from prefix
    features_file = None
    for sfx in ["_features.tsv", "_features.tsv.gz"]:
        cand = f"{prefix}{sfx}"
        if os.path.exists(cand):
            features_file = cand
            break

    barcodes_file = None
    for sfx in ["_barcodes.tsv", "_barcodes.tsv.gz"]:
        cand = f"{prefix}{sfx}"
        if os.path.exists(cand):
            barcodes_file = cand
            break

    matrix_file = None
    for sfx in ["_matrix.mtx", "_matrix.mtx.gz", "_matrix.tsv", "_matrix.tsv.gz"]:
        cand = f"{prefix}{sfx}"
        if os.path.exists(cand):
            matrix_file = cand
            break

    if not features_file or not barcodes_file or not matrix_file:
        print(f"Error: Missing input files for prefix: {prefix}", file=sys.stderr)
        print(f"  features: {features_file}", file=sys.stderr)
        print(f"  barcodes: {barcodes_file}", file=sys.stderr)
        print(f"  matrix:   {matrix_file}", file=sys.stderr)
        return False

    # Determine base directory
    if os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST"):
        base_dir = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST"
    else:
        parent_dir = os.path.dirname(os.path.abspath(prefix))
        grandparent_dir = os.path.dirname(parent_dir)
        if os.path.basename(grandparent_dir) == "Input":
            base_dir = os.path.dirname(grandparent_dir)
        elif os.path.basename(parent_dir) == "Input":
            base_dir = os.path.dirname(parent_dir)
        else:
            base_dir = os.path.dirname(parent_dir)

    stats_under_tissue_dir = os.path.join(base_dir, "Stats_underTissue")
    gene_summary_dir = os.path.join(base_dir, "gene_summary_underTissue")
    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_summary_dir, exist_ok=True)

    try:
        # --- 1. Load barcodes and genes ---
        print("Loading barcodes and genes...")
        genes = load_gene_identifiers(features_file)
        barcodes = load_first_column(barcodes_file)

        n_barcodes = len(barcodes)
        n_genes = len(genes)
        print(f"  {n_barcodes:,} barcodes, {n_genes:,} genes")

        # --- 2. Load tissue positions and build tissue mask ---
        print(f"Loading tissue positions: {positions_file}")
        positions = pd.read_csv(positions_file, header=None,
                                names=['barcode', 'in_tissue', 'array_row', 'array_col',
                                       'pxl_row_in_fullres', 'pxl_col_in_fullres'])
        n_total = len(positions)
        is_in_tissue = positions['in_tissue'].astype(str).str.strip() == '1'
        n_tissue = is_in_tissue.sum()
        n_background = n_total - n_tissue

        print(f"  Total barcodes in positions file: {n_total:,}")
        print(f"  Tissue-covered (in_tissue=1):     {n_tissue:,} ({n_tissue/n_total*100:.1f}%)")
        print(f"  Background (in_tissue=0):         {n_background:,} ({n_background/n_total*100:.1f}%)")

        tissue_barcodes = set(positions.loc[is_in_tissue, 'barcode'].astype(str).str.strip())

        barcode_to_idx = {bc: i for i, bc in enumerate(barcodes)}
        is_tissue = np.zeros(n_barcodes, dtype=bool)
        tissue_matched = 0
        for bc in tissue_barcodes:
            if bc in barcode_to_idx:
                is_tissue[barcode_to_idx[bc]] = True
                tissue_matched += 1

        print(f"  Tissue barcodes matched in matrix: {tissue_matched:,} / {n_tissue:,}")
        if tissue_matched == 0:
            print("Error: no tissue barcodes matched between positions file and barcodes.tsv",
                  file=sys.stderr)
            return False

        # --- 3. Pre-allocate numpy arrays ---
        total_reads = np.zeros(n_barcodes, dtype=np.int64)
        gene_seen = np.zeros((n_barcodes, (n_genes + 7) // 8), dtype=np.uint8)
        gene_totals = np.zeros(n_genes, dtype=np.int64)

        # --- 4. Process matrix (skip non-tissue barcodes) ---
        print("Processing matrix (tissue spots only)...")
        skipped = 0
        with open_file(matrix_file) as f:
            for line in f:
                if not line.startswith("%"):
                    break  # skip header/size line
            for line in f:
                parts = line.split()
                if len(parts) != 3:
                    continue
                i, j, v = int(parts[0]), int(parts[1]), int(parts[2])
                if v <= 0:
                    continue
                gi = i - 1  # gene index
                bi = j - 1  # barcode index

                if bi >= n_barcodes or gi >= n_genes:
                    continue

                if not is_tissue[bi]:
                    skipped += 1
                    continue

                total_reads[bi] += v
                gene_totals[gi] += v
                gene_seen[bi, gi // 8] |= (1 << (7 - (gi % 8)))

        print(f"  Skipped {skipped:,} matrix entries for background spots")

        # --- 5. Compute unique gene counts ---
        print("Computing unique gene counts and spot stats...")
        bits = np.unpackbits(gene_seen, axis=1)[:, :n_genes]
        unique_genes = bits.sum(axis=1).astype(np.int32)
        gene_n_spots = bits.sum(axis=0).astype(np.int32)

        # --- 6. Build spot output ---
        mask = is_tissue & (total_reads > 0)
        rowsum_df = pd.DataFrame({
            "barcode": np.array(barcodes)[mask],
            "total": total_reads[mask],
            "n": unique_genes[mask]
        })

        out_path_under_tissue = os.path.join(stats_under_tissue_dir, f"{sample_name}_stats.csv")
        out_path_under_tissue_alt = os.path.join(stats_under_tissue_dir, f"{sample_name}_tissue_rowsums.csv")

        rowsum_df.to_csv(out_path_under_tissue, index=False)
        rowsum_df.to_csv(out_path_under_tissue_alt, index=False)

        print(f"Done! {mask.sum():,} tissue spots written to:")
        print(f"  - {out_path_under_tissue}")
        print(f"Total reads: {total_reads[mask].sum():,}")

        # --- 7. Build gene summary output ---
        g_mask = gene_totals > 0
        gene_df = pd.DataFrame({
            "gene": np.array(genes)[g_mask],
            "times_detected": gene_totals[g_mask],
            "n_spots": gene_n_spots[g_mask]
        })

        if gene_df["gene"].duplicated().any():
            gene_df = gene_df.groupby("gene", as_index=False).agg({
                "times_detected": "sum",
                "n_spots": "sum"
            })

        gene_df = gene_df.sort_values(by="times_detected", ascending=False).reset_index(drop=True)
        gene_summary_path = os.path.join(gene_summary_dir, f"{sample_name}_gene_summary.csv")
        gene_df.to_csv(gene_summary_path, index=False)

        print(f"Total distinct genes detected under tissue: {len(gene_df):,}")
        print(f"Gene summary saved to: {gene_summary_path}")
        print(gene_df.head())
        return True

    except Exception as e:
        print(f"An error occurred while processing {sample_name}: {e}", file=sys.stderr)
        return False


def main():
    if len(sys.argv) >= 3:
        # Single sample mode: python script.py <prefix> <tissue_positions_list.csv>
        prefix = sys.argv[1]
        positions_file = sys.argv[2]
        success = process_sample(prefix, positions_file)
        if not success:
            sys.exit(1)
    else:
        # Directory / batch mode
        if len(sys.argv) == 2 and os.path.isdir(sys.argv[1]):
            search_dir = sys.argv[1]
        elif os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST"):
            search_dir = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST"
        else:
            search_dir = "."

        print(f"Discovering samples in directory: {search_dir}")
        samples = discover_samples(search_dir)
        if not samples:
            print(f"Error: No valid sample folders with matrix and tissue_positions_list.csv found in '{search_dir}'.", file=sys.stderr)
            print("Usage for single sample: python HVD_stats_Well-ST_tissue_covered.py <prefix> <tissue_positions_list.csv>", file=sys.stderr)
            sys.exit(1)

        print(f"Found {len(samples)} sample(s) to process:")
        for p, tp in samples:
            print(f"  - {os.path.basename(p)}")

        for p, tp in samples:
            process_sample(p, tp)


if __name__ == "__main__":
    main()
