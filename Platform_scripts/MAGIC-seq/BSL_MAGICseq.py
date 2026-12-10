import numpy as np
import pandas as pd
from collections import defaultdict
import sys
import os

def load_first_column(filename):
    with open(filename) as f:
        return [line.strip().split()[0] for line in f]

def find_under_tissue_barcodes(prefix, raw_barcodes):
    """
    Locate tissue annotation (H5AD and optional info mapping CSV)
    and extract barcodes under tissue for MAGIC-seq samples.
    """
    try:
        import scanpy as sc
    except ImportError:
        print("Warning: scanpy not installed. Proceeding with all barcodes.", file=sys.stderr)
        return None

    norm_prefix = prefix.rstrip("/")
    parts = norm_prefix.split("/")
    sample_name = parts[-2] if parts[-1] == "raw" and len(parts) >= 2 else parts[-1]
    group_dir = parts[0] if len(parts) >= 2 else "."

    search_dirs = [
        group_dir,
        os.path.join("..", group_dir),
        os.path.join("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/non-filtered-count-tables", group_dir),
        ".",
        ".."
    ]

    h5ad_file = None
    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        cands = [
            os.path.join(sdir, f"adata_{sample_name}.h5ad"),
            os.path.join(sdir, f"{sample_name}.h5ad"),
        ]
        for c in cands:
            if os.path.exists(c):
                h5ad_file = c
                break
        if h5ad_file:
            break

        for root, dirs, files in os.walk(sdir):
            for f in files:
                if f.endswith(".h5ad") and (sample_name in f or f"adata_{sample_name}" in f):
                    h5ad_file = os.path.join(root, f)
                    break
            if h5ad_file:
                break
        if h5ad_file:
            break

    if not h5ad_file:
        print(f"Warning: Could not find H5AD file for sample '{sample_name}'. Proceeding with all barcodes.", file=sys.stderr)
        return None

    print(f"Loading H5AD: {h5ad_file}...")
    ad = sc.read_h5ad(h5ad_file)

    if 'sample' in ad.obs and sample_name in ad.obs['sample'].values:
        ad = ad[ad.obs['sample'] == sample_name]

    if 'in_tissue' not in ad.obs:
        print(f"Warning: 'in_tissue' column not found in {h5ad_file}. Proceeding with all barcodes.", file=sys.stderr)
        return None

    mask_tissue = ad.obs['in_tissue'].astype(str).isin(['1', 'True', 'true', 1, True])
    h5ad_under_tissue_ids = set(ad.obs[mask_tissue].index.astype(str))
    if 'coord' in ad.obs:
        h5ad_under_tissue_ids.update(ad.obs[mask_tissue]['coord'].astype(str))

    # Check if raw_barcodes match H5AD directly (50um adult organ data)
    sample_bcs = set(raw_barcodes[:1000])
    direct_match_count = len(sample_bcs & h5ad_under_tissue_ids)

    if direct_match_count > 0:
        print(f"Direct barcode match: {len(h5ad_under_tissue_ids):,} barcodes with in_tissue == 1 found in H5AD.")
        return h5ad_under_tissue_ids

    # Otherwise, search for info mapping file (e.g. 20um embryo data with seq_ABC mapping)
    print("Searching for info mapping file (coord -> seq_ABC)...")
    info_file = None
    sample_key = sample_name.split('-')[0]
    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        for root, dirs, files in os.walk(sdir):
            for f in files:
                if f.endswith(".csv") and "info" in f.lower() and "barcode" in f.lower():
                    if sample_key in f or sample_key in root:
                        info_file = os.path.join(root, f)
                        break
                    elif info_file is None:
                        info_file = os.path.join(root, f)
            if info_file and sample_key in info_file:
                break
        if info_file and sample_key in info_file:
            break

    if not info_file:
        print(f"Warning: Could not locate info barcode mapping file for {sample_name}. Proceeding with all barcodes.", file=sys.stderr)
        return None

    print(f"Loading mapping from {info_file}...")
    df_info = pd.read_csv(info_file, dtype=str)
    if 'coord' in df_info.columns and 'seq_ABC' in df_info.columns:
        under_tissue_barcodes = set(df_info[df_info['coord'].isin(h5ad_under_tissue_ids)]['seq_ABC'].dropna())
        print(f"Mapped {len(under_tissue_barcodes):,} spatial barcodes (seq_ABC) under tissue.")
        return under_tissue_barcodes
    else:
        print(f"Warning: Required columns 'coord' and 'seq_ABC' not found in {info_file}.", file=sys.stderr)
        return None

if len(sys.argv) < 2:
    print("Usage: python count_table.py <prefix> [current_depth] [target_depth]", file=sys.stderr)
    print("Example: python count_table.py GSM8308910_Well-ST-seq_10_2 5000000 3000000", file=sys.stderr)
    sys.exit(1)

prefix = sys.argv[1]
current_depth = float(sys.argv[2]) if len(sys.argv) > 2 else None
target_depth = float(sys.argv[3]) if len(sys.argv) > 3 else None

if (current_depth is None) != (target_depth is None):
    print("Error: provide both current_depth and target_depth, or neither.", file=sys.stderr)
    sys.exit(1)

do_downsample = current_depth is not None
if do_downsample:
    p = min(1.0, target_depth / current_depth)
    print(f"Downsampling: p={p:.4f} (targeting {target_depth:,.0f} from {current_depth:,.0f} reads)")
else:
    p = 1.0
    print("No downsampling — processing full matrix.")

# Derive file paths from prefix (prefix may contain '/' as a path separator)
features_file = f"{prefix}/features.tsv"
barcodes_file = f"{prefix}/barcodes.tsv"
matrix_file = f"{prefix}/matrix.mtx"

# Flatten any '/' in prefix to '_' so the output stays as a single flat file
# under Stats_files/ rather than requiring nested subdirectories.
prefix_flat = prefix.replace("/", "_")

# Resolve project directories
if os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq"):
    project_root = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq"
elif os.path.exists("../Stats_files") or os.path.exists("../Stats_underTissue"):
    project_root = ".."
else:
    project_root = "."

stats_tissue_dir = os.path.join(project_root, "Stats_underTissue")
stats_raw_dir = os.path.join(project_root, "Stats_files")
gene_out_dir = os.path.join(project_root, "gene_summary_underTissue")

os.makedirs(stats_tissue_dir, exist_ok=True)
os.makedirs(stats_raw_dir, exist_ok=True)
os.makedirs(gene_out_dir, exist_ok=True)

try:
    print("Loading barcodes and genes...")
    genes = load_first_column(features_file)
    barcodes = load_first_column(barcodes_file)

    n_barcodes = len(barcodes)
    n_genes = len(genes)
    n_bytes = (n_genes + 7) // 8
    print(f"  {n_barcodes} barcodes, {n_genes} genes")
    print(f"  gene_seen array: {n_barcodes * n_bytes / 1e9:.2f} GB")

    # Locate tissue annotation and identify barcodes under tissue
    under_tissue_bcs = find_under_tissue_barcodes(prefix, barcodes)
    if under_tissue_bcs:
        is_under_tissue = np.array([
            (bc in under_tissue_bcs or bc.split('-')[0] in under_tissue_bcs)
            for bc in barcodes
        ], dtype=bool)
        n_tissue = is_under_tissue.sum()
        print(f"  Barcodes under tissue: {n_tissue:,} / {n_barcodes:,} ({n_tissue/n_barcodes*100:.1f}%)")
    else:
        is_under_tissue = np.ones(n_barcodes, dtype=bool)

    # Bit-packed presence array (memory-bounded at n_barcodes × ceil(n_genes/8) bytes).
    total_reads = np.zeros(n_barcodes, dtype=np.int64)
    gene_seen = np.zeros((n_barcodes, n_bytes), dtype=np.uint8)
    gene_total_reads = np.zeros(n_genes, dtype=np.int64)
    gene_n_spots = np.zeros(n_genes, dtype=np.int32)

    print("Processing matrix...")
    with open(matrix_file) as f:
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

            if bi >= n_barcodes or not is_under_tissue[bi]:
                continue

            if do_downsample:
                v = int(np.random.binomial(v, p))
                if v == 0:
                    continue

            total_reads[bi] += v
            gene_total_reads[gi] += v

            byte_idx = gi // 8
            bit = np.uint8(1 << (gi % 8))
            if (gene_seen[bi, byte_idx] & bit) == 0:
                gene_n_spots[gi] += 1
                gene_seen[bi, byte_idx] |= bit

    print("Computing unique gene counts (chunked vectorised popcount)...")
    popcount_lut = np.array([bin(b).count('1') for b in range(256)], dtype=np.int32)

    overflow_bits = n_bytes * 8 - n_genes
    last_byte_mask = np.uint8((1 << (8 - overflow_bits)) - 1) if overflow_bits > 0 else None

    CHUNK_SIZE = 10_000
    unique_genes = np.empty(n_barcodes, dtype=np.int32)
    for start in range(0, n_barcodes, CHUNK_SIZE):
        end = min(start + CHUNK_SIZE, n_barcodes)
        chunk = gene_seen[start:end]
        counts = popcount_lut[chunk].sum(axis=1)
        if last_byte_mask is not None:
            counts -= (popcount_lut[chunk[:, -1]] -
                       popcount_lut[chunk[:, -1] & last_byte_mask])
        unique_genes[start:end] = counts
    del gene_seen

    # 1. Build and save spot stats (under tissue)
    mask = (total_reads > 0) & is_under_tissue
    rowsum_df = pd.DataFrame({
        "barcode": np.array(barcodes)[mask],
        "total": total_reads[mask],
        "n": unique_genes[mask]
    })

    if do_downsample:
        out_name = f"{prefix_flat}_rowsums_downsampled_{int(target_depth)}.csv"
    else:
        out_name = f"{prefix_flat}_stats_underTissue.csv"
    out_path = os.path.join(stats_tissue_dir, out_name)
    rowsum_df.to_csv(out_path, index=False)
    # Also save to Stats_files for backwards compatibility
    rowsum_df.to_csv(os.path.join(stats_raw_dir, f"{prefix_flat}_stats.csv"), index=False)

    print(f"Done! {mask.sum():,} under-tissue spots written to {out_path}")
    print(f"Total reads retained under tissue: {total_reads[mask].sum():,}")
    print(rowsum_df.head())

    # 2. Build and save gene summary (under tissue)
    print("\nComputing gene detection summary under tissue...")
    detected_mask = gene_total_reads > 0
    total_genes_detected = int(detected_mask.sum())

    genes_arr = np.array(genes)
    gene_df = pd.DataFrame({
        "gene": genes_arr[detected_mask],
        "times_detected": gene_total_reads[detected_mask],
        "n_spots": gene_n_spots[detected_mask]
    })

    gene_out_path = os.path.join(gene_out_dir, f"{prefix_flat}_gene_summary.csv")
    gene_df.to_csv(gene_out_path, index=False)

    print(f"Total different genes detected under tissue: {total_genes_detected:,} (out of {n_genes:,} total genes)")
    print(f"Success! Gene summary saved to: {gene_out_path}")
    print(gene_df.head())

except FileNotFoundError as e:
    print(f"Error: file not found — {e}", file=sys.stderr)
    sys.exit(1)
except Exception as e:
    print(f"An error occurred: {e}", file=sys.stderr)
    sys.exit(1)
