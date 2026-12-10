import numpy as np
import pandas as pd
import sys
import os

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(line_buffering=True)

print("Script successfully called", flush=True)

# Mapping from orig.ident (in meta_data.csv and paper Table_S2) to GEO GSM sample identifiers
ORIG_IDENT_TO_GSM = {
    # Female Young 1
    "FY1_2": "GSM8341555",  # Section 1
    "FY1_3": "GSM8341556",  # Section 2
    "FY1_4": "GSM8341557",  # Section 3_1
    "FY1_5": "GSM8341558",  # Section 3_2

    # Female Young 2
    "FY2_2": "GSM8341559",  # Section 1
    "FY2_3": "GSM8341560",  # Section 2
    "FY2_4": "GSM8341561",  # Section 3_1
    "FY2_5": "GSM8341562",  # Section 3_2

    # Female Young 3
    "FY3_2": "GSM8341563",  # Section 1
    "FY3_3": "GSM8341564",  # Section 2
    "FY3_4": "GSM8341565",  # Section 3_1
    "FY3_5": "GSM8341566",  # Section 3_2

    # Female Old 1
    "FO1_2": "GSM8341567",  # Section 1
    "FO1_3": "GSM8341568",  # Section 2
    "FO1_4": "GSM8341569",  # Section 3_1
    "FO1_5": "GSM8341570",  # Section 3_2

    # Female Old 2
    "FO2_2": "GSM8341571",  # Section 1
    "FO2_3": "GSM8341572",  # Section 2
    "FO2_4": "GSM8341573",  # Section 3_1
    "FO2_5": "GSM8341574",  # Section 3_2

    # Female Old 3
    "FO3_2": "GSM8341575",  # Section 1
    "FO3_3": "GSM8341576",  # Section 2
    "FO3_4": "GSM8341577",  # Section 3_1
    "FO3_5": "GSM8341578",  # Section 3_2
}


def load_first_column(filename):
    with open(filename) as f:
        return [line.strip().split()[0] for line in f if line.strip()]


def load_gene_identifiers(filename):
    """Load gene identifiers. If multi-column with gene symbol in col 1, prefer symbol;
    otherwise use col 0."""
    genes = []
    with open(filename, "r") as f:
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


if len(sys.argv) < 2:
    print("Usage: python Stats_iris.py <directory>", file=sys.stderr)
    sys.exit(1)

input_dir = sys.argv[1].rstrip("/\\")

try:
    print("Loading barcodes, genes, and metadata...")
    barcodes = load_first_column(f"{input_dir}/GSE270383_barcodes.tsv")
    genes = load_gene_identifiers(f"{input_dir}/GSE270383_genes.tsv")

    meta_df = pd.read_csv(f"{input_dir}/GSE270383_meta_data.csv", dtype=str)
    tissue_cols = [c for c in meta_df.columns if c.lower() in ["in_tissue", "under_tissue", "istissue", "tissue"]]
    if tissue_cols:
        t_col = tissue_cols[0]
        meta_df = meta_df[meta_df[t_col].isin(["1", 1, True, "True", "in_tissue"])]
        print(f"  Filtered metadata by '{t_col}': {len(meta_df):,} spots remaining under tissue.")
    else:
        print(f"  Loaded metadata for {len(meta_df):,} annotated spots under tissue.")

    bc_to_sample = dict(zip(meta_df["barcode_id"], meta_df["orig.ident"]))

    n_barcodes = len(barcodes)
    n_genes = len(genes)
    print(f"  {n_barcodes:,} barcodes, {n_genes:,} genes")

    # Split barcodes by sample using orig.ident from meta_data.csv
    barcode_to_sample = {}
    samples = {}
    missing_meta = 0
    for bi, bc in enumerate(barcodes):
        sample_id = bc_to_sample.get(bc)
        if sample_id is None or pd.isna(sample_id):
            missing_meta += 1
            continue
        barcode_to_sample[bi] = sample_id
        if sample_id not in samples:
            samples[sample_id] = []
        samples[sample_id].append(bi)

    if missing_meta > 0:
        print(f"  Warning: {missing_meta} barcodes in barcodes.tsv were not found in GSE270383_meta_data.csv")

    print(f"  {len(samples)} samples detected")

    # Pre-allocate arrays per sample
    local_idx = np.zeros(n_barcodes, dtype=np.int32)
    total_reads = {}
    gene_seen = {}
    gene_total_reads = {}
    for sample_id, idxs in samples.items():
        n = len(idxs)
        total_reads[sample_id] = np.zeros(n, dtype=np.int64)
        gene_seen[sample_id] = np.zeros((n, (n_genes + 7) // 8), dtype=np.uint8)
        gene_total_reads[sample_id] = np.zeros(n_genes, dtype=np.int64)
        for local, bi in enumerate(idxs):
            local_idx[bi] = local

    print("Processing matrix...")
    with open(f"{input_dir}/GSE270383_count_mtx") as f:
        for line in f:
            if not line.startswith("%"):
                break
        for line in f:
            parts = line.split()
            if len(parts) != 3:
                continue
            i, j, v = int(parts[0]), int(parts[1]), int(parts[2])
            if v <= 0:
                continue
            gi = i - 1
            bi = j - 1
            sample_id = barcode_to_sample.get(bi)
            if sample_id is None:
                continue

            li = local_idx[bi]
            total_reads[sample_id][li] += v
            gene_total_reads[sample_id][gi] += v
            # MSB-first bit packing to match np.unpackbits ordering
            gene_seen[sample_id][li, gi // 8] |= (1 << (7 - (gi % 8)))

    # Ensure standard output directories exist
    stats_dir = f"{input_dir}/Stats_files"
    stats_under_tissue_dir = f"{input_dir}/Stats_underTissue"
    gene_out_dir = f"{input_dir}/gene_summary_underTissue"

    os.makedirs(stats_dir, exist_ok=True)
    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_out_dir, exist_ok=True)

    print("Computing unique gene counts and writing output...")
    genes_arr = np.array(genes)
    for sample_id, idxs in samples.items():
        gsm_id = ORIG_IDENT_TO_GSM.get(sample_id, sample_id)

        bits = np.unpackbits(gene_seen[sample_id], axis=1)[:, :n_genes]
        unique_genes = bits.sum(axis=1).astype(np.int32)
        tr = total_reads[sample_id]
        mask = tr > 0

        # 1. Save spot stats (under tissue)
        rowsum_df = pd.DataFrame({
            "barcode": np.array(barcodes)[np.array(idxs)][mask],
            "total": tr[mask],
            "n": unique_genes[mask]
        })

        # Save to Stats_files and Stats_underTissue (GSM_id only)
        rowsum_df.to_csv(f"{stats_dir}/{gsm_id}_stats.csv", index=False)
        rowsum_df.to_csv(f"{stats_under_tissue_dir}/{gsm_id}_stats.csv", index=False)

        # 2. Compute and save gene summary for this sample (under tissue)
        gene_totals = gene_total_reads[sample_id]
        n_spots_per_gene = bits.sum(axis=0).astype(np.int32)
        detected_mask = gene_totals > 0

        gene_df = pd.DataFrame({
            "gene": genes_arr[detected_mask],
            "times_detected": gene_totals[detected_mask],
            "n_spots": n_spots_per_gene[detected_mask]
        })

        if gene_df["gene"].duplicated().any():
            gene_df = gene_df.groupby("gene", as_index=False).agg({
                "times_detected": "sum",
                "n_spots": "sum"
            })

        gene_df = gene_df.sort_values(by="times_detected", ascending=False).reset_index(drop=True)

        # Save to gene_summary_underTissue (GSM_id only)
        gene_df.to_csv(f"{gene_out_dir}/{gsm_id}_gene_summary.csv", index=False)

        print(f"  {gsm_id} ({sample_id}): {mask.sum():,} spots under tissue, {len(gene_df):,} detected genes")

    print(f"\nAll {len(samples)} samples processed successfully!")

except FileNotFoundError as e:
    print(f"Error: file not found — {e}", file=sys.stderr)
    sys.exit(1)
except Exception as e:
    print(f"An error occurred: {e}", file=sys.stderr)
    sys.exit(1)
