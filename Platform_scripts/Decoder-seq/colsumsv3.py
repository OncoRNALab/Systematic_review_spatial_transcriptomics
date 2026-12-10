import pandas as pd
import sys
import os

# 1. Get the input path from command line
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <input_file> [bc_intissue_file]", file=sys.stderr)
    sys.exit(1)

input_path = sys.argv[1]

# 2. Extract ONLY the GSM ID (e.g., GSM7585149)
sample_id = os.path.basename(input_path).split('_')[0]

print(f"Calculating stats for: {sample_id}...")

# 3. Load the data 
# In Decoder-seq, rows are genes and columns are barcodes
df = pd.read_csv(input_path, index_col=0, sep=None, engine='python')
print(f"Loaded count matrix: {df.shape[0]:,} genes x {df.shape[1]:,} barcodes")

# 4. Find and load in-tissue barcodes
bc_file = None
if len(sys.argv) > 2 and os.path.exists(sys.argv[2]):
    bc_file = sys.argv[2]
else:
    search_dirs = [os.path.dirname(input_path) or ".", "."]
    base = os.path.basename(input_path)
    sample_prefix = base.split('.')[0].rsplit('_', 1)[0]

    candidates = [
        f"{sample_prefix}.bc.intissue.txt",
        f"{sample_prefix}.bc.intissue.txt.gz",
        f"{sample_id}.bc.intissue.txt",
        f"{sample_id}.bc.intissue.txt.gz"
    ]
    for sdir in search_dirs:
        for cand in candidates:
            p = os.path.join(sdir, cand)
            if os.path.exists(p):
                bc_file = p
                break
        if bc_file:
            break

    if not bc_file:
        for sdir in search_dirs:
            matches = [
                os.path.join(sdir, f) for f in os.listdir(sdir)
                if f.startswith(sample_id) and "intissue" in f
            ]
            if matches:
                bc_file = matches[0]
                break

if bc_file:
    print(f"Reading in-tissue barcodes from: {bc_file}...")
    bc_df = pd.read_csv(bc_file, sep=r'\s+', header=None, engine='python')
    if bc_df.shape[1] > 1:
        # 4-column format: barcode, x, y, in_tissue (1 or 0)
        in_tissue_barcodes = set(bc_df.loc[bc_df.iloc[:, -1] == 1, 0].astype(str))
    else:
        # 1-column format: barcodes already filtered
        in_tissue_barcodes = set(bc_df.iloc[:, 0].astype(str))

    print(f"Found {len(in_tissue_barcodes):,} in-tissue barcodes in {os.path.basename(bc_file)}.")

    # Filter columns of df (barcodes) to keep only those in tissue
    valid_barcodes = [
        bc for bc in df.columns
        if str(bc) in in_tissue_barcodes or str(bc).split('-')[0] in in_tissue_barcodes
    ]

    if valid_barcodes:
        print(f"Filtered count table: {len(valid_barcodes):,} / {len(df.columns):,} barcodes are under tissue.")
        df = df[valid_barcodes]
    else:
        print(f"Warning: No matching barcodes found in count table using {bc_file}. Proceeding with all barcodes.", file=sys.stderr)
else:
    print("Warning: No matching .bc.intissue.txt file found. Proceeding with unfiltered count table.", file=sys.stderr)

# 5. Calculate Quality Control Stats (per-barcode under tissue)
# axis=0 calculates across genes (rows) for each barcode (column)
summary = pd.DataFrame({
    'total_reads': df.sum(axis=0),
    'unique_genes': (df > 0).sum(axis=0)
})

# Save the barcode stats
stats_output = f"{sample_id}_stats.csv"
summary.to_csv(stats_output, index_label='barcode')

print(f"Success! Summary saved to: {stats_output}")

# 6. Compute and save gene summary (detected genes & detection frequency under tissue)
print(f"\nCalculating gene detection summary for: {sample_id}...")
# axis=1 calculates across barcodes (columns) for each gene (row)
gene_totals = df.sum(axis=1)
gene_n_spots = (df > 0).sum(axis=1)

# Identify detected genes (genes detected at least once, count > 0)
detected_mask = gene_totals > 0
total_genes_detected = int(detected_mask.sum())

gene_df = pd.DataFrame({
    'gene': df.index[detected_mask].astype(str),
    'times_detected': gene_totals[detected_mask].astype(int),
    'n_spots': gene_n_spots[detected_mask].astype(int)
}).reset_index(drop=True)

gene_out_dir = "gene_summary_underTissue"
os.makedirs(gene_out_dir, exist_ok=True)
gene_out_path = os.path.join(gene_out_dir, f"{sample_id}_gene_summary.csv")
gene_df.to_csv(gene_out_path, index=False)

print(f"Total different genes detected under tissue: {total_genes_detected:,} (out of {len(df):,} total genes)")
print(f"Success! Gene summary saved to: {gene_out_path}")
print(gene_df.head())
