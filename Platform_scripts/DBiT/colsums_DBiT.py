import pandas as pd
import sys
import os

# 1. Get the input path from command line
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <input_file>", file=sys.stderr)
    sys.exit(1)

input_path = sys.argv[1]

# 2. Extract ONLY the GSM ID (e.g., GSM7585149)
sample_id = os.path.basename(input_path).split('_')[0]

print(f"Calculating stats for: {sample_id}...")

# 3. Load the data 
# We don't need to transpose (df.T), so we save memory
df = pd.read_csv(input_path, index_col=0, sep=None, engine='python')

# 4. Calculate Quality Control Stats (per-barcode)
# axis=1 calculates across genes (columns) for each barcode (row)
summary = pd.DataFrame({
    'total': df.sum(axis=1),
    'n': (df > 0).sum(axis=1)
})

# 5. Save the barcode stats
stats_dir = "Stats_files"
os.makedirs(stats_dir, exist_ok=True)
stats_output = os.path.join(stats_dir, f"{sample_id}_stats.csv")
summary.to_csv(stats_output, index_label='barcode')

print(f"Success! Summary saved to: {stats_output}")

# 6. Compute and save gene summary (detected genes & detection frequency)
print(f"\nCalculating gene detection summary for: {sample_id}...")
gene_totals = df.sum(axis=0)
gene_n_spots = (df > 0).sum(axis=0)

# Identify detected genes (genes detected at least once, count > 0)
detected_mask = gene_totals > 0
total_genes_detected = int(detected_mask.sum())

gene_df = pd.DataFrame({
    'gene': df.columns[detected_mask].astype(str),
    'times_detected': gene_totals[detected_mask].astype(int),
    'n_spots': gene_n_spots[detected_mask].astype(int)
}).reset_index(drop=True)

gene_out_dir = "gene_summary_underTissue"
os.makedirs(gene_out_dir, exist_ok=True)
gene_out_path = os.path.join(gene_out_dir, f"{sample_id}_gene_summary.csv")
gene_df.to_csv(gene_out_path, index=False)

print(f"Total different genes detected: {total_genes_detected:,} (out of {len(df.columns):,} total genes)")
print(f"Success! Gene summary saved to: {gene_out_path}")
print(gene_df.head())
