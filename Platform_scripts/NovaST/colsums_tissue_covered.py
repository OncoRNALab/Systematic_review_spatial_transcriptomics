import pandas as pd
import sys
import os
import re

# 1. Get the input path from command line
if len(sys.argv) < 2:
    print("Usage: python colsums_tissue_covered.py <input_path>")
    sys.exit(1)

input_path = sys.argv[1]

# 2. Extract GSM ID from the full path (handles both filename and directory)
#    e.g. .../GSM8093729_Replicate_1.gem.txt  -> GSM8093729
#    e.g. .../FAP_tissue_filtering_GSM8093729/transcripts_tissue_only.tsv -> GSM8093729
match = re.search(r'(GSM\d+)', input_path)
if match:
    sample_id = match.group(1)
else:
    sample_id = os.path.basename(input_path).split('_')[0]
print(f"Calculating stats for: {sample_id}...")

# 3. Detect format: count comment lines starting with '#'
#    GEM files have 6 '#'-prefixed header lines; TSV files have none
skiprows = 0
with open(input_path) as f:
    for line in f:
        if line.startswith('#'):
            skiprows += 1
        else:
            break

print(f"Skipping {skiprows} header line(s)")

# 4. Load the data (sep=None auto-detects tab vs whitespace)
df = pd.read_csv(input_path, sep=None, skiprows=skiprows,
                 usecols=['geneID', 'x', 'y', 'MIDCount'], engine='python')

# 5. Merge x and y into barcode
df['barcode'] = df['x'].astype(str) + "x" + df['y'].astype(str)

# Filter for positive counts
valid_df = df[df['MIDCount'] > 0]

# 6. Calculate spot stats without pivoting (memory-efficient)
summary = valid_df.groupby('barcode')['MIDCount'].agg(
    total='sum',
    n='count'  # counts number of gene rows per coordinate
)

# 7. Calculate gene summary
gene_summary = valid_df.groupby('geneID').agg(
    times_detected=('MIDCount', 'sum'),
    n_spots=('barcode', 'nunique')
).reset_index().rename(columns={'geneID': 'gene'})

# Ensure filtered for genes detected at least once
gene_summary = gene_summary[gene_summary['times_detected'] > 0]
total_genes_detected = len(gene_summary)
print(f"Total distinct genes detected under tissue: {total_genes_detected}")

# 8. Save
os.makedirs("Stats_tissue_covered", exist_ok=True)
os.makedirs("Stats_underTissue", exist_ok=True)
os.makedirs("gene_summary_underTissue", exist_ok=True)

stats_output = f"Stats_tissue_covered/{sample_id}_stats.csv"
summary.to_csv(stats_output)

stats_under_tissue_output = f"Stats_underTissue/{sample_id}_stats.csv"
summary.to_csv(stats_under_tissue_output)

gene_output = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"
gene_summary.to_csv(gene_output, index=False)

print(f"Success! Spot stats saved to: {stats_output} and {stats_under_tissue_output}")
print(f"Gene summary saved to: {gene_output}")
print(gene_summary.head())
