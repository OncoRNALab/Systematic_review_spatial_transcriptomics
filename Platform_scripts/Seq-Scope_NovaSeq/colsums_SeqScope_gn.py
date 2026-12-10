import pandas as pd
import sys
import os

if len(sys.argv) < 2:
    print("Usage: python colsums_SeqScope_gn.py <input_path>", file=sys.stderr)
    sys.exit(1)

input_path = sys.argv[1]
sample_id = os.path.basename(input_path).split('_')[0]
print(f"Calculating stats for: {sample_id}...")

df = pd.read_csv(input_path, sep='\t', usecols=['X', 'Y', 'gene', 'gn'])
df['coords'] = df['X'].astype(str) + "x" + df['Y'].astype(str)

# total: sum of exonic transcript counts per coordinate (as recommended)
total = df.groupby('coords')['gn'].sum()

# n: only count genes actually supported by exonic evidence (gn > 0),
# so this stays consistent with total instead of counting genes from
# intron-only/ambiguous rows that contribute 0 to total
n = df.loc[df['gn'] > 0].groupby('coords')['gene'].nunique()

summary = pd.DataFrame({
    'total': total,
    'n': n
}).fillna(0)
summary['n'] = summary['n'].astype(int)
summary.index.name = 'barcode'
summary = summary.reset_index()

# Distinct gene summary: calculate total counts and distinct spots per gene
valid_df = df.loc[df['gn'] > 0]
gene_summary = valid_df.groupby('gene').agg(
    times_detected=('gn', 'sum'),
    n_spots=('coords', 'nunique')
).reset_index()

# Filter for genes detected at least once
gene_summary = gene_summary[gene_summary['times_detected'] > 0]
total_genes_detected = len(gene_summary)
print(f"Total distinct genes detected: {total_genes_detected:,}")

# Output directories
os.makedirs('Stats_underTissue', exist_ok=True)
os.makedirs('gene_summary_underTissue', exist_ok=True)

stats_output = f"Stats_files/{sample_id}_stats.csv"
stats_under_tissue_output = f"Stats_underTissue/{sample_id}_stats.csv"
gene_output = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"

summary.to_csv(stats_output, index=False)
summary.to_csv(stats_under_tissue_output, index=False)
gene_summary.to_csv(gene_output, index=False)

print(f"Success! Spot stats saved to: {stats_output} and {stats_under_tissue_output}")
print(f"Success! Gene summary saved to: {gene_output}")
print(gene_summary.head())
