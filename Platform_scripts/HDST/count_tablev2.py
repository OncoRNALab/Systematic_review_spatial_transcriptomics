import pandas as pd
import sys
import os

def find_tissue_file(sample_id, input_path):
    search_dirs = [
        os.path.dirname(input_path) or ".",
        ".",
        "..",
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST"
    ]
    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        matches = [
            os.path.join(sdir, f) for f in os.listdir(sdir)
            if f.startswith(sample_id) and "barcodes_under_tissue" in f
        ]
        if matches:
            return matches[0]
        matches = [
            os.path.join(sdir, f) for f in os.listdir(sdir)
            if f.startswith(sample_id) and "under_tissue" in f
        ]
        if matches:
            return matches[0]
    return None

def load_under_tissue_barcodes(tissue_file):
    valid_bcs = set()
    print(f"Reading under-tissue barcodes from: {tissue_file}...")
    with open(tissue_file, 'r') as f:
        header = f.readline()
        sep = '\t' if '\t' in header else (',' if ',' in header else None)
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(sep)
            if len(parts) >= 2:
                # HDST format: spot_x in col 0, spot_y in col 1 -> "spot_xxspot_y" (e.g. 123x456)
                valid_bcs.add(f"{parts[0].strip()}x{parts[1].strip()}")
                # Also store direct col 0 value in case it is already a barcode key
                valid_bcs.add(parts[0].strip())
            elif len(parts) == 1:
                valid_bcs.add(parts[0].strip())
    return valid_bcs

# 1. Parse arguments
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <input_count_table> [tissue_annotation_file]", file=sys.stderr)
    sys.exit(1)

input_path = sys.argv[1]
sample_id = os.path.basename(input_path).split('_')[0]

print(f"Processing sample: {sample_id}...")

# 2. Locate and load under-tissue barcodes
tissue_file = None
if len(sys.argv) > 2 and os.path.exists(sys.argv[2]):
    tissue_file = sys.argv[2]
else:
    tissue_file = find_tissue_file(sample_id, input_path)

valid_bcs = set()
if tissue_file and os.path.exists(tissue_file):
    valid_bcs = load_under_tissue_barcodes(tissue_file)
    print(f"Loaded {len(valid_bcs):,} valid under-tissue barcode keys from {os.path.basename(tissue_file)}.")
else:
    print(f"Warning: No matching barcodes_under_tissue file found for {sample_id}. Proceeding with all barcodes.", file=sys.stderr)

# 3. Process the file in chunks to save memory
total_reads_dict = {}
unique_genes_dict = {}
gene_total_reads = {}
gene_spots_dict = {}

chunk_size = 500000 
reader = pd.read_csv(input_path, sep=None, engine='python', 
                     usecols=['bc', 'gene', 'count'], chunksize=chunk_size)

for i, chunk in enumerate(reader):
    # Filter for barcodes under tissue if annotation is available
    if valid_bcs:
        chunk = chunk[chunk['bc'].astype(str).isin(valid_bcs)]
        if chunk.empty:
            continue

    # Barcode Total Reads: Add current counts to existing totals
    chunk_total = chunk.groupby('bc')['count'].sum()
    for bc, val in chunk_total.items():
        total_reads_dict[bc] = total_reads_dict.get(bc, 0) + val
    
    # Barcode Unique Genes: Track sets of genes seen per barcode
    chunk_genes = chunk.groupby('bc')['gene'].apply(set)
    for bc, genes in chunk_genes.items():
        if bc not in unique_genes_dict:
            unique_genes_dict[bc] = genes
        else:
            unique_genes_dict[bc].update(genes)

    # Gene Total Reads: Sum counts per gene across tissue spots
    chunk_gene_counts = chunk.groupby('gene')['count'].sum()
    for gene, val in chunk_gene_counts.items():
        gene_total_reads[gene] = gene_total_reads.get(gene, 0) + val

    # Gene Unique Spots: Track barcodes where gene was detected (count > 0)
    chunk_gene_spots = chunk[chunk['count'] > 0].groupby('gene')['bc'].apply(set)
    for gene, bcs in chunk_gene_spots.items():
        if gene not in gene_spots_dict:
            gene_spots_dict[gene] = bcs
        else:
            gene_spots_dict[gene].update(bcs)
            
    if (i + 1) % 10 == 0:
        print(f"  Processed {(i + 1) * chunk_size:,} lines...")

# 4. Save Barcode Stats under tissue
print("Finalizing barcode statistics...")
barcodes = list(total_reads_dict.keys())
summary = pd.DataFrame({
    'total_reads': [total_reads_dict[bc] for bc in barcodes],
    'unique_genes': [len(unique_genes_dict[bc]) for bc in barcodes]
}, index=barcodes)
summary.index.name = 'bc'

out_stats_dir = "Stats_under_tissue"
os.makedirs(out_stats_dir, exist_ok=True)
out_stats_file = os.path.join(out_stats_dir, f"{sample_id}_stats_under_tissue.csv")
summary.to_csv(out_stats_file)
# Also save local stats file for backwards compatibility
summary.to_csv(f"{sample_id}_stats.csv")

print(f"Success! {len(summary):,} under-tissue barcodes saved to: {out_stats_file}")

# 5. Save Gene Summary under tissue
print("\nFinalizing gene detection summary under tissue...")
detected_genes = [g for g, cnt in gene_total_reads.items() if cnt > 0]
gene_df = pd.DataFrame({
    'gene': detected_genes,
    'times_detected': [int(gene_total_reads[g]) for g in detected_genes],
    'n_spots': [int(len(gene_spots_dict[g])) for g in detected_genes]
}).reset_index(drop=True)

gene_out_dir = "gene_summary_underTissue"
os.makedirs(gene_out_dir, exist_ok=True)
gene_out_path = os.path.join(gene_out_dir, f"{sample_id}_gene_summary.csv")
gene_df.to_csv(gene_out_path, index=False)

print(f"Total different genes detected under tissue: {len(gene_df):,}")
print(f"Success! Gene summary saved to: {gene_out_path}")
print(gene_df.head())
