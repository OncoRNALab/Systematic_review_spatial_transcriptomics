import pandas as pd
import sys
import os

def find_tissue_positions_list(sample_name):
    # Check relative and absolute paths for spaceranger_output directory
    candidates_dirs = [
        os.path.join("Ex-ST", "processed_data", "spaceranger_output"),
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST/Ex-ST/processed_data/spaceranger_output",
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST/processed_data/spaceranger_output",
        os.path.join("..", "processed_data", "spaceranger_output"),
        os.path.join("processed_data", "spaceranger_output"),
        os.path.join("..", "spaceranger_output"),
        "spaceranger_output"
    ]
    spaceranger_dir = None
    for d in candidates_dirs:
        if os.path.exists(d):
            spaceranger_dir = d
            break

    if not spaceranger_dir:
        return None

    # Explicit mapping for known sample differences between stats and folder name
    explicit_map = {
        "V1_Adult_Mouse_Brain": "hippocampus_standard_Visium_10XGenomics",
    }
    
    target_folder_name = explicit_map.get(sample_name, sample_name)
    direct_path = os.path.join(spaceranger_dir, target_folder_name, "spatial", "tissue_positions_list.csv")
    if os.path.exists(direct_path):
        return direct_path

    # Search across all subdirectories inside spaceranger_output
    for sub in os.listdir(spaceranger_dir):
        sub_path = os.path.join(spaceranger_dir, sub)
        if not os.path.isdir(sub_path):
            continue
        # Check folder name match
        if sub == sample_name or sample_name in sub or sub in sample_name:
            candidate = os.path.join(sub_path, "spatial", "tissue_positions_list.csv")
            if os.path.exists(candidate):
                return candidate
        # Check files inside folder to see if they start with sample_name
        for file_in_sub in os.listdir(sub_path):
            if file_in_sub.startswith(sample_name):
                candidate = os.path.join(sub_path, "spatial", "tissue_positions_list.csv")
                if os.path.exists(candidate):
                    return candidate

    return None

def get_under_tissue_barcodes(tpl_path):
    under_tissue_barcodes = set()
    print(f"Reading spatial coordinates from {tpl_path}...")
    with open(tpl_path, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split(',')
            if len(parts) < 2:
                continue
            # Skip header line if present
            if parts[1] == 'in_tissue' or not parts[1].isdigit():
                continue
            in_tissue = int(parts[1])
            if in_tissue == 1:
                b = parts[0].strip()
                under_tissue_barcodes.add(b)
                base_bc = b.split('-')[0]
                under_tissue_barcodes.add(base_bc)
                under_tissue_barcodes.add(f"{base_bc}-1")
    return under_tissue_barcodes

# 1. Get the input path from command line
if len(sys.argv) < 2:
    print(f"Usage: python {sys.argv[0]} <input_file> [tissue_positions_list.csv]", file=sys.stderr)
    sys.exit(1)

input_path = sys.argv[1]

# 2. Extract sample ID
base = os.path.basename(input_path)
if '_filtered_feature_bc_matrix_count_table.csv' in base:
    sample_id = base.split('_filtered_feature_bc_matrix_count_table.csv')[0]
elif '_stats.csv' in base:
    sample_id = base.replace('_stats.csv', '')
else:
    sample_id = base.split('.')[0]

print(f"Calculating stats for: {sample_id}...")

# 3. Load count table
# In Ex-ST count table, rows are barcodes and columns are genes
df = pd.read_csv(input_path, index_col=0, sep=None, engine='python')
print(f"Loaded count matrix: {df.shape[0]:,} barcodes x {df.shape[1]:,} genes")

# 4. Find tissue_positions_list and filter for barcodes under tissue
tpl_path = None
if len(sys.argv) > 2 and os.path.exists(sys.argv[2]):
    tpl_path = sys.argv[2]
else:
    tpl_path = find_tissue_positions_list(sample_id)

if tpl_path and os.path.exists(tpl_path):
    under_tissue_barcodes = get_under_tissue_barcodes(tpl_path)
    print(f"Found {len(under_tissue_barcodes):,} barcode variations under tissue.")

    # Filter rows of df (barcodes) to keep only those under tissue
    valid_barcodes = [
        bc for bc in df.index
        if str(bc) in under_tissue_barcodes or str(bc).split('-')[0] in under_tissue_barcodes
    ]

    if valid_barcodes:
        print(f"Filtered count table: {len(valid_barcodes):,} / {len(df):,} barcodes are under tissue.")
        df = df.loc[valid_barcodes]
    else:
        print(f"Warning: No matching barcodes found in count table using {tpl_path}. Proceeding with all barcodes.", file=sys.stderr)
else:
    print(f"Warning: Could not locate tissue_positions_list.csv for sample '{sample_id}'. Proceeding with unfiltered count table.", file=sys.stderr)

# Resolve project directories for output
if os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST"):
    project_root = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Ex-ST"
elif os.path.basename(os.getcwd()) == "Samples_to_calc":
    project_root = ".."
else:
    project_root = "."

stats_out_dir = os.path.join(project_root, "Stats_underTissue")
gene_out_dir = os.path.join(project_root, "gene_summary_underTissue")
os.makedirs(stats_out_dir, exist_ok=True)
os.makedirs(gene_out_dir, exist_ok=True)

# 5. Calculate Quality Control Stats (per-barcode under tissue)
# axis=1 calculates across genes (columns) for each barcode (row)
summary = pd.DataFrame({
    'total_reads': df.sum(axis=1),
    'unique_genes': (df > 0).sum(axis=1)
})

# Save barcode stats to Stats_underTissue and local folder
stats_output = os.path.join(stats_out_dir, f"{sample_id}_stats_underTissue.csv")
summary.to_csv(stats_output, index_label='barcode')
summary.to_csv(f"{sample_id}_stats.csv", index_label='barcode')

print(f"Success! Barcode stats saved to: {stats_output}")

# 6. Compute and save gene summary (detected genes & detection frequency under tissue)
print(f"\nCalculating gene detection summary under tissue for: {sample_id}...")
# axis=0 calculates across barcodes (rows) for each gene (column)
gene_totals = df.sum(axis=0)
gene_n_spots = (df > 0).sum(axis=0)

# Identify detected genes (genes detected at least once under tissue, count > 0)
detected_mask = gene_totals > 0
total_genes_detected = int(detected_mask.sum())

gene_df = pd.DataFrame({
    'gene': df.columns[detected_mask].astype(str),
    'times_detected': gene_totals[detected_mask].astype(int),
    'n_spots': gene_n_spots[detected_mask].astype(int)
}).reset_index(drop=True)

gene_out_path = os.path.join(gene_out_dir, f"{sample_id}_gene_summary.csv")
gene_df.to_csv(gene_out_path, index=False)

print(f"Total different genes detected under tissue: {total_genes_detected:,} (out of {len(df.columns):,} total genes)")
print(f"Success! Gene summary saved to: {gene_out_path}")
print(gene_df.head())
