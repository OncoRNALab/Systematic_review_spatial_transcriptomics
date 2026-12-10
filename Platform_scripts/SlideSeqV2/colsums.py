import pandas as pd
import sys
import os

def process_matrix(input_path):
    # 1. Naming Logic
    # Captures everything before '.digital_expression.txt' or '.txt'
    base_name = os.path.basename(input_path)
    sample_id = base_name.replace('.digital_expression.txt', '').replace('.txt', '')
    if sample_id.endswith('.csv'):
        sample_id = sample_id[:-4]
    
    print(f"\n--- Processing: {sample_id} ---")

    total_reads = None
    unique_genes = None
    gene_totals_list = []
    gene_spots_list = []

    # 2. Memory-safe reading in chunks
    try:
        # Slide-seq files are often space or tab-delimited
        reader = pd.read_csv(input_path, index_col=0, sep='\t', comment='#', chunksize=5000)

        for i, chunk in enumerate(reader):
            chunk_total = chunk.sum(axis=0)
            chunk_unique = (chunk > 0).sum(axis=0)

            if total_reads is None:
                total_reads = chunk_total
                unique_genes = chunk_unique
            else:
                total_reads = total_reads.add(chunk_total, fill_value=0)
                unique_genes = unique_genes.add(chunk_unique, fill_value=0)

            # Gene metrics (sum along columns for each gene in chunk)
            chunk_g_totals = chunk.sum(axis=1)
            chunk_g_spots = (chunk > 0).sum(axis=1)

            gene_totals_list.append(chunk_g_totals)
            gene_spots_list.append(chunk_g_spots)
            
            if i % 2 == 0:
                print(f"  Processed { (i+1) * 5000} genes...")

        # 3. Create Spot Summary DataFrame
        summary = pd.DataFrame({
            'total_reads': total_reads,
            'unique_genes': unique_genes
        })
        summary.index.name = 'barcode'

        # 4. Create Gene Summary DataFrame
        all_gene_totals = pd.concat(gene_totals_list)
        all_gene_spots = pd.concat(gene_spots_list)

        if all_gene_totals.index.has_duplicates:
            all_gene_totals = all_gene_totals.groupby(level=0).sum()
            all_gene_spots = all_gene_spots.groupby(level=0).sum()

        gene_summary = pd.DataFrame({
            'gene': all_gene_totals.index,
            'times_detected': all_gene_totals.values,
            'n_spots': all_gene_spots.values
        })
        gene_summary = gene_summary[gene_summary['times_detected'] > 0]
        total_genes_detected = len(gene_summary)

        # 5. Output directories and saving
        os.makedirs("Stats_files", exist_ok=True)
        os.makedirs("Stats_underTissue", exist_ok=True)
        os.makedirs("gene_summary_underTissue", exist_ok=True)

        # Do NOT overwrite existing data in Stats_files
        stats_output = f"Stats_files/{sample_id}_stats.csv"
        if not os.path.exists(stats_output):
            summary.to_csv(stats_output)
            print(f"Saved spot stats to: {stats_output}")
        else:
            print(f"Notice: {stats_output} already exists; leaving intact (not overwriting).")

        stats_under_tissue = f"Stats_underTissue/{sample_id}_stats.csv"
        if not os.path.exists(stats_under_tissue):
            summary.to_csv(stats_under_tissue)
            print(f"Saved spot stats to: {stats_under_tissue}")
        else:
            print(f"Notice: {stats_under_tissue} already exists; leaving intact.")

        gene_output = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"
        gene_summary.to_csv(gene_output, index=False)
        print(f"DONE. Total distinct genes detected: {total_genes_detected:,}")
        print(f"Saved gene summary to: {gene_output}")
        print(gene_summary.head())
        
    except Exception as e:
        print(f"Error processing {sample_id}: {e}", file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python colsums.py <file1> [file2 ...]")
    else:
        for file_arg in sys.argv[1:]:
            if os.path.exists(file_arg):
                process_matrix(file_arg)
            else:
                print(f"Warning: File not found: {file_arg}", file=sys.stderr)
