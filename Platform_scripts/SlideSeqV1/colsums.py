import pandas as pd
import sys
import os

def process_matrix(input_path):
    # 1. Extract Sample ID from the filename
    # Example: 'Puck_180618_24_MappedDGEForR.csv' -> 'Puck_180618_24'
    base_name = os.path.basename(input_path)
    sample_id = base_name.replace('_MappedDGEForR.csv', '')
    if sample_id.endswith('.csv'):
        sample_id = sample_id[:-4]
    
    print(f"\n--- Processing: {sample_id} ---")

    total_reads = None
    unique_genes = None
    gene_totals_list = []
    gene_spots_list = []

    # 2. Memory-safe reading in chunks
    try:
        # Using index_col=0 for the gene names (row labels)
        reader = pd.read_csv(
            input_path, 
            index_col=0, 
            sep=',', 
            engine='c', 
            chunksize=10000  # Process in chunks of 10,000 genes
        )

        for i, chunk in enumerate(reader):
            # Sum columns to get reads per barcode
            chunk_total = chunk.sum(axis=0)
            # Count columns > 0 to get unique genes per barcode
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
                print(f"   Processed {(i+1) * 10000} genes...")

        # 3. Create Spot Summary DataFrame (only spots with positive counts)
        mask = total_reads > 0
        summary = pd.DataFrame({
            'barcode': total_reads.index[mask],
            'total': total_reads.values[mask],
            'n': unique_genes.values[mask]
        })
        
        median_genes = summary['n'].median() if len(summary) > 0 else 0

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
        os.makedirs("Stats_underTissue", exist_ok=True)
        os.makedirs("gene_summary_underTissue", exist_ok=True)

        stats_under_tissue_output = f"Stats_underTissue/{sample_id}_stats.csv"
        gene_output = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"

        summary.to_csv(stats_under_tissue_output, index=False)
        gene_summary.to_csv(gene_output, index=False)

        print(f"DONE. Median Genes/Barcode: {median_genes:.1f}")
        print(f"Total distinct genes detected: {total_genes_detected:,}")
        print(f"Spot stats saved to: {stats_output} and {stats_under_tissue_output}")
        print(f"Gene summary saved to: {gene_output}")
        print(gene_summary.head())
        
    except Exception as e:
        print(f"Error processing {sample_id}: {e}", file=sys.stderr)

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 colsums.py <input.csv> [input2.csv ...]")
    else:
        # Process all files passed via command line
        for file_arg in sys.argv[1:]:
            if os.path.exists(file_arg):
                process_matrix(file_arg)
            else:
                print(f"Warning: File not found: {file_arg}", file=sys.stderr)
