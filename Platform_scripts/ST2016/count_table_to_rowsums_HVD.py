import numpy as np
import pandas as pd
import sys
import os

if len(sys.argv) < 2:
    print("Usage: python count_table_to_rowsums_HVD.py <tsv_file> [sample_name]", file=sys.stderr)
    sys.exit(1)

tsv_file = sys.argv[1]
if len(sys.argv) > 2:
    sample_name = sys.argv[2]
else:
    sample_name = os.path.basename(tsv_file).replace('_count_matrix-1.tsv', '').replace('.tsv', '')

try:
    print(f"\n--- Processing: {sample_name} ({tsv_file}) ---")

    CHUNKSIZE = 500

    barcodes = []
    total_reads = []
    unique_genes = []
    gene_totals = None
    gene_spots = None

    for encoding in ("utf-8", "latin-1"):
        try:
            reader = pd.read_csv(
                tsv_file,
                sep="\t",
                index_col=0,
                chunksize=CHUNKSIZE,
                encoding=encoding
            )
            barcodes = []
            total_reads = []
            unique_genes = []
            gene_totals = None
            gene_spots = None

            for chunk in reader:
                chunk = chunk.astype(np.float32)

                # Spot metrics (row-wise across genes)
                barcodes.extend(chunk.index.tolist())
                total_reads.extend(chunk.sum(axis=1).tolist())
                unique_genes.extend((chunk > 0).sum(axis=1).tolist())

                # Gene metrics (column-wise across spots in chunk)
                chunk_g_totals = chunk.sum(axis=0)
                chunk_g_spots = (chunk > 0).sum(axis=0)

                if gene_totals is None:
                    gene_totals = chunk_g_totals
                    gene_spots = chunk_g_spots
                else:
                    gene_totals = gene_totals.add(chunk_g_totals, fill_value=0)
                    gene_spots = gene_spots.add(chunk_g_spots, fill_value=0)

            break
        except UnicodeDecodeError:
            continue
    else:
        raise RuntimeError(f"Could not decode {tsv_file} with utf-8 or latin-1")

    # Spot stats DataFrame
    rowsum_df = pd.DataFrame({
        "barcode": barcodes,
        "total": np.array(total_reads, dtype=np.int64),
        "n": np.array(unique_genes, dtype=np.int32)
    })
    rowsum_df = rowsum_df[rowsum_df["total"] > 0]

    # Gene summary DataFrame
    gene_df = pd.DataFrame({
        "gene": gene_totals.index,
        "times_detected": gene_totals.values.astype(np.int64),
        "n_spots": gene_spots.values.astype(np.int32)
    })
    gene_df = gene_df[gene_df["times_detected"] > 0]
    total_genes_detected = len(gene_df)

    # Output directories and saving
    os.makedirs("Stats_underTissue", exist_ok=True)
    os.makedirs("gene_summary_underTissue", exist_ok=True)

    out_rowsums = f"Stats_underTissue/{sample_name}_stats.csv"
    out_under_tissue = f"Stats_underTissue/{sample_name}_stats.csv"
    out_gene_summary = f"gene_summary_underTissue/{sample_name}_gene_summary.csv"

    rowsum_df.to_csv(out_rowsums, index=False)
    rowsum_df.to_csv(out_under_tissue, index=False)
    gene_df.to_csv(out_gene_summary, index=False)

    print(f"  {len(rowsum_df):,} spots written to {out_rowsums} and {out_under_tissue}")
    print(f"  Total reads: {rowsum_df['total'].sum():,}")
    print(f"  Total distinct genes detected: {total_genes_detected:,}")
    print(f"  Gene summary saved to: {out_gene_summary}")
    print(gene_df.head())

except FileNotFoundError as e:
    print(f"Error: file not found — {e}", file=sys.stderr)
    sys.exit(1)
except Exception as e:
    print(f"An error occurred: {e}", file=sys.stderr)
    sys.exit(1)
