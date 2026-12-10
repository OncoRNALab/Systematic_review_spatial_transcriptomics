import pandas as pd
import numpy as np
import sys
import os
import gc


def find_under_tissue_barcodes(sample_id, input_path):
    """Search for tissue annotation file (H5AD, CSV, TSV, TXT)
    to extract barcodes located under tissue."""
    search_dirs = [
        os.path.dirname(input_path) or ".",
        ".",
        "..",
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq",
        "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq"
    ]

    tissue_file = None
    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        cands = [
            f"{sample_id}_barcodes_under_tissue_annot.tsv",
            f"{sample_id}_tissue_positions_list.csv",
            f"{sample_id}_tissue_positions.csv",
            f"{sample_id}.bc.intissue.txt",
            f"{sample_id}_tissue.csv",
            f"{sample_id}.h5ad",
            f"adata_{sample_id}.h5ad"
        ]
        for c in cands:
            p = os.path.join(sdir, c)
            if os.path.exists(p):
                tissue_file = p
                break
        if tissue_file:
            break

        try:
            for f in os.listdir(sdir):
                if sample_id in f and any(k in f.lower() for k in ["tissue", "intissue", "positions"]):
                    tissue_file = os.path.join(sdir, f)
                    break
        except Exception:
            pass
        if tissue_file:
            break

    if not tissue_file:
        return None

    print(f"  Found tissue annotation file: {tissue_file}")
    under_tissue_barcodes = set()

    if tissue_file.endswith(".h5ad"):
        try:
            import scanpy as sc
            ad = sc.read_h5ad(tissue_file)
            if 'in_tissue' in ad.obs:
                mask = ad.obs['in_tissue'].astype(str).isin(['1', 'True', 'true', 1, True])
                under_tissue_barcodes = set(ad.obs[mask].index.astype(str))
            else:
                under_tissue_barcodes = set(ad.obs.index.astype(str))
        except Exception as e:
            print(f"  Warning: failed to read H5AD tissue file ({e})", file=sys.stderr)
            return None
    else:
        try:
            with open(tissue_file, 'r') as f:
                header = f.readline()
                sep_char = '\t' if '\t' in header else (',' if ',' in header else None)
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    parts = line.split(sep_char)
                    if len(parts) >= 2:
                        if parts[1] == '1':
                            b = parts[0].strip()
                            under_tissue_barcodes.add(b)
                        elif len(parts) >= 4 and parts[3] == '1':
                            b = parts[0].strip()
                            under_tissue_barcodes.add(b)
                        else:
                            under_tissue_barcodes.add(parts[0].strip())
                    elif len(parts) == 1:
                        under_tissue_barcodes.add(parts[0].strip())
        except Exception as e:
            print(f"  Warning: failed to read text tissue file ({e})", file=sys.stderr)
            return None

    return under_tissue_barcodes


def process_sample(input_path, tissue_file_override=None):
    # 1. Extract sample ID from the filename (e.g. GSM5631821)
    base = os.path.basename(input_path)
    sample_id = base.split('_')[0]
    print(f"\n--- Processing: {sample_id} ({base}) ---")

    # 2. Check for tissue annotation
    if tissue_file_override and os.path.exists(tissue_file_override):
        print(f"  Using specified tissue file: {tissue_file_override}")
        under_tissue_bcs = find_under_tissue_barcodes(sample_id, tissue_file_override)
    else:
        under_tissue_bcs = find_under_tissue_barcodes(sample_id, input_path)

    # 3. Load only required columns (memory-efficient for 92M rows)
    #    SpatialBarcode is the barcode column in Pixel-seq .tab files
    print(f"  Loading data from: {input_path}...")
    df = pd.read_csv(input_path, sep='\t', usecols=['UMIs', 'SpatialBarcode', 'geneName'])
    print(f"  Total rows (molecules): {len(df):,}")

    # Drop rows with empty/null geneName
    df = df.dropna(subset=['geneName'])
    df['geneName'] = df['geneName'].astype(str).str.strip()
    df = df[df['geneName'] != '']

    # 4. Collapse residual duplicate molecules
    # Each row should be a unique (UMI, SpatialBarcode, geneName) triplet.
    before = len(df)
    df = df.drop_duplicates(subset=['UMIs', 'SpatialBarcode', 'geneName'])
    removed = before - len(df)
    print(f"  Duplicate molecules removed: {removed:,}")

    # Free up UMIs column to save memory
    del df['UMIs']
    gc.collect()

    # 5. Filter for barcodes under tissue if annotation exists
    if under_tissue_bcs:
        before_filter = len(df)
        df = df[df['SpatialBarcode'].astype(str).isin(under_tissue_bcs)]
        print(f"  Tissue filtering: retained {len(df):,} / {before_filter:,} molecules under tissue.")
    else:
        print("  Notice: No tissue annotation file detected. Treating all spots as under tissue.")

    # 6. Group by barcode (the physical capture unit / polony)
    # total = number of molecules (rows) per barcode
    # n = number of distinct genes per barcode
    summary = df.groupby('SpatialBarcode').agg(
        total=('geneName', 'size'),
        n=('geneName', 'nunique')
    )

    print(f"  Unique barcodes (spots): {len(summary):,}")
    if len(summary) > 0:
        print(f"  UMIs/spot — min: {summary['total'].min()}, "
              f"median: {summary['total'].median():.0f}, "
              f"max: {summary['total'].max()}")
        print(f"  Genes/spot — min: {summary['n'].min()}, "
              f"median: {summary['n'].median():.0f}, "
              f"max: {summary['n'].max()}")

    # 7. Group by gene for gene summary
    gene_summary = df.groupby('geneName').agg(
        times_detected=('SpatialBarcode', 'size'),
        n_spots=('SpatialBarcode', 'nunique')
    ).reset_index().rename(columns={'geneName': 'gene'})

    gene_summary = gene_summary[gene_summary['times_detected'] > 0]
    total_genes = len(gene_summary)
    print(f"  Total distinct genes detected under tissue: {total_genes:,}")

    # 8. Save outputs
    os.makedirs("Stats_files", exist_ok=True)
    os.makedirs("Stats_underTissue", exist_ok=True)
    os.makedirs("gene_summary_underTissue", exist_ok=True)

    stats_output = f"Stats_files/{sample_id}_rowsums.csv"
    summary.to_csv(stats_output, index_label='barcode')

    stats_under_tissue = f"Stats_underTissue/{sample_id}_stats.csv"
    summary.to_csv(stats_under_tissue, index_label='barcode')

    gene_output = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"
    gene_summary.to_csv(gene_output, index=False)

    print(f"  Success! Spot stats saved to: {stats_output} and {stats_under_tissue}")
    print(f"  Success! Gene summary saved to: {gene_output}")
    print(gene_summary.head())


def main():
    if len(sys.argv) < 2:
        print("Usage: python rowsumsV2.py <input.tab> [input2.tab ...] [tissue_file]")
        sys.exit(1)

    args = sys.argv[1:]
    tissue_override = None

    # Check if the last argument is a tissue file override (.csv, .tsv, .txt, .h5ad)
    if len(args) > 1 and any(args[-1].endswith(ext) for ext in [".csv", ".tsv", ".txt", ".h5ad"]):
        if any(k in args[-1].lower() for k in ["tissue", "position"]):
            tissue_override = args.pop()

    for input_file in args:
        if not os.path.exists(input_file):
            print(f"Error: file not found: {input_file}", file=sys.stderr)
            continue
        process_sample(input_file, tissue_override)


if __name__ == '__main__':
    main()
