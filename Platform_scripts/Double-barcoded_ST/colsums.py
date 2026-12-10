"""
matrix_stats_batch.py — Per-spot UMI and gene-count statistics from spatial
transcriptomics count matrices.

Handles two header formats automatically:
  - "ID-labelled" (e.g. hBG):  header = ID  barcode_1 ... barcode_K
        The first header cell is a label ("ID"); data rows have 2 leading
        index columns (gene name + Ensembl ID) that the header doesn't label.
        header has K+1 fields, data rows have K+2 fields  (difference = 1).

  - "Label-free" (e.g. BQ):   header = barcode_1 ... barcode_K
        No label in the header at all; data rows still have 2 leading index
        columns.  Some gene names may be empty (preserved as empty strings
        when the file is tab-delimited).
        header has K fields, data rows have K+2 fields  (difference = 2).

In both cases the data rows are:
    gene_name <tab> ensembl_id <tab> count_1 <tab> ... <tab> count_K

Output CSV columns:  barcode, total, n
    barcode — spot barcode (e.g. 29x31)
    total   — total UMIs per spot
    n       — number of genes with > 0 UMIs per spot

Usage:
    python3 matrix_stats_batch.py file1.tsv file2.tsv ...
"""
import pandas as pd
import numpy as np
import sys
import os


def detect_format(input_path):
    """Peek at the first two lines to determine separator, number of index
    columns, and the list of spot barcodes.

    Returns
    -------
    sep      : str   — '\t' or r'\\s+'
    engine   : str   — 'c' or 'python'
    n_index  : int   — number of leading non-count columns in data rows (always 2)
    barcodes : list  — spot barcode strings, length = n_data_cols - n_index
    """
    with open(input_path, 'r') as f:
        header_line = f.readline().rstrip('\n\r')
        data_line = f.readline().rstrip('\n\r')

    # --- separator detection ---
    # Tab-delimited files preserve empty fields (critical for BQ's empty gene names).
    # Fall back to whitespace regex only if no tabs are present.
    if '\t' in header_line or '\t' in data_line:
        sep = '\t'
        engine = 'c'
        header_fields = header_line.split('\t')
        data_fields = data_line.split('\t')
    else:
        sep = r'\s+'
        engine = 'python'
        header_fields = header_line.split()
        data_fields = data_line.split()

    n_data = len(data_fields)
    n_index = 2  # gene name + Ensembl ID (always 2 in these matrices)
    n_barcodes = n_data - n_index

    if n_barcodes <= 0:
        raise ValueError(
            f"Data row has {n_data} fields; expected at least {n_index + 1}. "
            f"Cannot determine spot barcodes."
        )

    # Barcodes are the last n_barcodes fields of the header.
    # - hBG (diff=1): header has K+1 fields → last K skips the "ID" label.
    # - BQ  (diff=2): header has K fields   → last K = all of them.
    barcodes = header_fields[-n_barcodes:]

    # Sanity check: barcodes should look like spot coordinates (contain 'x')
    # or at least not be "ID" / empty.  Warn if something looks off.
    n_header = len(header_fields)
    diff = n_data - n_header
    sep_name = 'tab' if sep == '\t' else 'whitespace'
    print(f"  Separator: {sep_name}  |  "
          f"Header fields: {n_header}  |  Data fields: {n_data}  |  "
          f"Diff: {diff}  |  Spots: {n_barcodes}")

    if diff == 1:
        print(f"  Format: ID-labelled header (skipping '{header_fields[0]}')")
    elif diff == 2:
        print(f"  Format: label-free header (all {n_header} fields are barcodes)")
    elif diff == 0:
        print(f"  Format: full header (first 2 fields are index labels)")
    else:
        print(f"  Warning: unexpected header/data field difference ({diff})")

    return sep, engine, n_index, barcodes


def find_under_tissue_barcodes(sample_id, input_path):
    """Search for tissue annotation file (H5AD, CSV, TSV, TXT)
    to extract barcodes located under tissue."""
    search_dirs = [
        os.path.dirname(input_path) or ".",
        ".",
        "..",
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MC-ST"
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

        for f in os.listdir(sdir):
            if sample_id in f and any(k in f.lower() for k in ["tissue", "intissue", "positions"]):
                tissue_file = os.path.join(sdir, f)
                break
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
                            under_tissue_barcodes.add(b.split('-')[0])
                        elif len(parts) >= 4 and parts[3] == '1':
                            b = parts[0].strip()
                            under_tissue_barcodes.add(b)
                            under_tissue_barcodes.add(b.split('-')[0])
                        else:
                            under_tissue_barcodes.add(f"{parts[0].strip()}x{parts[1].strip()}")
                            under_tissue_barcodes.add(parts[0].strip())
                    elif len(parts) == 1:
                        b = parts[0].strip()
                        under_tissue_barcodes.add(b)
                        under_tissue_barcodes.add(b.split('-')[0])
        except Exception as e:
            print(f"  Warning: failed to read text tissue file ({e})", file=sys.stderr)
            return None

    return under_tissue_barcodes


def process_matrix(input_path, tissue_file_override=None):
    # 1. Extract Sample ID from the filename
    base_name = os.path.basename(input_path)
    sample_id = os.path.splitext(base_name)[0]

    print(f"\n--- Processing: {sample_id} ---")

    try:
        # 2. Detect format by peeking at the first two lines
        sep, engine, n_index, barcodes = detect_format(input_path)

        # 3. Under-tissue barcode resolution
        under_tissue_bcs = None
        if tissue_file_override and os.path.exists(tissue_file_override):
            print(f"  Using specified tissue file: {tissue_file_override}")
            under_tissue_bcs = find_under_tissue_barcodes(sample_id, tissue_file_override)
        else:
            under_tissue_bcs = find_under_tissue_barcodes(sample_id, input_path)

        if under_tissue_bcs:
            valid_barcodes = [
                bc for bc in barcodes
                if bc in under_tissue_bcs or bc.split('-')[0] in under_tissue_bcs
            ]
            if valid_barcodes:
                print(f"  Tissue filtering: {len(valid_barcodes):,} / {len(barcodes):,} spots are under tissue.")
            else:
                print(f"  Warning: No matching barcodes found in tissue annotation. Proceeding with all spots.")
                valid_barcodes = barcodes
        else:
            print("  Notice: No tissue annotation file detected. Treating all spots as under tissue.")
            valid_barcodes = barcodes

        # 4. Memory-safe chunked reading including gene identifier columns
        n_cols = n_index + len(barcodes)
        reader = pd.read_csv(
            input_path,
            sep=sep,
            header=None,
            skiprows=1,
            usecols=range(0, n_cols),
            dtype={0: str, 1: str},
            chunksize=10000,
            engine=engine,
        )

        total = None
        n = None
        gene_total_reads = {}
        gene_n_spots = {}

        for i, chunk in enumerate(reader):
            # Extract gene identifier (prefer gene_name in col 0, fallback to ensembl_id in col 1)
            g0 = chunk[0].fillna('').astype(str).str.strip()
            g1 = chunk[1].fillna('').astype(str).str.strip()
            gene_labels = np.where(g0 != '', g0, g1)

            # Assign spot barcodes to count columns and slice to under-tissue barcodes
            chunk_counts = chunk.iloc[:, n_index:]
            chunk_counts.columns = barcodes
            chunk_counts = chunk_counts[valid_barcodes]

            # Sum columns (total UMIs per spot under tissue)
            chunk_total = chunk_counts.sum(axis=0)
            chunk_unique = (chunk_counts > 0).sum(axis=0)

            if total is None:
                total = chunk_total
                n = chunk_unique
            else:
                total = total.add(chunk_total, fill_value=0)
                n = n.add(chunk_unique, fill_value=0)

            # Sum rows (counts and spots per gene across under-tissue spots)
            row_sums = chunk_counts.sum(axis=1)
            row_spots = (chunk_counts > 0).sum(axis=1)

            chunk_g_sums = row_sums.groupby(gene_labels).sum()
            chunk_g_spots = row_spots.groupby(gene_labels).sum()

            for g, val in chunk_g_sums.items():
                if val > 0:
                    gene_total_reads[g] = gene_total_reads.get(g, 0) + val
            for g, val in chunk_g_spots.items():
                if val > 0:
                    gene_n_spots[g] = gene_n_spots.get(g, 0) + val

            if (i + 1) % 10 == 0:
                print(f"  Processed {(i + 1) * 10000:,} rows...")

        # 5. Create and save Spot Stats DataFrame
        summary = pd.DataFrame({
            'barcode': total.index,
            'total': total.values.astype(int),
            'n': n.values.astype(int),
        })

        median_genes = summary['n'].median()
        median_umis = summary['total'].median()

        os.makedirs('Stats_underTissue', exist_ok=True)
        os.makedirs('Stats_files', exist_ok=True)
        stats_tissue_file = f"Stats_underTissue/{sample_id}_stats_underTissue.csv"
        stats_raw_file = f"Stats_files/{sample_id}_stats.csv"

        summary.to_csv(stats_tissue_file, index=False)
        summary.to_csv(stats_raw_file, index=False)

        print(f"  DONE: {len(summary):,} spots under tissue  |  "
              f"Median UMIs/spot: {median_umis:,.0f}  |  "
              f"Median Genes/spot: {median_genes:,.0f}")
        print(f"  Saved spot stats -> {stats_tissue_file}")

        # 6. Create and save Gene Summary DataFrame
        detected_genes = [g for g in gene_total_reads if gene_total_reads[g] > 0]
        gene_df = pd.DataFrame({
            'gene': detected_genes,
            'times_detected': [int(gene_total_reads[g]) for g in detected_genes],
            'n_spots': [int(gene_n_spots.get(g, 0)) for g in detected_genes]
        }).reset_index(drop=True)

        os.makedirs('gene_summary_underTissue', exist_ok=True)
        gene_out_path = f"gene_summary_underTissue/{sample_id}_gene_summary.csv"
        gene_df.to_csv(gene_out_path, index=False)

        print(f"  Total different genes detected under tissue: {len(gene_df):,}")
        print(f"  Saved gene summary -> {gene_out_path}")
        print(gene_df.head())

    except Exception as e:
        print(f"  Error processing {sample_id}: {e}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python3 colsums.py file1.tsv [file2.tsv ...] [tissue_file]")
    else:
        args = sys.argv[1:]
        if len(args) == 2 and any(k in os.path.basename(args[1]).lower() for k in ["tissue", "positions", "annot", ".h5ad"]):
            process_matrix(args[0], tissue_file_override=args[1])
        else:
            for file_arg in args:
                if os.path.exists(file_arg):
                    process_matrix(file_arg)
                else:
                    print(f"File not found: {file_arg}", file=sys.stderr)

