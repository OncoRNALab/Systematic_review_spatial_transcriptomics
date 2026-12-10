import numpy as np
import pandas as pd
import scipy.sparse as sp
import sys
import os
import glob
import gzip

def open_file(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename, "r")

def load_first_column(filename):
    with open_file(filename) as f:
        return [line.strip().split()[0] for line in f if line.strip()]

def load_gene_identifiers(filename):
    """Load gene identifiers. If multi-column with gene symbol in col 1, prefer symbol;
    otherwise use col 0."""
    genes = []
    with open_file(filename) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t') if '\t' in line else line.split()
            if len(parts) >= 2 and parts[1].strip():
                genes.append(parts[1].strip())
            else:
                genes.append(parts[0].strip())
    return genes

def load_in_tissue_barcodes(prefix):
    # Locate tissue_positions file (parquet or csv)
    tp_file = f"{prefix}_tissue_positions.parquet"
    if not os.path.exists(tp_file):
        tp_file = f"{prefix}_tissue_positions.csv"
    if not os.path.exists(tp_file) and os.path.exists(f"{prefix}_tissue_positions.csv.gz"):
        tp_file = f"{prefix}_tissue_positions.csv.gz"

    if not os.path.exists(tp_file):
        candidates = glob.glob(f"{prefix}*tissue_positions*")
        if candidates:
            tp_file = candidates[0]
        else:
            print(f"Warning: tissue positions file not found for prefix '{prefix}'. Skipping tissue filter.", file=sys.stderr)
            return None

    print(f"Loading tissue positions from {os.path.basename(tp_file)}...")
    in_tissue_barcodes = set()

    if tp_file.endswith(".parquet"):
        try:
            df_tp = pd.read_parquet(tp_file, columns=["barcode", "in_tissue"])
            # Filter in_tissue == 1
            df_in = df_tp[df_tp["in_tissue"] == 1]
            in_tissue_barcodes = set(df_in["barcode"].astype(str))
        except Exception as e:
            print(f"Error reading parquet file {tp_file}: {e}", file=sys.stderr)
            return None
    else:
        with open_file(tp_file) as f:
            for line in f:
                line_str = line.strip()
                if not line_str:
                    continue
                parts = line_str.split(',') if ',' in line_str else line_str.split()
                if len(parts) >= 2:
                    if parts[1].strip() == '1':
                        in_tissue_barcodes.add(parts[0].strip())

    print(f"  Found {len(in_tissue_barcodes):,} in-tissue barcodes (in_tissue = 1)")
    return in_tissue_barcodes

def discover_sample_prefixes(inputs):
    prefixes = []
    for inp in inputs:
        inp_clean = inp.rstrip('/\\')
        if os.path.isdir(inp_clean):
            mtx_files = sorted(glob.glob(os.path.join(inp_clean, "*_matrix.mtx")))
            if not mtx_files:
                mtx_files = sorted(glob.glob(os.path.join(inp_clean, "*_matrix.mtx.gz")))
            if not mtx_files:
                print(f"Warning: No '*_matrix.mtx' files found in directory '{inp_clean}'", file=sys.stderr)
            for mtx in mtx_files:
                if mtx.endswith(".mtx.gz"):
                    prefix = mtx[:-len("_matrix.mtx.gz")]
                else:
                    prefix = mtx[:-len("_matrix.mtx")]
                prefixes.append(prefix)
        else:
            prefix = inp_clean
            for sfx in ["_matrix.mtx.gz", "_matrix.mtx", "_barcodes.tsv.gz", "_barcodes.tsv", "_features.tsv.gz", "_features.tsv", "_tissue_positions.parquet", "_tissue_positions.csv.gz", "_tissue_positions.csv"]:
                if prefix.endswith(sfx):
                    prefix = prefix[:-len(sfx)]
                    break
            prefixes.append(prefix)
    seen = set()
    unique_prefixes = []
    for p in prefixes:
        if p not in seen:
            seen.add(p)
            unique_prefixes.append(p)
    return unique_prefixes

def process_sample(prefix, do_downsample, p, current_depth, target_depth):
    features_file = f"{prefix}_features.tsv"
    if not os.path.exists(features_file) and os.path.exists(f"{prefix}_features.tsv.gz"):
        features_file = f"{prefix}_features.tsv.gz"

    barcodes_file = f"{prefix}_barcodes.tsv"
    if not os.path.exists(barcodes_file) and os.path.exists(f"{prefix}_barcodes.tsv.gz"):
        barcodes_file = f"{prefix}_barcodes.tsv.gz"

    matrix_file = f"{prefix}_matrix.mtx"
    if not os.path.exists(matrix_file) and os.path.exists(f"{prefix}_matrix.mtx.gz"):
        matrix_file = f"{prefix}_matrix.mtx.gz"

    sample_name = os.path.basename(prefix)
    print(f"\n========================================")
    print(f"Processing sample: {sample_name}")
    print(f"========================================")

    # Determine base directory
    parent_dir = os.path.dirname(os.path.abspath(prefix))
    if os.path.basename(parent_dir) == "Input":
        base_dir = os.path.dirname(parent_dir)
    elif os.path.exists("/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/VisiumHD"):
        base_dir = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/VisiumHD"
    else:
        base_dir = "."

    stats_under_tissue_dir = os.path.join(base_dir, "Stats_underTissue")
    gene_summary_dir = os.path.join(base_dir, "gene_summary_underTissue")

    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_summary_dir, exist_ok=True)

    if do_downsample:
        spot_file = f"{sample_name}_stats_downsampled_{int(target_depth)}.csv"
        gene_file = f"{sample_name}_gene_summary_downsampled_{int(target_depth)}.csv"
    else:
        spot_file = f"{sample_name}_stats.csv"
        gene_file = f"{sample_name}_gene_summary.csv"

    under_tissue_output = os.path.join(stats_under_tissue_dir, spot_file)
    gene_summary_output = os.path.join(gene_summary_dir, gene_file)

    try:
        print("Loading barcodes and genes...")
        genes = load_gene_identifiers(features_file)
        barcodes = load_first_column(barcodes_file)
        in_tissue_barcodes = load_in_tissue_barcodes(prefix)

        n_barcodes = len(barcodes)
        n_genes    = len(genes)
        print(f"  {n_barcodes:,} total barcodes, {n_genes:,} genes")

        # Create tissue filter mask
        if in_tissue_barcodes is not None:
            is_tissue_bc = np.fromiter((bc in in_tissue_barcodes for bc in barcodes), dtype=bool, count=n_barcodes)
            n_tissue = int(is_tissue_bc.sum())
            print(f"  Tissue filtering: {n_tissue:,} / {n_barcodes:,} barcodes are under tissue.")
        else:
            print("  Warning: No tissue positions filter applied. Treating all barcodes as under tissue.")
            is_tissue_bc = np.ones(n_barcodes, dtype=bool)

        total_reads = np.zeros(n_barcodes, dtype=np.int64)
        gene_seen   = sp.lil_matrix((n_barcodes, n_genes), dtype=np.bool_)
        gene_totals = np.zeros(n_genes, dtype=np.int64)

        print("Processing matrix...")
        with open_file(matrix_file) as f:
            for line in f:
                if not line.startswith("%"):
                    break  # dimensions line
            for line in f:
                parts = line.split()
                if len(parts) != 3:
                    continue
                i, j, v = int(parts[0]), int(parts[1]), int(parts[2])
                if v <= 0:
                    continue
                gi = i - 1  # gene index
                bi = j - 1  # barcode index

                if bi >= n_barcodes or gi >= n_genes:
                    continue

                if not is_tissue_bc[bi]:
                    continue

                if do_downsample:
                    v = int(np.random.binomial(v, p))
                    if v == 0:
                        continue

                total_reads[bi] += v
                gene_totals[gi] += v
                gene_seen[bi, gi] = True

        print("Computing unique gene counts and spot stats...")
        csr = gene_seen.tocsr()
        unique_genes = np.asarray(csr.sum(axis=1)).ravel().astype(np.int32)
        gene_n_spots = np.asarray(csr.sum(axis=0)).ravel().astype(np.int32)

        # Build output DataFrame — non-zero spots under tissue
        mask = total_reads > 0
        rowsum_df = pd.DataFrame({
            "barcode": np.array(barcodes)[mask],
            "total": total_reads[mask],
            "n": unique_genes[mask]
        })

        rowsum_df.to_csv(under_tissue_output, index=False)
        print(f"Done! {len(rowsum_df):,} spots written to:")
        print(f"  - {under_tissue_output}")
        print(f"Total reads retained under tissue: {rowsum_df['total'].sum():,}")

        # Build gene summary DataFrame — detected genes under tissue
        g_mask = gene_totals > 0
        gene_df = pd.DataFrame({
            "gene": np.array(genes)[g_mask],
            "times_detected": gene_totals[g_mask],
            "n_spots": gene_n_spots[g_mask]
        })

        if gene_df["gene"].duplicated().any():
            gene_df = gene_df.groupby("gene", as_index=False).agg({
                "times_detected": "sum",
                "n_spots": "sum"
            })

        gene_df = gene_df.sort_values(by="times_detected", ascending=False).reset_index(drop=True)
        gene_df.to_csv(gene_summary_output, index=False)

        print(f"Total distinct genes detected under tissue: {len(gene_df):,}")
        print(f"Gene summary written to:")
        print(f"  - {gene_summary_output}")
        print(gene_df.head())

    except FileNotFoundError as e:
        print(f"Error: file not found — {e}", file=sys.stderr)
    except Exception as e:
        print(f"An error occurred while processing {sample_name}: {e}", file=sys.stderr)

def main():
    if len(sys.argv) < 2:
        print("Usage: python Stats_VisiumHD.py <input_dir_or_prefix>... [current_depth] [target_depth]", file=sys.stderr)
        print("Example: python Stats_VisiumHD.py /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/VisiumHD/Input", file=sys.stderr)
        sys.exit(1)

    args = sys.argv[1:]

    current_depth = None
    target_depth = None
    if len(args) >= 3:
        try:
            cd = float(args[-2])
            td = float(args[-1])
            current_depth = cd
            target_depth = td
            inputs = args[:-2]
        except ValueError:
            inputs = args
    elif len(args) == 3:
        try:
            cd = float(args[1])
            td = float(args[2])
            current_depth = cd
            target_depth = td
            inputs = [args[0]]
        except ValueError:
            inputs = args
    else:
        inputs = args

    do_downsample = current_depth is not None and target_depth is not None
    if do_downsample:
        p = min(1.0, target_depth / current_depth)
        print(f"Downsampling: p={p:.4f} (targeting {target_depth:,.0f} from {current_depth:,.0f} reads)")
    else:
        p = 1.0
        print("No downsampling — processing full matrix.")

    prefixes = discover_sample_prefixes(inputs)
    if not prefixes:
        print("Error: No valid sample prefixes found.", file=sys.stderr)
        sys.exit(1)

    print(f"Discovered {len(prefixes)} sample(s) to process:")
    for pfx in prefixes:
        print(f"  - {pfx}")

    for pfx in prefixes:
        process_sample(pfx, do_downsample, p, current_depth, target_depth)

if __name__ == "__main__":
    main()
