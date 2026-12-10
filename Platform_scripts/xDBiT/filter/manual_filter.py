#!/usr/bin/env python3
"""
Filter rowsums CSV: remove spots with total UMI count < 5.

Reads a 3-column CSV (barcode, total, n) — produced by any of the
count_table / matrix_stats / h5ad_converter scripts — keeps only rows
where total >= 5, and writes the result to a filter/ subdirectory
with '_filtered' appended to the input basename.

Usage:
    python filter_rowsums.py <rowsums.csv> [--out-dir DIR] [--min-total 5]

Example:
    python filter_rowsums.py ./Stats_files/GSM6320934_37_38_A2_hqimages_rowsums_nonzero.csv

Output:
    filter/<basename>_filtered.csv
"""

import sys
import os
import argparse
import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Filter rowsums CSV: remove spots with total UMI < threshold")
    parser.add_argument("rowsums_csv", help="input CSV (barcode, total, n)")
    parser.add_argument("--out-dir", default="filter",
                        help="output directory (default: filter)")
    parser.add_argument("--min-total", type=int, default=5,
                        help="minimum total UMI count to keep (default: 5)")
    args = parser.parse_args()

    csv_path = args.rowsums_csv

    # ---- Load CSV -------------------------------------------------------
    try:
        df = pd.read_csv(csv_path)
    except FileNotFoundError:
        print(f"Error: CSV file not found at '{csv_path}'", file=sys.stderr)
        sys.exit(1)

    if "total" not in df.columns:
        print("Error: CSV missing required column 'total'.", file=sys.stderr)
        print(f"  Found columns: {list(df.columns)}", file=sys.stderr)
        sys.exit(1)

    if df.empty:
        print("Error: CSV is empty.", file=sys.stderr)
        sys.exit(1)

    n_loaded = len(df)
    print(f"Loaded {n_loaded:,} rows from {csv_path}")

    # ---- Filter ---------------------------------------------------------
    df_filtered = df[df["total"] >= args.min_total].copy()
    n_kept = len(df_filtered)
    n_removed = n_loaded - n_kept
    pct_removed = 100.0 * n_removed / n_loaded if n_loaded > 0 else 0.0

    print(f"Removed {n_removed:,} spots with total < {args.min_total} "
          f"({pct_removed:.1f}%)")
    print(f"Remaining: {n_kept:,} spots")

    if n_kept == 0:
        print("Warning: all rows were filtered out. "
              "Writing empty CSV with headers.", file=sys.stderr)

    # ---- Save -----------------------------------------------------------
    os.makedirs(args.out_dir, exist_ok=True)
    base = os.path.basename(csv_path)
    stem = os.path.splitext(base)[0]
    output_file = os.path.join(args.out_dir, stem + "_filtered.csv")

    df_filtered.to_csv(output_file, index=False)
    print(f"Done! Filtered CSV saved to {output_file}")


if __name__ == "__main__":
    main()
