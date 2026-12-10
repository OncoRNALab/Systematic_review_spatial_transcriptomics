#!/usr/bin/env python3
"""
Filter rowsums CSV: remove spots with total UMI count below a threshold.

Reads the 3-column CSV (barcode, total, n), keeps only rows where
total >= --min-total, and writes the result to the output directory
with '_filtered' appended to the input basename.

Usage:
    python manual_filter.py <rowsums.csv> --min-total N [--out-dir DIR]

Example:
    python ./filter/manual_filter.py ./Stats_files_HVD/mouse_testis_rowsums.csv --min-total 4089

Output:
    <out-dir>/<basename>_filtered.csv  (default out-dir: Output_manual_filter)
"""

import sys
import os
import argparse
import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Filter rowsums CSV by minimum total UMI count")
    parser.add_argument("rowsums_csv", help="input CSV (barcode, total, n)")
    parser.add_argument("--min-total", type=float, required=True,
                        help="minimum total UMI count to keep a spot")
    parser.add_argument("--out-dir", default="Output_manual_filter",
                        help="output directory (default: Output_manual_filter)")
    args = parser.parse_args()

    csv_path = args.rowsums_csv
    min_total = args.min_total

    # ---- Load CSV -------------------------------------------------------
    try:
        df = pd.read_csv(csv_path)
    except FileNotFoundError:
        print(f"Error: CSV file not found at '{csv_path}'", file=sys.stderr)
        sys.exit(1)

    if "total" not in df.columns:
        print("Error: CSV missing required column 'total'.", file=sys.stderr)
        sys.exit(1)

    if df.empty:
        print("Error: CSV is empty.", file=sys.stderr)
        sys.exit(1)

    n_loaded = len(df)
    print(f"Loaded {n_loaded:,} rows from {csv_path}")

    # ---- Filter ---------------------------------------------------------
    df_filtered = df[df["total"] >= min_total].copy()
    n_kept = len(df_filtered)
    n_removed = n_loaded - n_kept
    pct_removed = 100.0 * n_removed / n_loaded if n_loaded > 0 else 0.0

    print(f"Removed {n_removed:,} spots with total < {min_total} "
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
