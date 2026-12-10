#!/usr/bin/env python3
"""
Manual filter for spatial transcriptomics rowsums CSV.

Filters spots by a minimum total UMI cutoff and outputs the
remaining spots in standard format (barcode, total, n).

Usage:
    python manual_filter.py <rowsums_csv> --min-total <cutoff>

Example:
    python manual_filter.py ./Stats_files/GSM5212844_Liver_SeqScope_rowsums.csv \
        --min-total 10
"""

import sys
import os
import argparse
import pandas as pd


def main():
    ap = argparse.ArgumentParser(
        description="Filter spots by minimum total UMI cutoff")
    ap.add_argument("rowsums_file",
                    help="Input rowsums CSV with columns: barcode, total, n")
    ap.add_argument("--min-total", type=float, required=True,
                    help="Minimum total UMIs to keep a spot (required)")
    ap.add_argument("--out-dir", default="./filter",
                    help="Output directory (default: ./filter)")
    args = ap.parse_args()

    if not os.path.exists(args.rowsums_file):
        sys.exit(f"Error: file not found: {args.rowsums_file}")

    os.makedirs(args.out_dir, exist_ok=True)

    df = pd.read_csv(args.rowsums_file)
    print(f"Loaded {len(df):,} spots from {args.rowsums_file}")

    # Validate expected columns
    for col in ["barcode", "total"]:
        if col not in df.columns:
            sys.exit(f"Error: expected column '{col}' not found. "
                     f"Columns: {list(df.columns)}")

    n_before = len(df)
    df = df[df["total"] >= args.min_total].copy()
    n_removed = n_before - len(df)

    print(f"Removed {n_removed:,} spots with total < {args.min_total:g} "
          f"({100 * n_removed / n_before:.1f}%)")
    print(f"Remaining: {len(df):,} spots")

    # Ensure integer columns are clean
    df["total"] = df["total"].astype(int)
    if "n" in df.columns:
        df["n"] = df["n"].astype(int)

    # Standard output: barcode, total, n
    out_cols = ["barcode", "total"]
    if "n" in df.columns:
        out_cols.append("n")

    base = os.path.basename(args.rowsums_file)
    sample = os.path.splitext(base)[0]
    out_file = os.path.join(args.out_dir, f"{sample}_filtered.csv")
    df[out_cols].to_csv(out_file, index=False)

    print(f"Done! Filtered CSV saved to {out_file}")


if __name__ == "__main__":
    main()
