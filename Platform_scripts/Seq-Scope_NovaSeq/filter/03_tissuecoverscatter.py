#!/usr/bin/env python
"""Generate a high-resolution QC scatter plot from tissue-filtered transcripts."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description="Create QC scatter plot from filtered transcripts.")
    parser.add_argument("--input", default="transcripts_tissue_only.tsv", help="Filtered transcript TSV.")
    parser.add_argument(
        "--output",
        default="tissue_transcripts_scatter_highres.png",
        help="Output PNG path.",
    )
    parser.add_argument("--point-size", type=float, default=0.02, help="Scatter marker size.")
    parser.add_argument("--alpha", type=float, default=0.1, help="Scatter alpha transparency.")
    parser.add_argument("--dpi", type=int, default=300, help="Output DPI.")
    parser.add_argument(
        "--figure-size",
        type=float,
        nargs=2,
        default=[16.0, 16.0],
        metavar=("WIDTH", "HEIGHT"),
        help="Figure size in inches.",
    )
    args = parser.parse_args()

    print(f"Loading {args.input}...")
    df = pd.read_csv(args.input, sep="\t")
    if "pixel_x" not in df.columns or "pixel_y" not in df.columns:
        raise ValueError("Input file must contain pixel_x and pixel_y columns.")
    print(f"Loaded {len(df):,} transcripts.")

    fig, ax = plt.subplots(figsize=tuple(args.figure_size), dpi=args.dpi)
    ax.scatter(
        df["pixel_x"],
        df["pixel_y"],
        s=args.point_size,
        c="#1f77b4",
        alpha=args.alpha,
        rasterized=True,
    )
    ax.invert_yaxis()
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(f"Tissue-Filtered Transcripts ({len(df):,} molecules)")
    ax.set_xlabel("H&E Image X (Pixels)")
    ax.set_ylabel("H&E Image Y (Pixels)")
    ax.grid(True, linestyle="--", alpha=0.15)

    out_path = Path(args.output)
    fig.savefig(out_path, dpi=args.dpi, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved plot: {out_path.resolve()}")


if __name__ == "__main__":
    main()