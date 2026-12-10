#!/usr/bin/env python
"""Align Seq-Scope transcript coordinates to image pixel coordinates."""

import argparse
from pathlib import Path

import cv2
import numpy as np
import pandas as pd


def parse_inline_points(values):
    if values is None:
        return None
    if len(values) != 8:
        raise ValueError("Inline points require exactly 8 numbers: x1 y1 x2 y2 x3 y3 x4 y4")
    arr = np.asarray(values, dtype=np.float32).reshape(4, 2)
    return arr


def read_points_file(path):
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Point file not found: {path}")
    df = pd.read_csv(path, sep=None, engine="python", comment="#")
    if {"x", "y"}.issubset({c.lower() for c in df.columns}):
        col_map = {c.lower(): c for c in df.columns}
        pts = df[[col_map["x"], col_map["y"]]].to_numpy(dtype=np.float32)
    else:
        pts = df.iloc[:, :2].to_numpy(dtype=np.float32)
    if pts.shape[0] != 4 or pts.shape[1] != 2:
        raise ValueError(f"Expected exactly 4 rows with x,y coordinates in {path}")
    return pts


def load_points(inline, file_path, label):
    if inline is not None and file_path is not None:
        raise ValueError(f"Provide either --{label}-points or --{label}-points-file, not both.")
    if inline is None and file_path is None:
        raise ValueError(f"You must provide --{label}-points or --{label}-points-file.")
    if inline is not None:
        return parse_inline_points(inline)
    return read_points_file(file_path)


def main():
    parser = argparse.ArgumentParser(
        description="Align transcript (nm) coordinates to image pixel space using 4 matched fiducials.",
    )
    parser.add_argument("--transcripts", required=True, help="Input transcript TSV (must contain X and Y columns).")
    parser.add_argument(
        "--seq-points",
        type=float,
        nargs=8,
        metavar=("X1", "Y1", "X2", "Y2", "X3", "Y3", "X4", "Y4"),
        help="Four flow-cell points in nanometers, in the same order as image points.",
    )
    parser.add_argument(
        "--seq-points-file",
        help="CSV/TSV with 4 flow-cell points (columns x,y or first two columns).",
    )
    parser.add_argument(
        "--img-points",
        type=float,
        nargs=8,
        metavar=("X1", "Y1", "X2", "Y2", "X3", "Y3", "X4", "Y4"),
        help="Four image points in pixels, in the same order as sequence points.",
    )
    parser.add_argument(
        "--img-points-file",
        help="CSV/TSV with 4 image points (columns x,y or first two columns).",
    )
    parser.add_argument(
        "--output",
        default="aligned_transcripts_with_pixels.tsv",
        help="Output TSV with added pixel_x and pixel_y columns.",
    )
    args = parser.parse_args()

    seq_pts = load_points(args.seq_points, args.seq_points_file, "seq")
    img_pts = load_points(args.img_points, args.img_points_file, "img")

    matrix, inliers = cv2.estimateAffinePartial2D(seq_pts, img_pts)
    if matrix is None:
        raise RuntimeError("Could not estimate affine transform. Check fiducial order and values.")

    print("Alignment successful.")
    print("Transformation matrix (seq_nm -> image_pixels):")
    print(matrix)
    print(f"Inliers used: {int(inliers.sum()) if inliers is not None else 'N/A'} / 4")

    df = pd.read_csv(args.transcripts, sep="\t")
    if "X" not in df.columns or "Y" not in df.columns:
        raise ValueError("Input transcript file must contain columns named X and Y.")

    coords = df[["X", "Y"]].to_numpy(dtype=np.float64)
    hom_coords = np.hstack([coords, np.ones((coords.shape[0], 1), dtype=np.float64)])
    projected_pixels = hom_coords @ matrix.T
    df["pixel_x"] = projected_pixels[:, 0]
    df["pixel_y"] = projected_pixels[:, 1]

    out_path = Path(args.output)
    df.to_csv(out_path, sep="\t", index=False)
    print(f"Saved aligned transcripts to: {out_path.resolve()}")


if __name__ == "__main__":
    main()