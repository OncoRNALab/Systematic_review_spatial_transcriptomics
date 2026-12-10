#!/usr/bin/env python
"""Create an HSV-based tissue mask and filter aligned transcripts."""

import argparse
from pathlib import Path

import cv2
import numpy as np
import pandas as pd


def parse_point_pair(values, label):
    if values is None:
        return None
    if len(values) != 4:
        raise ValueError(f"{label} must contain 4 numbers: x1 y1 x2 y2")
    return np.array([[values[0], values[1]], [values[2], values[3]]], dtype=np.float64)


def main():
    parser = argparse.ArgumentParser(description="Generate tissue mask and keep only transcripts under tissue.")
    parser.add_argument("--image", required=True, help="H&E image path (TIFF/PNG/JPG).")
    parser.add_argument("--aligned-transcripts", required=True, help="Aligned transcript TSV with pixel_x/pixel_y.")
    parser.add_argument("--mask-output", default="tissue_mask.png", help="Binary tissue mask output image.")
    parser.add_argument("--filtered-output", default="transcripts_tissue_only.tsv", help="Filtered transcript TSV.")
    parser.add_argument(
        "--saturation-diagnostic-output",
        default="diagnostic_saturation_channel.png",
        help="Equalized saturation diagnostic image.",
    )
    parser.add_argument(
        "--kernel-size",
        type=int,
        default=9,
        help="Odd kernel size for morphological cleanup (default: 9).",
    )
    
    # NEW ARGUMENTS FOR CALIBRATION CONTROL
    parser.add_argument(
        "--sat-method",
        choices=["otsu", "manual"],
        default="otsu",
        help="Thresholding method for saturation: 'otsu' or 'manual' (default: 'otsu')."
    )
    parser.add_argument(
        "--s-min",
        type=int,
        default=20,
        help="Manual saturation threshold (0-255). Only used if --sat-method is 'manual' (default: 20)."
    )
    
    parser.add_argument(
        "--img-distance-points",
        type=float,
        nargs=4,
        metavar=("X1", "Y1", "X2", "Y2"),
        help="Two image points (pixels) used to estimate pixel size.",
    )
    parser.add_argument(
        "--seq-distance-points",
        type=float,
        nargs=4,
        metavar=("X1", "Y1", "X2", "Y2"),
        help="Matching two flow-cell points (nm) used to estimate pixel size.",
    )
    args = parser.parse_args()

    if args.kernel_size < 1 or args.kernel_size % 2 == 0:
        raise ValueError("--kernel-size must be a positive odd integer.")

    img_color = cv2.imread(args.image, cv2.IMREAD_COLOR)
    if img_color is None:
        raise FileNotFoundError(f"Could not load image at {args.image}")
    print(f"Loaded image with shape: {img_color.shape}")

    hsv = cv2.cvtColor(img_color, cv2.COLOR_BGR2HSV)
    _, s_channel, v_channel = cv2.split(hsv)

    print("\n--- Saturation diagnostics ---")
    print(f"min={s_channel.min()} max={s_channel.max()} mean={s_channel.mean():.2f}")
    visual_s = cv2.equalizeHist(s_channel)
    cv2.imwrite(args.saturation_diagnostic_output, visual_s)
    print(f"Saved diagnostic image: {Path(args.saturation_diagnostic_output).resolve()}")

    # Thresholding Saturation Channel based on User Method
    if args.sat_method == "otsu":
        print("\nCalculating Saturation threshold via Otsu...")
        sat_thresh, saturation_mask = cv2.threshold(
            s_channel, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU
        )
        print(f"Saturation threshold (Otsu): {sat_thresh}")
    else:
        print(f"\nUsing Manual Saturation threshold: {args.s_min}")
        sat_thresh, saturation_mask = cv2.threshold(
            s_channel, args.s_min, 255, cv2.THRESH_BINARY
        )

    # Brightness (Value) always uses Inverse Otsu to dump pure white glass
    print("Calculating Brightness threshold via Inverse Otsu...")
    val_thresh, brightness_mask = cv2.threshold(
        v_channel, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU
    )
    print(f"Brightness threshold (Otsu): {val_thresh}")

    mask = cv2.bitwise_and(saturation_mask, brightness_mask)
    kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (args.kernel_size, args.kernel_size))
    mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel)
    mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, kernel)
    cv2.imwrite(args.mask_output, mask)
    print(f"Saved tissue mask: {Path(args.mask_output).resolve()}")

    print("\nFiltering transcripts by mask...")
    df = pd.read_csv(args.aligned_transcripts, sep="\t")
    required_cols = {"pixel_x", "pixel_y"}
    if not required_cols.issubset(df.columns):
        raise ValueError("Aligned transcript file must contain pixel_x and pixel_y columns.")

    img_h, img_w = mask.shape
    in_bounds = (
        (df["pixel_x"] >= 0)
        & (df["pixel_x"] < img_w - 0.5)
        & (df["pixel_y"] >= 0)
        & (df["pixel_y"] < img_h - 0.5)
    )
    df_in_bounds = df[in_bounds].copy()

    px = np.round(df_in_bounds["pixel_x"].to_numpy()).astype(int)
    py = np.round(df_in_bounds["pixel_y"].to_numpy()).astype(int)
    px = np.clip(px, 0, img_w - 1)
    py = np.clip(py, 0, img_h - 1)

    mask_values = mask[py, px]
    df_tissue = df_in_bounds[mask_values == 255].copy()
    df_tissue.to_csv(args.filtered_output, sep="\t", index=False)

    print(f"Original transcripts: {len(df):,}")
    print(f"In image bounds:      {len(df_in_bounds):,}")
    print(f"Under tissue mask:    {len(df_tissue):,}")
    print(f"Saved filtered TSV:   {Path(args.filtered_output).resolve()}")

    img_dist_pts = parse_point_pair(args.img_distance_points, "img-distance-points")
    seq_dist_pts = parse_point_pair(args.seq_distance_points, "seq-distance-points")
    if img_dist_pts is not None or seq_dist_pts is not None:
        if img_dist_pts is None or seq_dist_pts is None:
            raise ValueError(
                "To estimate physical scale, provide both --img-distance-points and --seq-distance-points."
            )
        dist_px = float(np.linalg.norm(img_dist_pts[0] - img_dist_pts[1]))
        dist_nm = float(np.linalg.norm(seq_dist_pts[0] - seq_dist_pts[1]))
        if dist_px == 0:
            raise ValueError("Image distance points are identical; cannot compute pixel size.")
        nanometers_per_pixel = dist_nm / dist_px
        pixel_size_mm = nanometers_per_pixel / 1_000_000
        tissue_pixel_count = int(np.sum(mask == 255))
        tissue_area_mm2 = tissue_pixel_count * (pixel_size_mm ** 2)
        print("\n--- Physical scale estimate ---")
        print(f"1 pixel = {nanometers_per_pixel:.2f} nm ({nanometers_per_pixel / 1000:.4f} um)")
        print(f"Tissue area = {tissue_area_mm2:.4f} mm^2")


if __name__ == "__main__":
    main()


# ==============================================================================
# SECTION 2: SIMPLE SCRIPT VERSION WITH COORD RESOLUTION (FOR DIRECT EXECUTION)
# ==============================================================================
# Use this block if you want to run the script directly in your IDE without CLI args.

# --- CONFIGURATION DIALS ---
IMG_PATH = "10XN3-B08C-mouse-hne.tif"
SAT_METHOD = "manual"  # Change to "otsu" to use automatic calculation
S_MIN = 20             # Only active if SAT_METHOD is set to "manual"
KERNEL_SIZE = 9        # Size of morphological cleanup filter
# ---------------------------

print(f"\n--- Running simple script in '{SAT_METHOD.upper()}' mode ---")
img_color = cv2.imread(IMG_PATH, cv2.IMREAD_COLOR)

if img_color is None:
    raise FileNotFoundError(f"Could not load image at {IMG_PATH}")

hsv = cv2.cvtColor(img_color, cv2.COLOR_BGR2HSV)
h_channel, s_channel, v_channel = cv2.split(hsv)

print("\n--- Diagnostic Stats ---")
print(f"Saturation channel min value: {s_channel.min()}")
print(f"Saturation channel max value: {s_channel.max()}")
print(f"Saturation channel mean value: {s_channel.mean():.2f}")

visual_s = cv2.equalizeHist(s_channel)
cv2.imwrite("diagnostic_saturation_channel.png", visual_s)

# Threshold Saturation according to preference
if SAT_METHOD == "otsu":
    print("\nCalculating automatic Otsu threshold...")
    otsu_thresh, saturation_mask = cv2.threshold(s_channel, 0, 255, cv2.THRESH_BINARY + cv2.THRESH_OTSU)
    print(f"Otsu determined Saturation Threshold is: {otsu_thresh}")
else:
    print(f"\nApplying Manual Saturation Threshold (s_min = {S_MIN})...")
    _, saturation_mask = cv2.threshold(s_channel, S_MIN, 255, cv2.THRESH_BINARY)

# Brightness mask (Inverse Otsu)
otsu_v_thresh, brightness_mask = cv2.threshold(v_channel, 0, 255, cv2.THRESH_BINARY_INV + cv2.THRESH_OTSU)
print(f"Otsu determined Brightness (Value) Threshold is: {otsu_v_thresh}")

# Intersect & Clean up
mask = cv2.bitwise_and(saturation_mask, brightness_mask)
kernel = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (KERNEL_SIZE, KERNEL_SIZE))
mask = cv2.morphologyEx(mask, cv2.MORPH_CLOSE, kernel) 
mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, kernel)  

cv2.imwrite("tissue_mask_finetuned_copy.png", mask)
print("Saved 'tissue_mask_finetuned_copy.png'.")

# Filter
print("\nFiltering transcripts...")
df = pd.read_csv("aligned_transcripts_with_pixels.tsv", sep="\t")
img_h, img_w = mask.shape

in_bounds = (
    (df['pixel_x'] >= 0) & (df['pixel_x'] < img_w - 0.5) &
    (df['pixel_y'] >= 0) & (df['pixel_y'] < img_h - 0.5)
)
df_in_bounds = df[in_bounds].copy()

px = np.round(df_in_bounds['pixel_x'].values).astype(int)
py = np.round(df_in_bounds['pixel_y'].values).astype(int)
px = np.clip(px, 0, img_w - 1)
py = np.clip(py, 0, img_h - 1)

mask_values = mask[py, px]
df_tissue = df_in_bounds[mask_values == 255].copy()

print(f" -> Original transcripts: {len(df)}")
print(f" -> Transcripts remaining under tissue: {len(df_tissue)}")

df_tissue.to_csv("transcripts_tissue_only_copy.tsv", sep="\t", index=False)
print("Done!")

# Area resolution calculations
img_pt_1 = np.array([789.30, 1002.92])
img_pt_2 = np.array([5732.88, 1004.53])
seq_pt_1 = np.array([4535819, 5017067])     
seq_pt_2 = np.array([8317312, 5014629])   

dist_px = np.linalg.norm(img_pt_1 - img_pt_2)
dist_nm = np.linalg.norm(seq_pt_1 - seq_pt_2)
nanometers_per_pixel = dist_nm / dist_px
pixel_size_mm = nanometers_per_pixel / 1_000_000

tissue_pixel_count = np.sum(mask == 255)
tissue_area_mm2 = tissue_pixel_count * (pixel_size_mm ** 2)

print(f"\nOne pixel is equal to: {nanometers_per_pixel:.2f} nm ({nanometers_per_pixel/1000:.4f} µm)")
print(f"Total Physical Tissue Area: {tissue_area_mm2:.4f} mm²")