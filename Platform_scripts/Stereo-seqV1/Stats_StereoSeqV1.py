import pandas as pd
import sys
import os
import glob

# 1. Get input path(s) from command line or process all files in Input/
if len(sys.argv) > 1:
    input_files = [os.path.abspath(p) for p in sys.argv[1:]]
else:
    input_dir = os.path.abspath("Input")
    input_files = sorted(glob.glob(os.path.join(input_dir, "*_GEM_bin1.tsv")))
    if not input_files:
        input_files = sorted(glob.glob(os.path.join(input_dir, "*.tsv")))

if not input_files:
    print("Error: No input files found.")
    sys.exit(1)

for input_path in input_files:
    if not os.path.exists(input_path):
        print(f"Error: file not found: {input_path}")
        continue

    # 2. Extract sample ID (everything before _GEM_bin1.tsv)
    filename = os.path.basename(input_path)
    if "_GEM_bin1.tsv" in filename:
        sample_id = filename.rsplit("_GEM_bin1.tsv", 1)[0]
    else:
        sample_id = filename.split("_")[0]

    print(f"Calculating stats for: {sample_id}...")
    print(f"  input: {input_path}")

    # Determine base directory
    parent_dir = os.path.dirname(os.path.abspath(input_path))
    if os.path.basename(parent_dir) == "Input":
        base_dir = os.path.dirname(parent_dir)
    else:
        base_dir = "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1"
        if not os.path.exists(base_dir):
            base_dir = os.path.abspath(".")

    stats_under_tissue_dir = os.path.join(base_dir, "Stats_underTissue")
    gene_summary_dir = os.path.join(base_dir, "gene_summary_underTissue")

    os.makedirs(stats_under_tissue_dir, exist_ok=True)
    os.makedirs(gene_summary_dir, exist_ok=True)

    stats_under_tissue_output = os.path.join(stats_under_tissue_dir, f"{sample_id}_stats.csv")
    gene_summary_output = os.path.join(gene_summary_dir, f"{sample_id}_gene_summary.csv")

    # 3. Load the data, ignoring any "#" header lines
    with open(input_path, "r") as f:
        first_line = ""
        for line in f:
            if not line.startswith("#"):
                first_line = line
                break

    header_cols = [c.strip() for c in first_line.strip().split("\t")]
    if "MIDCounts" in header_cols:
        count_col = "MIDCounts"
    elif "MIDCount" in header_cols:
        count_col = "MIDCount"
    else:
        count_col = header_cols[3]

    df = pd.read_csv(input_path, sep="\t", comment="#",
                     usecols=["geneID", "x", "y", count_col])

    # Filter positive counts
    valid_df = df[df[count_col] > 0].copy()

    # 4. Merge column 2 (x) and 3 (y) by separator "x"
    valid_df["coords"] = valid_df["x"].astype(str) + "x" + valid_df["y"].astype(str)

    # 5. Calculate spot stats (all spots are under tissue)
    summary = valid_df.groupby("coords")[count_col].agg(
        total="sum",
        n="count"
    )
    summary.index.name = "barcode"
    summary = summary.reset_index()

    summary.to_csv(stats_under_tissue_output, index=False)
    print(f"  Spot stats saved to:")
    print(f"    - {stats_under_tissue_output}")

    # 6. Calculate gene summary
    gene_summary = valid_df.groupby("geneID").agg(
        times_detected=(count_col, "sum"),
        n_spots=("coords", "nunique")
    ).reset_index().rename(columns={"geneID": "gene"})
    gene_summary = gene_summary[gene_summary["times_detected"] > 0]
    gene_summary = gene_summary.sort_values(by="times_detected", ascending=False)

    gene_summary.to_csv(gene_summary_output, index=False)
    print(f"  Total distinct genes detected: {len(gene_summary)}")
    print(f"  Gene summary saved to: {gene_summary_output}")
    print(f"Done for {sample_id}.\n")
