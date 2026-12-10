#!/bin/bash
set -euo pipefail

STATS_DIR="./Stats_files"
TISSUE_DIR="."                     # folder containing *_barcodes_under_tissue_annot.tsv
OUT_DIR="./Stats_under_tissue"
mkdir -p "$OUT_DIR"

for stats_file in "$STATS_DIR"/*_stats.csv; do
    fname=$(basename "$stats_file")
    gsm_id="${fname%%_stats.csv}"          # e.g. GSM4067523

    # find the matching tissue annotation file for this GSM ID
    tissue_file=$(ls "$TISSUE_DIR"/${gsm_id}_*barcodes_under_tissue_annot.tsv 2>/dev/null | head -1)

    if [[ -z "$tissue_file" ]]; then
        echo "WARNING: no tissue annotation file found for $gsm_id, skipping."
        continue
    fi

    out_file="${OUT_DIR}/${gsm_id}_stats_under_tissue.csv"
    tmp_bc="/tmp/${gsm_id}_valid_bc.txt"

    # build barcode keys (spot_x + x + spot_y) from tissue file, skipping header
    awk -F'\t' 'NR>1 {print $1"x"$2}' "$tissue_file" > "$tmp_bc"

    # keep header + only rows whose bc is in the valid set
    awk -F',' -v bcfile="$tmp_bc" '
        BEGIN {
            while ((getline line < bcfile) > 0) valid[line] = 1
        }
        NR==1 {print; next}
        ($1 in valid) {print}
    ' "$stats_file" > "$out_file"

    rm -f "$tmp_bc"

    n_total=$(( $(wc -l < "$stats_file") - 1 ))
    n_kept=$(( $(wc -l < "$out_file") - 1 ))
    echo "$gsm_id: kept $n_kept / $n_total barcodes -> $out_file"
done

echo "Done. Filtered files written to $OUT_DIR"
