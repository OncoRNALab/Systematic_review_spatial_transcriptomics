#!/bin/bash
#PBS -o /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/Seq-Scope_OG/filter/aggregate.out
#PBS -e /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/Seq-Scope_OG/filter/aggregate.err
#PBS -l mem=16gb
#PBS -l walltime=1:00:00
#PBS -l nodes=1:ppn=4


###############################################################################
# run_aggregate_results.sh
# Loads required modules and runs aggregate_results.R to combine per-sample
# metrics_INFLECTION.tsv rows into cross-platform summary tables and plots.
#
# Run this AFTER all inflection_filter.R (inflection.sh) jobs have completed.
###############################################################################
set -euo pipefail

## ---- Load modules ------------------------------------------------------
ml load RStudio-Server/2025.09.2+418-foss-2025a-R-4.5.1
module load R/4.5.1-gfbf-2025a
module load R-bundle-Bioconductor/3.22-foss-2025a-R-4.5.1

## ---- Move into the scripts directory ------------------------------------
cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/Seq-Scope_OG/filter/

## ---- Set output directory (same one used by run_knee_filter.sh) ----------
OUTDIR="./Output_inflection/"
METRICS="${OUTDIR}/metrics_INFLECTION.tsv"

if [ ! -f "$METRICS" ]; then
    echo "Metrics file not found: $METRICS -- run knee_filter.R first." >&2
    exit 1
fi

n_rows=$(($(wc -l < "$METRICS") - 1))
echo "Found $n_rows sample row(s) in $METRICS"

## ---- Run aggregation -------------------------------------------------------
Rscript aggregate_results.R \
    --metrics "$METRICS" \
    --outdir "$OUTDIR" \
    --method INFLECTION \
    --samples_per_page 24

echo "=== Aggregation done ==="