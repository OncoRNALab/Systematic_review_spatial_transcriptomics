#!/bin/bash
#SBATCH --job-name=gene_metric_summary
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=04:00:00
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric/Scripts/gene_metric_summary_%j.log
#
# Usage (run from any folder; the Scripts/ log folder must exist):
#   sbatch Scripts/submit_gene_metric_summary.sh [tissue_type|all] [extra arguments for gene_metric_matrix_summary.R]
#
# Examples:
#   sbatch Scripts/submit_gene_metric_summary.sh all
#   sbatch Scripts/submit_gene_metric_summary.sh "olfactory bulb,brain,liver,kidney,spleen,embryo" --species Mouse
#   sbatch Scripts/submit_gene_metric_summary.sh all --area_unit mm2

set -euo pipefail

BASE_DIR="/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric"
R_MODULE="R-bundle-Bioconductor/3.23-foss-2026.1-R-4.6.1"

TISSUE="all"
if [ "$#" -ge 1 ]; then
  # If the first argument does not start with --, treat it as tissue type
  if [[ "$1" != --* ]]; then
    TISSUE="$1"
    shift
  fi
fi

cd "$BASE_DIR"
echo "Working directory: $(pwd)"
echo "Selected tissue types: ${TISSUE}"
if [ "$#" -gt 0 ]; then
  echo "Additional arguments: $*"
fi

[ -d Stats_underTissue_all ] || { echo "Missing folder Stats_underTissue_all" >&2; exit 1; }
ls annotation_gene_metric* >/dev/null 2>&1 || { echo "Missing annotation_gene_metric file" >&2; exit 1; }

module load "$R_MODULE"
Rscript --version

Rscript Scripts/gene_metric_matrix_summary.R \
  --base_dir "$BASE_DIR" \
  --data_dir Stats_underTissue_all \
  --out_dir Plots_gene_metric_summary \
  --tissue_type "$TISSUE" \
  "$@"

echo "Gene metric summary analysis completed successfully!"

