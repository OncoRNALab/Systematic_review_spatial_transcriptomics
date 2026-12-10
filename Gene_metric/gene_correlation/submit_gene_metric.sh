#!/bin/bash
#SBATCH --job-name=gene_metric
#SBATCH --cpus-per-task=4
#SBATCH --mem=64gb
#SBATCH --time=04:00:00
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric/Scripts/gene_metric_%j.log
#
# Usage, from any folder (the Scripts/ log folder must exist):
#   sbatch Scripts/submit_gene_metric.sh "<Tissue_type | comma list | all>" [extra arguments for gene_metric_matrix.R]
# Examples:
#   sbatch Scripts/submit_gene_metric.sh "Brain"
#   sbatch Scripts/submit_gene_metric.sh "Brain" --species "Mouse" --platforms "Visium,Visium HD"
#   sbatch Scripts/submit_gene_metric.sh all --area_unit mm2

set -euo pipefail

BASE_DIR="/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric"
R_MODULE="R-bundle-Bioconductor/3.23-foss-2026.1-R-4.6.1"          # edit to the exact R module on the cluster (check with: module avail R)

if [ "$#" -lt 1 ]; then
  echo "Usage: sbatch Scripts/submit_gene_metric.sh <Tissue_type|all> [extra args]" >&2
  exit 1
fi
TISSUE="$1"; shift

cd "$BASE_DIR"
echo "Working directory: $(pwd)"
echo "Tissue type: ${TISSUE}"
if [ "$#" -gt 0 ]; then
  echo "Additional arguments: $*"
fi

[ -d Stats_underTissue_all ] || { echo "Missing folder Stats_underTissue_all" >&2; exit 1; }
ls annotation_gene_metric* >/dev/null 2>&1 || { echo "Missing annotation_gene_metric file" >&2; exit 1; }

module load "$R_MODULE"
Rscript --version

Rscript Scripts/gene_metric_matrix.R \
  --base_dir "$BASE_DIR" \
  --data_dir Stats_underTissue_all \
  --out_dir Plots_gene_metric \
  --tissue_type "$TISSUE" \
  "$@"

echo "Done"
