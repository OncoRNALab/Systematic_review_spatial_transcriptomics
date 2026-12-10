#!/bin/bash
#SBATCH --job-name=cum_contribution
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=00:30:00
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric/Scripts/cum_contribution_%j.log
#
# Usage (the Scripts/ log folder must exist):
#   sbatch Scripts/submit_cumulative_contribution.sh "<Tissue_type | comma list | all>" [extra arguments for cumulative_contribution.R]
# Examples:
#   sbatch Scripts/submit_cumulative_contribution.sh "Brain"
#   sbatch Scripts/submit_cumulative_contribution.sh all --species "Mouse"
#   sbatch Scripts/submit_cumulative_contribution.sh "Brain" --common_fraction 0.8 --min_umis 10 --min_spots 3

set -euo pipefail

BASE_DIR="/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric"
R_MODULE="R-bundle-Bioconductor/3.23-foss-2026.1-R-4.6.1"          # edit to the exact R module on the cluster (check with: module avail R)

if [ "$#" -lt 1 ]; then
  echo "Usage: sbatch Scripts/submit_cumulative_contribution.sh <Tissue_type|all> [extra args]" >&2
  exit 1
fi
TISSUE="$1"; shift

cd "$BASE_DIR"
echo "Working directory: $(pwd)"
echo "Tissue type: ${TISSUE}"

[ -d Stats_underTissue_all ] || { echo "Missing folder Stats_underTissue_all" >&2; exit 1; }
ls annotation_gene_metric* >/dev/null 2>&1 || { echo "Missing annotation_gene_metric file" >&2; exit 1; }

module load "$R_MODULE"
Rscript --version

Rscript Scripts/cumulative_contribution.R \
  --base_dir "$BASE_DIR" \
  --data_dir Stats_underTissue_all \
  --out_dir Plots_cumulative_contribution \
  --tissue_type "$TISSUE" \
  "$@"

echo "Done"
