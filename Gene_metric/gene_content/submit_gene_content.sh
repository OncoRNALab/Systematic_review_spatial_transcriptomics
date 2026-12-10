#!/bin/bash
#SBATCH --job-name=gene_content
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=00:30:00
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric/Scripts/gene_content_%j.log
#
# Usage (the Scripts/ log folder must exist):
#   sbatch Scripts/submit_gene_content.sh "<Tissue_type | comma list | all>" [extra arguments for gene_content_upset.R]
#
# Examples:
#   sbatch Scripts/submit_gene_content.sh "Brain"
#   sbatch Scripts/submit_gene_content.sh "Brain" --top_n 100
#   sbatch Scripts/submit_gene_content.sh "Brain" --top_n 200
#   sbatch Scripts/submit_gene_content.sh "Brain" --top_pct 5        # top 5% most expressed genes
#   sbatch Scripts/submit_gene_content.sh "Brain" --species "Mouse" --min_umis 10 --min_spots 3
#   sbatch Scripts/submit_gene_content.sh all --nintersects 25

set -euo pipefail

BASE_DIR="/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric"
R_MODULE="R-bundle-Bioconductor/3.23-foss-2026.1-R-4.6.1"

if [ "$#" -lt 1 ]; then
  echo "Usage: sbatch Scripts/submit_gene_content.sh <Tissue_type|all> [extra args]" >&2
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
Rscript -e 'if (!requireNamespace("UpSetR", quietly = TRUE)) stop("UpSetR is not installed in this R: install.packages(\"UpSetR\")")'

Rscript Scripts/gene_content_upset.R \
  --base_dir "$BASE_DIR" \
  --data_dir Stats_underTissue_all \
  --out_dir Plots_gene_content \
  --tissue_type "$TISSUE" \
  "$@"

echo "Done"
