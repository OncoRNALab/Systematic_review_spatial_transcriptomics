#!/bin/bash
#SBATCH --job-name=biotypes
#SBATCH --output=Scripts/biotypes_%j.log
#SBATCH --error=Scripts/biotypes_%j.log
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G

# =============================================================================
# Submit script for biotypes.R
#
# Usage (from /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric):
#   sbatch Scripts/submit_biotypes.sh
#   sbatch Scripts/submit_biotypes.sh "all" --species Mouse
#   sbatch Scripts/submit_biotypes.sh "Brain,Liver" --species Mouse --top_n 2000
#   sbatch Scripts/submit_biotypes.sh --tissue_type all --species Mouse --offline TRUE
# =============================================================================

set -euo pipefail

# Ensure working directory is Gene_metric root (parent of Scripts/ when run from Scripts/)
if [[ -f "./Scripts/biotypes.R" ]]; then
  WORK_DIR="$(pwd)"
elif [[ -f "./biotypes.R" ]]; then
  WORK_DIR="$(cd .. && pwd)"
else
  WORK_DIR="/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Gene_metric"
fi
cd "$WORK_DIR"

if ! command -v Rscript >/dev/null 2>&1; then
  if command -v ml >/dev/null 2>&1; then
    ml load R-bundle-Bioconductor 2>/dev/null || ml load R 2>/dev/null || true
  elif command -v module >/dev/null 2>&1; then
    module load R-bundle-Bioconductor 2>/dev/null || module load R 2>/dev/null || true
  fi
fi

if ! command -v Rscript >/dev/null 2>&1; then
  echo "ERROR: Rscript not found in PATH. Please load the appropriate R module in submit_biotypes.sh." >&2
  exit 1
fi

if [[ $# -eq 0 ]]; then
  ARGS=(--tissue_type all)
elif [[ "$1" == --* ]]; then
  ARGS=("$@")
else
  TISSUE_TYPE="$1"
  shift
  ARGS=(--tissue_type "$TISSUE_TYPE" "$@")
fi

echo "Working directory: $WORK_DIR"
echo "Rscript: $(which Rscript)"
Rscript --version
echo "Running: Rscript ./Scripts/biotypes.R ${ARGS[*]}"

Rscript ./Scripts/biotypes.R "${ARGS[@]}"

