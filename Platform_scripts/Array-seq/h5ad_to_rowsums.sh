#!/bin/bash
#SBATCH --job-name=h5ad_to_rowsums
#SBATCH --time=02:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=65gb
#SBATCH --output=./Scripts/h5ad_to_rowsums.out
#SBATCH --error=./Scripts/h5ad_to_rowsums.err

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

ml load scanpy/1.10.4-foss-2024a

python ./Scripts/h5ad_to_rowsums.py "$1"
