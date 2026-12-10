#!/bin/bash

#SBATCH -J colsums_TC_HVD
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST/
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST/Scripts/colsums_tissue_covered.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST/Scripts/colsums_tissue_covered.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST

module load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_tissue_covered ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/NovaST/Scripts/colsums_tissue_covered.py "$@"
