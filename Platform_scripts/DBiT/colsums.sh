#!/bin/bash

#SBATCH -J colsums_DBiT
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/colsums.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/colsums.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT

module load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_files ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/Scripts/colsums_DBiT.py "$1"
