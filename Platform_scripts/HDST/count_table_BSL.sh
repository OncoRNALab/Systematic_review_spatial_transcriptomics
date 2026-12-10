#!/bin/bash

#SBATCH -J colsums_HVD
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST/
#SBATCH --mem=30G
#SBATCH --ntasks-per-node=1
#SBATCH -t 1:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST/count_table_%j.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST/count_table_%j.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST
ml load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_under_tissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/HDST/Scripts/count_tablev2.py "$@"