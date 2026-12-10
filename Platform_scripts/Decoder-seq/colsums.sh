#!/bin/bash

#SBATCH -J colsums_HVD
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/
#SBATCH --mem=19G
#SBATCH --ntasks-per-node=1
#SBATCH -t 1:59:00
#SBATCH --mail-user=hanne.vandroogenbroeck@ugent.be
#SBATCH --mail-type=FAIL
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/colsums.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/colsums.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq

mkdir -p ./gene_summary_underTissue

ml load SciPy-bundle/2026.05-gfbf-2026.1

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Decoder-seq/Scripts/colsumsv3.py "$@"
