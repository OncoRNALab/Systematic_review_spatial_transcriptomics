#!/bin/bash

#SBATCH -J colsums_HVD
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq/
#SBATCH --mem=30G
#SBATCH --ntasks-per-node=1
#SBATCH -t 1:59:00
#SBATCH --mail-user=hanne.vandroogenbroeck@ugent.be
#SBATCH --mail-type=FAIL
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq/colsums_%j.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq/colsums_%j.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq 2>/dev/null || cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/SlideSeq/Scripts/colsums.py "$@"
