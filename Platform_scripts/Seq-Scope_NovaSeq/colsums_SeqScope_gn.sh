#!/bin/bash

#SBATCH -J colsums_SeqScope_gn
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel/Scripts/colsums.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel/Scripts/colsums.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel 2>/dev/null || cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/12773392/deep_pixel/Scripts/colsums_SeqScope_gn.py "$@"
