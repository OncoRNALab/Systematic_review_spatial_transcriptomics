#!/bin/bash
#SBATCH -J pixelseq_rowsums_biomni
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq/
#SBATCH --mem=60G
#SBATCH --ntasks-per-node=1
#SBATCH -t 06:00:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq/Scripts/pixelseq_rowsums_biomni.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq/Scripts/pixelseq_rowsums_biomni.err

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq 2>/dev/null || cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Pixel-seq 2>/dev/null || true

module load SciPy-bundle/2025.07-gfbf-2025b 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

python ./Scripts/rowsumsV2.py "$@"
