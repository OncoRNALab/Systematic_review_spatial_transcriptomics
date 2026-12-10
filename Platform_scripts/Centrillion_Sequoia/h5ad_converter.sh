#!/bin/bash

#SBATCH --job-name=colsums_h5ad_ST_Centrillion
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/
#SBATCH --mem=40G
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --output=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/Scripts/colsums_%j.out
#SBATCH --error=/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/Scripts/colsums_%j.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion 2>/dev/null || cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion 2>/dev/null || true

module load scanpy/1.9.8-foss-2023a 2>/dev/null || module load scanpy 2>/dev/null || true

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/ST_Centrillion/Scripts/h5ad_converter.py "$@"
