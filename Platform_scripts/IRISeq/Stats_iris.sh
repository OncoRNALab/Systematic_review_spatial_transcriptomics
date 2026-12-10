#!/bin/bash
#SBATCH -J count_table_IRIS
#SBATCH -D /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/IRIS3_HVD
#SBATCH --mem=32G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/IRIS3_HVD/Scripts/count_table_IRIS.out
#SBATCH -e /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/IRIS3_HVD/Scripts/count_table_IRIS.err

cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/IRIS3_HVD 2>/dev/null || cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/IRIS3_HVD 2>/dev/null

module load scanpy/1.10.4-foss-2024a

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

python -u ./Scripts/Stats_iris.py "${1:-.}"
