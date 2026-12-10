#!/bin/bash
#SBATCH -J count_table_Visium
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Visium
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Visium/Scripts/count_table_Visium.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Visium/Scripts/count_table_Visium.err

# Set working directory
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Visium

# Load Scanpy
module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

# Run python script
if [ $# -eq 0 ]; then
    python Scripts/Stats_Visium.py /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Visium/Input
else
    python Scripts/Stats_Visium.py "$@"
fi
