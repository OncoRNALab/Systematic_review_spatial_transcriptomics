#!/bin/bash
#SBATCH -J count_table_WellST_Tissue_covered
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST
#SBATCH --mem=32G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST/Scripts/HVD_stats_Well-ST_Tissue_covered.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST/Scripts/HVD_stats_Well-ST_Tissue_covered.err

# Set working directory
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Well-ST

module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

# If specific arguments passed, process them; otherwise process all sample folders in current directory
if [ "$#" -ge 2 ]; then
    python ./Scripts/HVD_stats_Well-ST_tissue_covered.py "$1" "$2"
elif [ "$#" -eq 1 ]; then
    python ./Scripts/HVD_stats_Well-ST_tissue_covered.py "$1"
else
    python ./Scripts/HVD_stats_Well-ST_tissue_covered.py .
fi
