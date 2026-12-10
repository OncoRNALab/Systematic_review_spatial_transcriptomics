#!/bin/bash
#SBATCH --job-name=xyzseq_stats
#SBATCH -D /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq
#SBATCH --output=/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq/Scripts/rowsums_spatial_not_singlecell.out
#SBATCH --error=/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq/Scripts/rowsums_spatial_not_singlecell.err
#SBATCH --time=4:00:00
#SBATCH --mem=120G
#SBATCH --cpus-per-task=4

cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq 2>/dev/null || cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq 2>/dev/null

module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_files_spatial ./Stats_underTissue ./gene_summary_underTissue

if [ "$#" -gt 0 ]; then
    python3 /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq/Scripts/rowsums_spatial_not_singlecell.py "$@"
else
    for input_file in /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq/*.h5ad; do
        if [ -f "$input_file" ]; then
            python3 /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/XYZeq/Scripts/rowsums_spatial_not_singlecell.py "$input_file"
        fi
    done
fi
