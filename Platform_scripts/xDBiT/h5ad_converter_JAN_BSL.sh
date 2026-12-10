#!/bin/bash

#SBATCH -J h5ad_converter_JAN
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT/Scripts/h5ad_converter_JAN.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT/Scripts/h5ad_converter_JAN.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT

module load scanpy/1.9.8-foss-2023a

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

#Execute the script using a relative path or absolute path
if [ "$#" -gt 0 ]; then
    python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT/Scripts/h5ad_converter_JAN.py "$@"
else
    for input_file in /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT/*.h5ad; do
        if [ -f "$input_file" ]; then
            python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/xDBiT/Scripts/h5ad_converter_JAN.py "$input_file"
        fi
    done
fi
