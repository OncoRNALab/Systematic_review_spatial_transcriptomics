#!/bin/bash

#SBATCH -J colsums_Stereo-seqV1
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/
#SBATCH --mem=120G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/Scripts/Stats_StereoSeqV1.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/Scripts/Stats_StereoSeqV1.err

#Ensure you are in the directory where the input file is located
cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1

module load SciPy-bundle/2025.07-gfbf-2025b

mkdir -p ./Stats_underTissue ./gene_summary_underTissue

#If arguments are passed, process those specific files; otherwise process all files in Input/
if [ "$#" -gt 0 ]; then
    python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/Scripts/Stats_StereoSeqV1.py "$@"
else
    for input_file in /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/Input/*_GEM_bin1.tsv; do
        if [ -f "$input_file" ]; then
            python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Stereo-seqV1/Scripts/Stats_StereoSeqV1.py "$input_file"
        fi
    done
fi
