#!/bin/bash
#SBATCH -J count_table_MAGICseq
#SBATCH -D /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq
#SBATCH --mem=16G
#SBATCH --ntasks-per-node=1
#SBATCH -t 11:59:00
#SBATCH -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/count_table_MAGICseq.out
#SBATCH -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/count_table_MAGICseq.err

cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/non-filtered-count-tables
module load scanpy/1.9.8-foss-2023a

mkdir -p /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/Stats_underTissue \
         /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/gene_summary_underTissue

CURRENT_DEPTH=${1:-""}
TARGET_DEPTH=${2:-""}

SAMPLES=(
    "Mouse_Adult_Organ_T9_70_50um/Cerebellum/raw"
    "Mouse_Adult_Organ_T9_70_50um/Olfactory_bulb/raw"
    "Mouse_Embryo_M9_150_20um/E17-1/raw"
    "Mouse_Embryo_M9_150_20um/P0-1/raw"
    "Mouse_Embryo_M9_150_20um/P4-1/raw"
)

for prefix in "${SAMPLES[@]}"; do
    echo "Processing sample: $prefix"

    if [[ -n "$CURRENT_DEPTH" && -n "$TARGET_DEPTH" ]]; then
        python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/Scripts/BSL_MAGICseq.py "$prefix" "$CURRENT_DEPTH" "$TARGET_DEPTH"
    else
        python /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/MAGIC-seq/Scripts/BSL_MAGICseq.py "$prefix"
    fi

    echo "  Done: $prefix"
done

echo "All samples processed."
