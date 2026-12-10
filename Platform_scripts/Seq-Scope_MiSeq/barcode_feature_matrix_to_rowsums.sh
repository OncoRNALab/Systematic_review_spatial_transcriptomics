#!/bin/bash
#SBATCH -J rowsums_seqscope
#SBATCH -D /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG
#SBATCH --mem=64G
#SBATCH --ntasks-per-node=1
#SBATCH -t 2:00:00
#SBATCH -o /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG/Scripts/rowsums_seqscope_%j.out
#SBATCH -e /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG/Scripts/rowsums_seqscope_%j.err

cd /kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG 2>/dev/null || cd /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-scope/seq-scope_OG 2>/dev/null || true

module load SciPy-bundle/2026.05-gfbf-2026.1 2>/dev/null || module load SciPy-bundle 2>/dev/null || true

mkdir -p ./Stats_files ./Stats_underTissue ./gene_summary_underTissue

python ./Scripts/barcode_feature_matrix_to_rowsums.py "${@:-.}"
