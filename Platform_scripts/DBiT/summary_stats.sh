#!/bin/bash
#PBS -N summary_stats_DBiT
#PBS -o /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/Scripts/summary_stats_DBiT.out
#PBS -e /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/Scripts/summary_stats_DBiT.err
#PBS -l mem=16gb
#PBS -l walltime=0:10:00
#PBS -l nodes=1:ppn=4

# Print header
echo -e "Sample\tAverage_genes\tMedian_genes\tMin_genes\tMax_genes\tAverage_total_reads\tMedian_total_reads\tMin_total_reads\tMax_total_reads\tTotal_reads"

for sample in /data/gent/vo/000/gvo00027/projects/Spatial/review_ST/DBiT/Stats_files/*_stats.csv; do
    sample_name=$(basename "$sample" _stats.csv)

# Calculate the average, total, min and max reads (single pass over column $2)
read average_reads total_reads min_reads max_reads < <(awk -F',' 'NR>1 {sum+=$2; count++; if (min=="" || $2<min) min=$2; if (max=="" || $2>max) max=$2} END {if (count>0) print sum/count, sum, min, max}' "$sample")
# Calculate the median genes
median_reads=$(awk -F',' 'NR>1 {print $2}' "$sample" | sort -n | awk '{
        arr[NR]=$1
    } 
    END {
        if (NR == 0) exit
        if (NR % 2 == 1) {
            print arr[(NR + 1) / 2]
        } else {
            print (arr[NR / 2] + arr[(NR / 2) + 1]) / 2.0
        }
    }')
# Calculate the average, min and max genes
read average_genes min_genes max_genes < <(awk -F',' 'NR>1 {sum+=$3; count++; if (min=="" || $3<min) min=$3; if (max=="" || $3>max) max=$3} END {if (count>0) print sum/count, min, max}' "$sample")
# Calculate the median total reads
median_genes=$(awk -F',' 'NR>1 {print $3}' "$sample" | sort -n | awk '{
        arr[NR]=$1
    } 
    END {
        if (NR == 0) exit
        if (NR % 2 == 1) {
            print arr[(NR + 1) / 2]
        } else {
            print (arr[NR / 2] + arr[(NR / 2) + 1]) / 2.0
        }
    }')



echo -e "${sample_name}\t${average_genes}\t${median_genes}\t${min_genes}\t${max_genes}\t${average_reads}\t${median_reads}\t${min_reads}\t${max_reads}\t${total_reads}"
done