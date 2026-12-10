# Systematic review spatial transcriptomics
This repository contains the used scripts for the analyses performed in the systematic review of sequencing-based spatial transcriptomics platforms.

## Part 1: Calculation & data-analysis of the normalized capture performance metric.

### A. Features under tissue **surface area corrected** capture performance

**Capture_performance/surface_corrected:** Contains the data and R script used to generate the visualisations.

    - capture_performance_data.xlsx
    - capture_performance_surface_only.Rmd

### B. Features under tissue **surface area corrected** AND **depth corrected** capture performance

**Capture_performance/surfaceANDdepth_corrected:**

## Part 2: Calculation & data-analysis of the captured genes.

**Platform_scripts:** Per platform, a custom script was created that calculates the number of UMIs and genes per spot as well as the number of UMIs per gene and in how many spots this gene was picked up. These scripts are located in the folder 'Platform_scripts'.

**Gene_metric/gene_correlation:** Contains the scripts used to calculate the pairwise correlations between samples and summarise per platform.

    - submit_gene_metric.sh
    - gene_metric_matrix.R
    - heatmap_gene_metric.R
    - submit_gene_metric_summary.sh
    - gene_metric_matrix_summary.R

**Gene_metric/gene_content:** Contains the scripts used to calculate the pairwise Jaccard metric & Overlap coëfficient between samples and summarise per platform.

    - submit_gene_content.sh
    - gene_content_upset.R
    - submit_gene_content_summary.sh
    - gene_content_summary.R

**Gene_metric/biotypes:** Contains the scripts used to calculate the average biotype composition over tissue replicates per platform.

    - submit_biotypes.sh
    - biotypes.R

**Gene_metric/cumulative_contribution:** Contains the scripts used to calculate the ranked cumulative contribution of the UMIs per gene over tissue replicates per platform.

    - submit_cumulative_constribution.sh
    - cumulative_contribution.R

**Gene_metric/ensembl_annotion:** Contains the rds-objects with the used ensembl annotations. 

    - biotype_cache_mouse.rds
    - enemble_gene_cache_biomart.rds

**Gene_metric/genes_underTissue:** Contains calculated number of UMIs and spots per gene for each sample, including a sample annotation table.
    - annotation_gene_metric.xlsx
    - [sample].csv
