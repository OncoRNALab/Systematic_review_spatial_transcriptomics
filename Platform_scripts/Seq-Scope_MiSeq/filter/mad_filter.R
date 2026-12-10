#!/usr/bin/env Rscript
###############################################################################
# mad_filter.R
# Standalone MAD-based low-UMI spot filtering for spatial transcriptomics.
#
# Method:
#   - Transform UMIs with log1p to handle right-skew.
#   - Compute median and MAD (with normal-consistency factor 1.4826) on log1p scale.
#   - Lower threshold (log scale): median - k * MAD.
#   - Back-transform: threshold_UMI = exp(threshold_log) - 1.
#   - Keep spots with UMI >= threshold_UMI.
#   - Edge case: if threshold <= 0, no low outliers detectable relative to the
#     bulk distribution; remove nothing and flag the sample.
#
# Usage:
#   Rscript mad_filter.R --input <path.csv> --outdir <dir> [--k 3]
#
# Input: CSV with 3 columns (spot/barcode ID, UMI count, gene count), header row.
# Output:
#   <outdir>/filtered_<sample>_MAD.csv    -- passing spot list
#   <outdir>/metrics_MAD.tsv              -- appended metrics row
#   <outdir>/stats_<sample>_MAD.tsv       -- per-sample summary stats
#   <outdir>/figures/<sample>_diagnostics_MAD.png          -- 6-panel linear
#   <outdir>/figures/<sample>_diagnostics_MAD_logscale.png -- 6-panel log10
###############################################################################

## ---- Setup ------------------------------------------------------------------
script_dir <- tryCatch({
  args0 <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args0, value = TRUE)
  if (length(file_arg) > 0) {
    dirname(sub("^--file=", "", file_arg[1]))
  } else {
    "."
  }
}, error = function(e) ".")

source(file.path(script_dir, "common_utils.R"))

# Load packages (vioplot needed for diagnostic plots)
ensure_packages(c("data.table", "vioplot"))

## ---- Parse CLI arguments ----------------------------------------------------
opts <- parse_args()
if (is.null(opts$input) || is.null(opts$outdir)) {
  stop("Usage: Rscript mad_filter.R --input <path.csv> --outdir <dir> [--k 3]")
}
input_path <- opts$input
outdir     <- opts$outdir
k          <- as.numeric(ifelse(is.null(opts$k), 3, opts$k))

sample_name <- tools::file_path_sans_ext(basename(input_path))

## ---- Run MAD filter ---------------------------------------------------------
message(sprintf("=== MAD filtering: %s (k=%g) ===", sample_name, k))

dt <- load_data(input_path)
umi <- dt$umi

# Log1p transform
x <- log1p(umi)
med <- median(x)
mad_val <- median(abs(x - med))
mad_scaled <- mad_val * 1.4826  # normal-consistency factor

# Threshold on log scale, back-transform to UMI scale
thr_log <- med - k * mad_scaled
thr_umi <- expm1(thr_log)  # exp(thr_log) - 1

# Edge case: threshold <= 0 => no low outliers relative to bulk
if (thr_umi <= 0) {
  keep <- rep(TRUE, length(umi))
  note <- "threshold<=0; no low outliers relative to bulk; nothing removed"
} else {
  keep <- umi >= thr_umi
  note <- NA_character_
}

message(sprintf("  median(log1p)=%.3f  MAD=%.3f  threshold_UMI=%.2f", med, mad_scaled, thr_umi))

## ---- Save results and diagnostic plots --------------------------------------
save_results(dt, keep, outdir, "MAD", sample_name, thr_umi, note)
plot_diagnostics(umi, dt$genes, keep, outdir, "MAD", sample_name, thr_umi)

message("=== Done ===")
