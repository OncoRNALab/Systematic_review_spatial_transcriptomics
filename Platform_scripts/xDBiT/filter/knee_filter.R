#!/usr/bin/env Rscript
###############################################################################
# knee_filter.R
# Knee/inflection point filtering for spatial transcriptomics using
# DropletUtils::barcodeRanks().
#
# Method:
#   - Uses DropletUtils::barcodeRanks() to identify the knee and inflection
#     points on the barcode rank plot (log10(rank) vs log10(UMI)).
#   - barcodeRanks() fits a smooth.spline to the log-log curve and identifies:
#       * Knee point: where signed curvature is minimized (second derivative).
#         In newer versions, a curve-tracing windowed algorithm is used.
#       * Inflection point: where the first derivative is minimized.
#   - Only barcodes with total UMI > lower are considered for knee/inflection
#     detection. The lower threshold is set adaptively: default 100, but
#     reduced to max(1, floor(0.1 * max_umi)) when max_umi < 100 (e.g.
#     subcellular Stereo-seq bins with very low per-bin counts).
#   - The user selects which cutoff to apply via --cutoff (or --get, an
#     accepted alias) set to knee or inflection.
#   - Spots with UMI >= threshold are retained.
#
# Usage:
#   Rscript knee_filter.R --input <path.csv> --outdir <dir> [--cutoff knee]
#                         [--lower <int>] [--get <knee|inflection>]
#
# Input: CSV with 3 columns (spot/barcode ID, UMI count, gene count), header row.
# Output (KEE = "KNEE" or "INFLECTION" depending on --cutoff/--get):
#   <outdir>/filtered_<sample>_<KEE>.csv    -- passing spot list
#   <outdir>/metrics_<KEE>.tsv              -- appended metrics row (all samples)
#   <outdir>/stats_<KEE>.tsv                -- appended before/after stats (all samples)
#   <outdir>/figures/<sample>_diagnostics_<KEE>.png          -- 6-panel linear
#   <outdir>/figures/<sample>_diagnostics_<KEE>_logscale.png -- 6-panel log10
#   <outdir>/figures/barcode_rank_<sample>_<KEE>.png         -- barcode rank plot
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

# CRAN packages
ensure_packages(c("data.table", "vioplot"))
# Bioconductor packages
ensure_bioc("DropletUtils")

## ---- Parse CLI arguments ----------------------------------------------------
opts <- parse_args()
if (is.null(opts$input) || is.null(opts$outdir)) {
  stop("Usage: Rscript knee_filter.R --input <path.csv> --outdir <dir> ",
       "[--cutoff knee] [--lower <int>]")
}
input_path  <- opts$input
outdir      <- opts$outdir

# --get is accepted as an alias for --cutoff. If both are given, --cutoff wins.
cutoff_opt  <- if (!is.null(opts$cutoff)) opts$cutoff else opts$get
cutoff_type <- ifelse(is.null(cutoff_opt), "knee", tolower(cutoff_opt))

lower_arg   <- if (is.null(opts$lower)) NA else as.integer(opts$lower)

sample_name <- tools::file_path_sans_ext(basename(input_path))

## ---- Run knee filter --------------------------------------------------------
message(sprintf("=== KNEE filtering (barcodeRanks): %s (cutoff=%s) ===",
                sample_name, cutoff_type))

dt <- load_data(input_path)
umi <- dt$umi
n <- length(umi)
max_umi <- max(umi)

# Determine lower threshold for barcodeRanks
# Default is 100, but for platforms with very low max UMI (e.g. subcellular
# Stereo-seq bins with max=47), we need to scale down to have enough points.
if (!is.na(lower_arg)) {
  lower <- lower_arg
  message(sprintf("  Using user-specified lower=%d", lower))
} else {
  lower <- 100
  if (max_umi < 100) {
    # Scale to 10% of max UMI, minimum 1
    lower <- max(1, floor(0.1 * max_umi))
    message(sprintf("  max_umi=%d < 100; scaling lower from 100 to %d",
                    max_umi, lower))
  }
}

# barcodeRanks expects a matrix where colSums() gives per-barcode totals.
# We construct a 1 x N matrix (1 gene, N barcodes) where each entry is the
# spot's UMI count. colSums() of this matrix returns the UMI totals.
message(sprintf("  Running barcodeRanks() on %d spots (lower=%d)...", n, lower))
m <- matrix(umi, nrow = 1, ncol = n, dimnames = list("umi", NULL))

br <- DropletUtils::barcodeRanks(m, lower = lower, df = 20)

# Extract knee and inflection from metadata
knee_umi       <- metadata(br)$knee
inflection_umi <- metadata(br)$inflection

message(sprintf("  barcodeRanks results: knee=%.2f  inflection=%.2f",
                knee_umi, inflection_umi))

# Select cutoff
if (cutoff_type == "knee") {
  thr_umi <- knee_umi
  note <- sprintf("barcodeRanks knee (lower=%d)", lower)
} else if (cutoff_type == "inflection") {
  thr_umi <- inflection_umi
  note <- sprintf("barcodeRanks inflection (lower=%d)", lower)
} else {
  stop("Invalid --cutoff/--get value. Use 'knee' or 'inflection'.")
}

# Method label drives all output filenames (KNEE or INFLECTION), so results
# from each cutoff type are kept separate and clearly named.
method_label <- toupper(cutoff_type)

message(sprintf("  Selected cutoff (%s): threshold_UMI=%.2f", cutoff_type, thr_umi))

# Keep spots with UMI >= threshold
keep <- umi >= thr_umi

## ---- Save results and plots -------------------------------------------------
save_results(dt, keep, outdir, method_label, sample_name, thr_umi, note)
plot_diagnostics(umi, dt$genes, keep, outdir, method_label, sample_name, thr_umi)

# Barcode rank plot (method-specific diagnostic)
# Prepare log10 rank/umi for plotting
umi_sorted <- sort(umi, decreasing = TRUE)
log_rank <- log10(seq_len(n))
log_umi  <- log10(umi_sorted)

n_before <- n
n_after <- sum(keep)
pct_removed <- round(100 * (1 - n_after / n_before), 1)
plot_barcode_rank(log_rank, log_umi, knee_umi, inflection_umi,
                  outdir, method_label, sample_name, n_before, n_after, pct_removed)

message("=== Done ===")
