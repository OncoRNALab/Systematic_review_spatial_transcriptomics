#!/usr/bin/env Rscript
###############################################################################
# gmm_filter.R
# Standalone GMM-based low-UMI spot filtering for spatial transcriptomics.
#
# Method:
#   - Transform UMIs with log1p.
#   - Fit G=1 and G=2 Gaussian mixture models via mclust. Primary model is
#     unequal-variance "V" (allows background and signal components to have
#     different spreads). If "V" fails to converge (returns NULL or NA BIC,
#     which can happen on near-degenerate distributions like subcellular
#     Stereo-seq), fall back to equal-variance "E" model.
#   - BIC model selection: only apply a filter if G=2 is strongly preferred
#     (dBIC >= threshold). If G=1 is preferred or dBIC < threshold, the
#     distribution is unimodal and GMM filtering is not applicable.
#   - When G=2 is selected: the lower-mean component is background. The decision
#     boundary is the LOCAL MINIMUM (valley) of the mixture density between the
#     two component means. If no strict valley exists (shoulder case), fall back
#     to the intersection of the two component densities. Back-transform to UMI
#     scale and keep spots with UMI >= threshold.
#   - For very large datasets (> subsample_n spots), the GMM is fit on a random
#     subsample (set.seed(42) for reproducibility) and the learned threshold is
#     applied to all spots.
#
# Usage:
#   Rscript gmm_filter.R --input <path.csv> --outdir <dir> \
#       [--subsample_n 200000] [--dbic_thresh 10]
#
# Input: CSV with 3 columns (spot/barcode ID, UMI count, gene count), header row.
# Output:
#   <outdir>/filtered_<sample>_GMM.csv   -- passing spot list
#   <outdir>/metrics_GMM.tsv             -- appended metrics row
#   <outdir>/stats_<sample>_GMM.tsv      -- per-sample summary stats
#   <outdir>/figures/<sample>_diagnostics_GMM.png           -- 6-panel linear
#   <outdir>/figures/<sample>_diagnostics_GMM_logscale.png  -- 6-panel log10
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

ensure_packages(c("data.table", "mclust", "vioplot"))

## ---- Parse CLI arguments ----------------------------------------------------
opts <- parse_args()
if (is.null(opts$input) || is.null(opts$outdir)) {
  stop("Usage: Rscript gmm_filter.R --input <path.csv> --outdir <dir> ",
       "[--subsample_n 200000] [--dbic_thresh 10]")
}
input_path    <- opts$input
outdir        <- opts$outdir
subsample_n   <- as.integer(ifelse(is.null(opts$subsample_n), 200000, opts$subsample_n))
dbic_thresh   <- as.numeric(ifelse(is.null(opts$dbic_thresh), 10, opts$dbic_thresh))

sample_name <- tools::file_path_sans_ext(basename(input_path))

## ---- Valley-finding decision boundary ---------------------------------------
# Finds the cutoff between two GMM components by locating the local minimum
# (valley) of the mixture density between the component means. Falls back to
# the intersection of the two component densities if no strict valley exists.
find_valley_cutoff <- function(m2) {
  mu  <- m2$parameters$mean
  ord <- order(mu)
  mu1 <- mu[ord[1]]
  mu2 <- mu[ord[2]]

  sigsq <- m2$parameters$variance$sigmasq
  sd1 <- sqrt(if (length(sigsq) > 1) sigsq[ord[1]] else sigsq[1])
  sd2 <- sqrt(if (length(sigsq) > 1) sigsq[ord[2]] else sigsq[1])

  p1 <- m2$parameters$pro[ord[1]]
  p2 <- m2$parameters$pro[ord[2]]

  grid_x <- seq(mu1, mu2, length.out = 1000)
  dens_y <- p1 * dnorm(grid_x, mean = mu1, sd = sd1) +
            p2 * dnorm(grid_x, mean = mu2, sd = sd2)

  min_idx <- which.min(dens_y)

  if (min_idx > 1 && min_idx < 1000) {
    log_cutoff <- grid_x[min_idx]
    boundary_method <- "GMM local minimum (valley)"
  } else {
    diff_y <- abs(p1 * dnorm(grid_x, mean = mu1, sd = sd1) -
                  p2 * dnorm(grid_x, mean = mu2, sd = sd2))
    inter_idx <- which.min(diff_y)
    log_cutoff <- grid_x[inter_idx]
    boundary_method <- "GMM intersection (no distinct valley)"
  }

  list(
    log_cutoff = log_cutoff,
    cutoff     = expm1(log_cutoff),
    method     = boundary_method,
    mu1        = expm1(mu1),
    mu2        = expm1(mu2)
  )
}

## ---- Helper: fit GMM with V->E fallback ------------------------------------
# Tries the unequal-variance "V" model first. If it returns NULL or NA BIC
# (convergence failure on near-degenerate data, e.g. subcellular Stereo-seq
# with median 2 UMIs), falls back to equal-variance "E" model.
# Returns list(m1, m2, bic1, bic2, dbic, model_used).
fit_gmm_with_fallback <- function(x_fit, dbic_thresh) {
  # Try V model first
  message("  Fitting GMM (G=1 and G=2, unequal-variance V model)...")
  m1_v <- mclust::Mclust(x_fit, G = 1, modelNames = "V", verbose = FALSE)
  m2_v <- mclust::Mclust(x_fit, G = 2, modelNames = "V", verbose = FALSE)
  bic1_v <- as.numeric(m1_v$BIC)
  bic2_v <- as.numeric(m2_v$BIC)

  # Check for valid BIC: must be length>0 and not NA
  # (mclust returns NULL BIC when the model fails to converge, which becomes
  # numeric(0) after as.numeric(), and is.na(numeric(0)) returns logical(0)
  # which crashes in an if statement)
  if (length(bic2_v) > 0 && !is.na(bic2_v)) {
    dbic_v <- bic2_v - bic1_v
    message(sprintf("  BIC(G=1)=%.1f  BIC(G=2)=%.1f  dBIC=%.1f  [V model]",
                    bic1_v, bic2_v, dbic_v))
    return(list(m1 = m1_v, m2 = m2_v, bic1 = bic1_v, bic2 = bic2_v,
                dbic = dbic_v, model_used = "V"))
  }

  # V model failed: fall back to E model
  message("  V model returned NULL/NA BIC; falling back to equal-variance E model...")
  m1_e <- mclust::Mclust(x_fit, G = 1, modelNames = "E", verbose = FALSE)
  m2_e <- mclust::Mclust(x_fit, G = 2, modelNames = "E", verbose = FALSE)
  bic1_e <- as.numeric(m1_e$BIC)
  bic2_e <- as.numeric(m2_e$BIC)
  dbic_e <- bic2_e - bic1_e
  message(sprintf("  BIC(G=1)=%.1f  BIC(G=2)=%.1f  dBIC=%.1f  [E model fallback]",
                  bic1_e, bic2_e, dbic_e))
  return(list(m1 = m1_e, m2 = m2_e, bic1 = bic1_e, bic2 = bic2_e,
              dbic = dbic_e, model_used = "E"))
}

## ---- Run GMM filter ---------------------------------------------------------
message(sprintf("=== GMM filtering: %s (subsample_n=%d, dBIC_thresh=%g) ===",
                 sample_name, subsample_n, dbic_thresh))

dt <- load_data(input_path)
umi <- dt$umi
n <- length(umi)

x <- log1p(umi)

# Subsample for model fitting if very large
if (n > subsample_n) {
  set.seed(42)
  idx <- sample.int(n, subsample_n)
  x_fit <- x[idx]
  message(sprintf("  Subsampled %d -> %d for GMM fitting", n, subsample_n))
} else {
  x_fit <- x
}

# Fit GMM with V->E fallback
fit <- fit_gmm_with_fallback(x_fit, dbic_thresh)
m2   <- fit$m2
bic2 <- fit$bic2
dbic <- fit$dbic

# BIC gate: only filter if G=2 is strongly preferred
# Also guard against NULL/NA from the E model fallback
if (length(bic2) == 0 || is.na(bic2) || dbic < dbic_thresh) {
  keep <- rep(TRUE, n)
  thr_umi <- 0
  note <- sprintf("no bimodality (dBIC=%.1f < %g); GMM not applicable [%s model]",
                  ifelse(length(dbic) > 0, dbic, NA), dbic_thresh, fit$model_used)
  message(sprintf("  %s", note))
} else {
  # G=2 selected: find valley-based decision boundary
  res <- find_valley_cutoff(m2)
  thr_umi <- res$cutoff
  keep <- umi >= thr_umi
  note <- sprintf("%s [%s model]", res$method, fit$model_used)
  message(sprintf("  %s: cutoff=%.2f UMI  (peak1=%.2f, peak2=%.2f)",
                  res$method, thr_umi, res$mu1, res$mu2))
}

## ---- Save results and diagnostic plots --------------------------------------
save_results(dt, keep, outdir, "GMM", sample_name, thr_umi, note)
plot_diagnostics(umi, dt$genes, keep, outdir, "GMM", sample_name, thr_umi)

message("=== Done ===")
