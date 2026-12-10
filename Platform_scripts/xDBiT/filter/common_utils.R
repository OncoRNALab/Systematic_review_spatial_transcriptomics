###############################################################################
# common_utils.R

# THIS VERSION IS CHANGED BY HVD TO MAKE THE RESULTS MORE COMPREHENSIVE

# Shared utility functions for MAD, GMM, and KNEE low-UMI filtering scripts.
# Sourced by mad_filter.R, gmm_filter.R, knee_filter.R, and aggregate_results.R.
###############################################################################

## ---- Package management (CRAN) ---------------------------------------------
ensure_packages <- function(pkgs) {
  user_lib <- Sys.getenv("R_LIBS_USER")
  if (user_lib == "") {
    user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
  }
  if (!dir.exists(user_lib)) {
    dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  }
  .libPaths(c(user_lib, .libPaths()))
  
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing missing CRAN packages: ", paste(missing, collapse = ", "))
    repo <- getOption("repos")
    if (is.null(repo) || all(repo == "@CRAN@")) {
      repo <- "https://cloud.r-project.org"
    }
    install.packages(missing, lib = user_lib, repos = repo, quiet = TRUE)
    still_missing <- missing[!sapply(missing, requireNamespace, quietly = TRUE)]
    if (length(still_missing) > 0) {
      stop("Failed to install packages: ", paste(still_missing, collapse = ", "),
           "\nInstall manually in your HPC environment.")
    }
  }
  for (p in pkgs) {
    library(p, character.only = TRUE)
  }
  invisible(TRUE)
}

## ---- Package management (Bioconductor) -------------------------------------
# Installs and attaches Bioconductor packages via BiocManager.
# Ensures BiocManager itself is available first.
ensure_bioc <- function(pkgs) {
  user_lib <- Sys.getenv("R_LIBS_USER")
  if (user_lib == "") {
    user_lib <- file.path(Sys.getenv("HOME"), "R", "library")
  }
  if (!dir.exists(user_lib)) {
    dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
  }
  .libPaths(c(user_lib, .libPaths()))
  
  # Ensure BiocManager is available
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    message("Installing BiocManager from CRAN...")
    repo <- getOption("repos")
    if (is.null(repo) || all(repo == "@CRAN@")) {
      repo <- "https://cloud.r-project.org"
    }
    install.packages("BiocManager", lib = user_lib, repos = repo, quiet = TRUE)
  }
  
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing Bioconductor packages: ", paste(missing, collapse = ", "))
    BiocManager::install(missing, update = FALSE, ask = FALSE, lib = user_lib)
    still_missing <- missing[!sapply(missing, requireNamespace, quietly = TRUE)]
    if (length(still_missing) > 0) {
      stop("Failed to install Bioconductor packages: ", paste(still_missing, collapse = ", "),
           "\nInstall manually in your HPC environment.")
    }
  }
  for (p in pkgs) {
    library(p, character.only = TRUE)
  }
  invisible(TRUE)
}

## ---- Platform extraction ----------------------------------------------------
# Infers the platform label for a sample from its sample name, so that
# cross-platform aggregation/plotting can group and order samples sensibly.
# Update KNOWN_PLATFORMS whenever a new platform is added to the review.
KNOWN_PLATFORMS <- c(
  "StereoSeqV2", "StereoSeq", "XYZeq", "NovaST", "Array-seq", "xDBiT",
  "Seq-Scope", "Salus", "ST2016"
)

extract_platform <- function(sample_name) {
  # Match against known platform names first (longest first, so e.g.
  # "StereoSeqV2" is preferred over the shorter "StereoSeq").
  ordered <- KNOWN_PLATFORMS[order(-nchar(KNOWN_PLATFORMS))]
  for (p in ordered) {
    if (grepl(p, sample_name, ignore.case = TRUE, fixed = TRUE)) {
      return(p)
    }
  }
  # Fallback: assume platform is the 2nd underscore-delimited field, matching
  # the naming convention "<chip_id>_<platform>_<species>_<tissue>_<coords>"
  # e.g. "A02382D1_StereoSeqV2_m_brainFFPE1_0,22" -> "StereoSeqV2"
  parts <- strsplit(sample_name, "_")[[1]]
  if (length(parts) >= 2 && nzchar(parts[2])) {
    return(parts[2])
  }
  "Unknown"
}

## ---- Data loading -----------------------------------------------------------
load_data <- function(path) {
  if (!file.exists(path)) {
    stop("Input file not found: ", path)
  }
  dt <- data.table::fread(path)
  if (ncol(dt) < 3) {
    stop("Input file must have at least 3 columns (spot_id, umi, genes). Found: ",
         ncol(dt))
  }
  orig_names <- names(dt)[1:3]
  data.table::setnames(dt, names(dt)[1], "spot_id")
  data.table::setnames(dt, names(dt)[2], "umi")
  data.table::setnames(dt, names(dt)[3], "genes")
  dt[, umi := as.numeric(umi)]
  dt[, genes := as.numeric(genes)]
  dt <- dt[!is.na(umi)]
  attr(dt, "orig_names") <- orig_names
  dt
}

## ---- Save filtered results --------------------------------------------------
save_results <- function(dt, keep, outdir, method, sample_name, threshold, note) {
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  }
  
  filtered <- dt[keep, .(spot_id, umi, genes)]
  orig_names <- attr(dt, "orig_names")
  if (!is.null(orig_names) && length(orig_names) == 3) {
    data.table::setnames(filtered, c("spot_id", "umi", "genes"), orig_names)
  }
  filtered_path <- file.path(outdir, sprintf("filtered_%s_%s.csv", sample_name, method))
  data.table::fwrite(filtered, filtered_path)
  
  n_before    <- nrow(dt)
  n_after     <- sum(keep)
  n_removed   <- n_before - n_after
  pct_removed <- round(100 * n_removed / n_before, 2)
  
  umi_before <- dt$umi
  umi_after  <- dt$umi[keep]
  
  # Combined metrics + before/after stats, one row per sample, all platforms
  # appended to a single file.
  row <- data.table::data.table(
    sample            = sample_name,
    method            = method,
    threshold_umi     = round(threshold, 2),
    n_before          = n_before,
    n_after           = n_after,
    n_removed         = n_removed,
    pct_removed       = pct_removed,
    umi_min_before    = min(umi_before),
    umi_median_before = as.numeric(stats::median(umi_before)),
    umi_mean_before   = mean(umi_before),
    umi_max_before    = max(umi_before),
    umi_min_after     = if (n_after > 0) min(umi_after) else NA_real_,
    umi_median_after  = if (n_after > 0) as.numeric(stats::median(umi_after)) else NA_real_,
    umi_mean_after    = if (n_after > 0) mean(umi_after) else NA_real_,
    umi_max_after     = if (n_after > 0) max(umi_after) else NA_real_,
    note              = ifelse(is.na(note) || is.null(note), "", note)
  )
  
  metrics_path <- file.path(outdir, sprintf("metrics_%s.tsv", method))
  if (file.exists(metrics_path)) {
    data.table::fwrite(row, metrics_path, append = TRUE, sep = "\t")
  } else {
    data.table::fwrite(row, metrics_path, sep = "\t")
  }
  
  message(sprintf("[%s/%s] Filtered: %s -> %s spots (%.2f%% removed, threshold=%.2f UMI)",
                  method, sample_name, formatC(n_before, format = "d", big.mark = ","),
                  formatC(n_after, format = "d", big.mark = ","), pct_removed, threshold))
  invisible(list(filtered_path = filtered_path, metrics_path = metrics_path))
}

## ---- Subsample helper (for plotting large data) ----------------------------
# Subsamples a vector to at most cap points for rendering. Preserves
# distribution shape. Uses fixed seed for reproducibility.
sub_vec <- function(vals, cap = 100000) {
  if (length(vals) > cap) {
    set.seed(42)
    sample(vals, cap)
  } else {
    vals
  }
}

## ---- Diagnostic plotting (6-panel base-R layout) ---------------------------
# Generates two PNG files per sample, each with a 3x2 panel layout:
#   Row 1: Unique Genes  — histogram + violin
#   Row 2: UMIs before   — histogram + violin (with cutoff line)
#   Row 3: UMIs after    — histogram + violin
# One file on linear scale, one on log10 scale.
# Data is subsampled to <=100k points for rendering (distribution shape preserved).
# The "before" and "after" panels (rows 2 and 3) share one axis range, derived
# from the "before" distribution (which always contains "after" as a subset),
# so the two are directly, visually comparable within a sample.
plot_diagnostics <- function(umi, genes, keep, outdir, method, sample_name, threshold) {
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  }
  figdir <- file.path(outdir, "figures")
  if (!dir.exists(figdir)) {
    dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  }
  
  options(bitmapType = "cairo")
  
  n_before    <- length(umi)
  n_after     <- sum(keep)
  pct_removed <- round(100 * (1 - n_after / n_before), 1)
  umi_after   <- umi[keep]
  umi_median  <- median(umi, na.rm = TRUE)
  
  gene_stats <- list(
    median = median(genes, na.rm = TRUE),
    mean   = mean(genes, na.rm = TRUE),
    min    = min(genes, na.rm = TRUE),
    max    = max(genes, na.rm = TRUE)
  )
  umi_stats <- list(
    median = median(umi, na.rm = TRUE),
    mean   = mean(umi, na.rm = TRUE),
    min    = min(umi, na.rm = TRUE),
    max    = max(umi, na.rm = TRUE)
  )
  
  draw_panels <- function(umi_vals, genes_vals, umi_after_vals, threshold_val,
                          use_log10, out_file) {
    png(out_file, width = 1600, height = 1800, res = 150)
    par(mfrow = c(3, 2), mar = c(4, 4, 3, 1), oma = c(0, 0, 3, 0))
    
    scale_label <- ifelse(use_log10, " [Log10 Scale]", "")
    scale_fn    <- if (use_log10) function(x) log10(x[x > 0]) else identity
    xlab_umi    <- ifelse(use_log10, "log10(UMIs)", "UMIs (total_reads)")
    xlab_genes  <- ifelse(use_log10, "log10(Unique Genes)", "Unique Genes")
    
    # Subsample for rendering (distribution shape preserved)
    g_plot   <- scale_fn(sub_vec(genes_vals))
    u_before <- scale_fn(sub_vec(umi_vals))
    u_after  <- scale_fn(sub_vec(umi_after_vals))
    thr_log  <- if (use_log10 && threshold_val > 0) log10(threshold_val) else threshold_val
    med_log  <- if (use_log10 && umi_median > 0) log10(umi_median) else umi_median
    
    # Shared axis range for before/after panels (rows 2 and 3), so both are
    # plotted on identical scales and can be compared directly by eye.
    umi_range <- range(u_before, na.rm = TRUE)
    
    # -- Row 1: Unique Genes --
    hist(g_plot, breaks = ifelse(use_log10, 100, 1000), prob = TRUE,
         main = sprintf("Distribution of %s", xlab_genes),
         xlab = xlab_genes, col = "grey80", border = "grey60")
    lines(density(g_plot, na.rm = TRUE), col = "orange", lwd = 2)
    legend("topright", bty = "n", cex = 0.8,
           legend = c(
             sprintf("Median : %.0f", gene_stats$median),
             sprintf("Mean   : %.0f", gene_stats$mean),
             sprintf("Min    : %.0f", gene_stats$min),
             sprintf("Max    : %.0f", gene_stats$max)
           ))
    mtext(
      sprintf("%s  |  %s filter: spots before: %d  ->  after: %d  (%.1f%% removed)%s",
              sample_name, method, n_before, n_after, pct_removed, scale_label),
      outer = TRUE, cex = 0.95, font = 2, line = 1
    )
    
    vioplot::vioplot(g_plot, names = "", col = "#FFD580", border = "orange",
                     rectCol = "orange", colMed = "white",
                     main = xlab_genes, ylab = xlab_genes)
    
    # -- Row 2: UMIs before filter --
    hist(u_before, breaks = ifelse(use_log10, 100, 200), prob = TRUE,
         xlim = umi_range,
         col = "grey80", border = "grey60",
         main = sprintf("%s before %s filter  (n = %d)", xlab_umi, method, n_before),
         xlab = xlab_umi)
    lines(density(u_before, na.rm = TRUE), col = "steelblue", lwd = 2)
    abline(v = thr_log, col = "red", lwd = 2, lty = 2)
    abline(v = med_log, col = "darkgreen", lwd = 2, lty = 1)
    legend("topright", bty = "n", cex = 0.8,
           legend = c(
             sprintf("Median : %.0f", umi_stats$median),
             sprintf("Mean   : %.0f", umi_stats$mean),
             sprintf("Min    : %.0f", umi_stats$min),
             sprintf("Max    : %.0f", umi_stats$max),
             sprintf("Cutoff : %.0f (%s)", threshold_val, method)
           ),
           col = c("darkgreen", NA, NA, NA, "red"),
           lty = c(1, NA, NA, NA, 2),
           lwd = c(2, NA, NA, NA, 2))
    
    vioplot::vioplot(u_before, names = "", col = "grey80", border = "steelblue",
                     rectCol = "steelblue", colMed = "white",
                     main = sprintf("%s before %s filter  (n = %d)", xlab_umi, method, n_before),
                     ylab = xlab_umi, ylim = umi_range)
    abline(h = thr_log, col = "red", lwd = 2, lty = 2)
    
    # -- Row 3: UMIs after filter --
    if (n_after > 1) {
      umi_stats_after <- list(
        median = median(umi_after_vals, na.rm = TRUE),
        mean   = mean(umi_after_vals, na.rm = TRUE),
        min    = min(umi_after_vals, na.rm = TRUE),
        max    = max(umi_after_vals, na.rm = TRUE)
      )
      hist(u_after, breaks = ifelse(use_log10, 100, 200), prob = TRUE,
           xlim = umi_range,
           col = "lightblue", border = "steelblue",
           main = sprintf("%s after %s filter  (n = %d,  %.1f%% removed)",
                          xlab_umi, method, n_after, pct_removed),
           xlab = xlab_umi)
      lines(density(u_after, na.rm = TRUE), col = "steelblue", lwd = 2)
      abline(v = ifelse(use_log10, log10(umi_stats_after$median), umi_stats_after$median),
             col = "darkgreen", lwd = 2, lty = 1)
      legend("topright", bty = "n", cex = 0.8,
             legend = c(
               sprintf("Median : %.0f", umi_stats_after$median),
               sprintf("Mean   : %.0f", umi_stats_after$mean),
               sprintf("Min    : %.0f", umi_stats_after$min),
               sprintf("Max    : %.0f", umi_stats_after$max)
             ))
      
      vioplot::vioplot(u_after, names = "", col = "lightblue", border = "steelblue",
                       rectCol = "steelblue", colMed = "white",
                       main = sprintf("%s after %s filter  (n = %d,  %.1f%% removed)",
                                      xlab_umi, method, n_after, pct_removed),
                       ylab = xlab_umi, ylim = umi_range)
    } else {
      plot.new(); text(0.5, 0.5, "No spots remain after filter", cex = 1.2)
      plot.new(); text(0.5, 0.5, "No spots remain after filter", cex = 1.2)
    }
    
    dev.off()
  }
  
  out_linear <- file.path(figdir, sprintf("%s_diagnostics_%s.png", sample_name, method))
  draw_panels(umi, genes, umi_after, threshold, use_log10 = FALSE, out_linear)
  
  out_log <- file.path(figdir, sprintf("%s_diagnostics_%s_logscale.png", sample_name, method))
  draw_panels(umi, genes, umi_after, threshold, use_log10 = TRUE, out_log)
  
  message(sprintf("[%s/%s] Diagnostic plots saved: %s, %s",
                  method, sample_name, basename(out_linear), basename(out_log)))
  invisible(TRUE)
}

## ---- Barcode rank plot (for knee/inflection filtering) ---------------------
# Plots log10(rank) vs log10(UMI) with a visualization-only spline fit and
# horizontal threshold lines for knee and inflection points.
# The threshold values come from DropletUtils::barcodeRanks(); the spline
# is fitted here purely for visual context (not for threshold calculation).
# Display points subsampled to <=50k; spline fit subsampled to <=100k.
plot_barcode_rank <- function(log_rank, log_umi, knee_umi, inflection_umi,
                              outdir, method, sample_name,
                              n_before, n_after, pct_removed) {
  figdir <- file.path(outdir, "figures")
  if (!dir.exists(figdir)) dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
  options(bitmapType = "cairo")
  out_file <- file.path(figdir, sprintf("barcode_rank_%s_%s.png", sample_name, method))
  png(out_file, width = 1000, height = 700, res = 150)
  par(mar = c(5, 5, 4, 2))
  
  # Subsample display points (preserve curve shape)
  n_pts <- length(log_rank)
  if (n_pts > 50000) {
    set.seed(42)
    disp_idx <- sample.int(n_pts, 50000)
    rx <- log_rank[disp_idx]
    uy <- log_umi[disp_idx]
  } else {
    rx <- log_rank
    uy <- log_umi
  }
  
  plot(rx, uy, pch = 16, cex = 0.3, col = rgb(0.3, 0.5, 0.8, 0.3),
       xlab = "log10(Rank)", ylab = "log10(UMIs)",
       main = sprintf("%s - %s barcode rank plot", sample_name, method))
  
  # Fit spline for visualization only (threshold comes from barcodeRanks)
  if (n_pts > 100000) {
    set.seed(42)
    fit_idx <- sample.int(n_pts, 100000)
    sp <- stats::smooth.spline(log_rank[fit_idx], log_umi[fit_idx], df = 20)
  } else {
    sp <- stats::smooth.spline(log_rank, log_umi, df = 20)
  }
  grid_x <- seq(min(log_rank), max(log_rank), length.out = 1000)
  pred_y <- predict(sp, grid_x)$y
  lines(grid_x, pred_y, col = "red", lwd = 2)
  
  # Draw threshold lines
  legend_lines <- c("Fitted spline (visualization only)")
  legend_cols  <- c("red")
  legend_ltys  <- c(1)
  legend_lwds  <- c(2)
  
  if (!is.null(knee_umi) && !is.na(knee_umi) && knee_umi > 0) {
    abline(h = log10(knee_umi), col = "darkred", lwd = 2, lty = 2)
    legend_lines <- c(legend_lines, sprintf("Knee: %.1f UMIs", knee_umi))
    legend_cols  <- c(legend_cols, "darkred")
    legend_ltys  <- c(legend_ltys, 2)
    legend_lwds  <- c(legend_lwds, 2)
  }
  if (!is.null(inflection_umi) && !is.na(inflection_umi) && inflection_umi > 0) {
    abline(h = log10(inflection_umi), col = "purple", lwd = 1, lty = 3)
    legend_lines <- c(legend_lines, sprintf("Inflection: %.1f UMIs", inflection_umi))
    legend_cols  <- c(legend_cols, "purple")
    legend_ltys  <- c(legend_ltys, 3)
    legend_lwds  <- c(legend_lwds, 1)
  }
  legend_lines <- c(legend_lines,
                    sprintf("Spots: %d -> %d (%.1f%% removed)", n_before, n_after, pct_removed))
  legend_cols  <- c(legend_cols, NA)
  legend_ltys  <- c(legend_ltys, NA)
  legend_lwds  <- c(legend_lwds, NA)
  
  legend("topright", bty = "n", cex = 0.8,
         legend = legend_lines, col = legend_cols, lty = legend_ltys, lwd = legend_lwds)
  dev.off()
  message(sprintf("[%s/%s] Barcode rank plot saved: %s",
                  method, sample_name, basename(out_file)))
  invisible(TRUE)
}

## ---- CLI argument parser ----------------------------------------------------
parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  parsed <- list()
  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (i + 1 <= length(args) && !grepl("^--", args[i + 1])) {
      parsed[[key]] <- args[i + 1]
      i <- i + 2
    } else {
      parsed[[key]] <- TRUE
      i <- i + 1
    }
  }
  parsed
}