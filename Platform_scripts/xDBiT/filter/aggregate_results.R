#!/usr/bin/env Rscript
###############################################################################
# aggregate_results.R

#VERSION CHANGED BY HVD TO MAKE RESULTS MORE COMPREHENSIVE

# Post-array aggregation: combine per-sample metrics into cross-platform
# summary tables and plots, organized by platform and paginated to stay
# readable at large sample counts (e.g. 162 samples).
#
# Run AFTER all array tasks have completed (e.g. via SLURM --dependency=afterok).
#
# Usage:
#   Rscript aggregate_results.R --metrics <metrics_MAD.tsv or metrics_GMM.tsv> \
#       --outdir <dir> --method <MAD|GMM> [--samples_per_page 24]
#
# Platform is inferred per sample from the sample name via extract_platform()
# in common_utils.R (matches against KNOWN_PLATFORMS, falling back to the 2nd
# underscore-delimited field). Update KNOWN_PLATFORMS there if a new platform
# is added to the review.
#
# The --outdir should be the same output directory used by the array tasks.
# This script reads:
#   <outdir>/metrics_<method>.tsv           — one row per sample (from array)
#   <outdir>/filtered_<sample>_<method>.csv — filtered spot lists (for violin)
#   <outdir>/../config/samples.tsv          — sample config (for input paths)
#
# Output:
#   <outdir>/summary_<method>.csv                        -- combined summary table (all samples + platform column)
#   <outdir>/figures/summary_platform_<method>.png/.svg  -- one boxplot per platform (bird's-eye view, always a single figure)
#   <outdir>/figures/barplot_crossplatform_<method>_page<N>.png/.svg -- paginated, faceted by platform
#   <outdir>/figures/violin_crossplatform_<method>_page<N>.png/.svg  -- paginated, faceted by sample (grouped/ordered by platform)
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
ensure_packages(c("data.table", "ggplot2", "scales"))

## ---- Parse CLI arguments ----------------------------------------------------
opts <- parse_args()
if (is.null(opts$metrics) || is.null(opts$outdir) || is.null(opts$method)) {
  stop("Usage: Rscript aggregate_results.R --metrics <path> --outdir <dir> --method <MAD|GMM> ",
       "[--samples_per_page 24]")
}
metrics_path     <- opts$metrics
outdir           <- opts$outdir
method           <- opts$method
samples_per_page <- if (is.null(opts$samples_per_page)) 24L else as.integer(opts$samples_per_page)

figdir <- file.path(outdir, "figures")
if (!dir.exists(figdir)) dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

cond_cols <- c("Before" = "#0279EE", "After" = "#75A025")

## ---- Load metrics + infer platform -------------------------------------------
message(sprintf("=== Aggregating results: method=%s ===", method))
metrics <- data.table::fread(metrics_path)
metrics[, platform := vapply(as.character(sample), extract_platform, character(1))]

# Order samples by platform, then alphabetically within platform
data.table::setorder(metrics, platform, sample)
sample_order   <- as.character(metrics$sample)
platform_order <- unique(metrics$platform)
metrics[, sample   := factor(sample, levels = sample_order)]
metrics[, platform := factor(platform, levels = platform_order)]

# Save combined summary table (includes platform column for downstream use)
summary_path <- file.path(outdir, sprintf("summary_%s.csv", method))
data.table::fwrite(metrics, summary_path)
message(sprintf("  Summary table: %s (%d samples, %d platforms)",
                summary_path, nrow(metrics), length(platform_order)))

## ---- Platform-level overview (single figure, regardless of sample count) ----
# Boxplot of pct_removed per platform, with individual samples jittered on top
# -- a readable bird's-eye comparison across all platforms in one image.
p_platform <- ggplot2::ggplot(metrics, ggplot2::aes(x = platform, y = pct_removed)) +
  ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey90", color = "grey30") +
  ggplot2::geom_jitter(width = 0.15, size = 1.2, alpha = 0.5, color = "#0279EE") +
  ggplot2::labs(
    title = sprintf("%% spots removed by %s filtering, per platform", method),
    subtitle = sprintf("%d samples across %d platforms", nrow(metrics), length(platform_order)),
    x = NULL, y = "% removed"
  ) +
  ggplot2::theme_minimal(base_family = "Liberation Sans") +
  ggplot2::theme(
    plot.title    = ggplot2::element_text(face = "bold", size = 13),
    plot.subtitle = ggplot2::element_text(size = 10, color = "grey30"),
    axis.text.x   = ggplot2::element_text(angle = 30, hjust = 1)
  )

platform_base <- file.path(figdir, sprintf("summary_platform_%s", method))
ggplot2::ggsave(paste0(platform_base, ".png"), p_platform, width = 9, height = 5, dpi = 300)
ggplot2::ggsave(paste0(platform_base, ".svg"), p_platform, width = 9, height = 5)
message(sprintf("  Platform overview: %s.png/.svg", platform_base))

## ---- Pagination setup (samples grouped by platform, in order) ----------------
n_samples <- length(sample_order)
n_pages   <- ceiling(n_samples / samples_per_page)
message(sprintf("  Paginating %d samples into %d page(s) of <=%d samples each",
                n_samples, n_pages, samples_per_page))

## ---- Per-page cross-platform barplot -----------------------------------------
for (pg in seq_len(n_pages)) {
  idx <- ((pg - 1) * samples_per_page + 1):min(pg * samples_per_page, n_samples)
  page_samples <- sample_order[idx]
  m_page <- data.table::copy(metrics[sample %in% page_samples])
  m_page[, sample := factor(sample, levels = page_samples)]
  
  bar_df <- data.frame(
    sample    = factor(rep(m_page$sample, each = 2), levels = page_samples),
    platform  = rep(m_page$platform, each = 2),
    Condition = factor(rep(c("Before", "After"), nrow(m_page)),
                       levels = c("Before", "After")),
    N = c(rbind(m_page$n_before, m_page$n_after))
  )
  
  page_platforms <- unique(as.character(m_page$platform))
  p_bar <- ggplot2::ggplot(bar_df, ggplot2::aes(x = sample, y = N, fill = Condition)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                      width = 0.7, color = "black", linewidth = 0.2) +
    ggplot2::scale_y_log10(labels = scales::comma,
                           expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::scale_fill_manual(values = cond_cols) +
    ggplot2::facet_wrap(~platform, scales = "free_x", nrow = 1) +
    ggplot2::labs(
      title = sprintf("Spot/bin counts before and after %s filtering (page %d/%d)",
                      method, pg, n_pages),
      subtitle = sprintf("Platforms: %s", paste(page_platforms, collapse = ", ")),
      x = "Sample", y = "Number of spots / bins (log10)", fill = NULL
    ) +
    ggplot2::theme_minimal(base_family = "Liberation Sans") +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", size = 13),
      plot.subtitle = ggplot2::element_text(size = 9, color = "grey30"),
      legend.position = "top",
      axis.text.x   = ggplot2::element_text(angle = 30, hjust = 1, size = 7),
      strip.text    = ggplot2::element_text(face = "bold")
    )
  
  bar_base  <- file.path(figdir, sprintf("barplot_crossplatform_%s_page%02d", method, pg))
  bar_width <- max(8, length(page_samples) * 0.4)
  ggplot2::ggsave(paste0(bar_base, ".png"), p_bar, width = bar_width, height = 5, dpi = 300, limitsize = FALSE)
  ggplot2::ggsave(paste0(bar_base, ".svg"), p_bar, width = bar_width, height = 5, limitsize = FALSE)
  message(sprintf("  Barplot page %d/%d: %s.png/.svg", pg, n_pages, bar_base))
}

## ---- Cross-platform violin plot(s) -------------------------------------------
# Reconstruct UMI distributions from original input + filtered output.
# We need the original input paths; try to read from config/samples.tsv.
config_path <- file.path(dirname(outdir), "config", "samples.tsv")
if (!file.exists(config_path)) {
  # Fallback: look two levels up (in case outdir is nested deeper)
  config_path <- file.path(dirname(dirname(outdir)), "config", "samples.tsv")
}

vio_rows <- list()
if (file.exists(config_path)) {
  config <- data.table::fread(config_path)
  message(sprintf("  Loaded config: %s (%d samples)", config_path, nrow(config)))
  for (i in seq_len(nrow(config))) {
    sname <- config$sample_name[i]
    ipath <- config$input_path[i]
    # Match to metrics sample name (may differ in casing/spacing)
    matched <- grep(sname, metrics$sample, value = TRUE, ignore.case = TRUE)
    if (length(matched) == 0) next
    mname <- matched[1]
    
    # Read original data
    if (!file.exists(ipath)) {
      message(sprintf("  Skipping violin for %s: input not found (%s)", mname, ipath))
      next
    }
    dt <- load_data(ipath)
    umi_before <- dt$umi
    
    # Read filtered data
    filtered_path <- file.path(outdir, sprintf("filtered_%s_%s.csv", mname, method))
    if (file.exists(filtered_path)) {
      dt_filt <- data.table::fread(filtered_path)
      umi_after <- dt_filt$umi
    } else {
      message(sprintf("  Filtered file not found for %s, using all spots as 'after'", mname))
      umi_after <- umi_before
    }
    
    # Subsample for rendering
    sub_umi <- function(vals, cap = 100000) {
      if (length(vals) > cap) { set.seed(42); sample(vals, cap) } else vals
    }
    vio_rows[[length(vio_rows) + 1]] <- data.frame(
      sample = mname,
      platform = extract_platform(mname),
      Condition = factor(rep(c("Before", "After"),
                             c(length(umi_before), length(umi_after))),
                         levels = c("Before", "After")),
      UMI = c(sub_umi(umi_before), sub_umi(umi_after))
    )
  }
} else {
  message("  Config file not found; violin plots will be skipped (no distribution data).")
}

if (length(vio_rows) > 0) {
  vio_df <- do.call(rbind, vio_rows)
  vio_df$sample   <- factor(vio_df$sample, levels = sample_order)
  vio_df$platform <- factor(vio_df$platform, levels = platform_order)
  
  for (pg in seq_len(n_pages)) {
    idx <- ((pg - 1) * samples_per_page + 1):min(pg * samples_per_page, n_samples)
    page_samples <- sample_order[idx]
    vio_page <- vio_df[vio_df$sample %in% page_samples, ]
    if (nrow(vio_page) == 0) next
    vio_page$sample <- factor(vio_page$sample, levels = page_samples)
    page_platforms  <- unique(as.character(vio_page$platform))
    
    n_facet    <- length(unique(vio_page$sample))
    facet_nrow <- if (n_facet > 12) 2 else 1
    
    p_vio <- ggplot2::ggplot(vio_page, ggplot2::aes(x = Condition, y = UMI, fill = Condition)) +
      ggplot2::geom_violin(scale = "width", trim = TRUE, linewidth = 0.2, alpha = 0.85) +
      ggplot2::scale_y_log10(labels = scales::comma,
                             expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::scale_fill_manual(values = cond_cols) +
      ggplot2::facet_wrap(~sample, scales = "free_y", nrow = facet_nrow) +
      ggplot2::labs(
        title = sprintf("UMI distribution before and after %s filtering (page %d/%d)",
                        method, pg, n_pages),
        subtitle = sprintf("Platforms: %s | Violins subsampled to <=100k points; y-axis log10",
                           paste(page_platforms, collapse = ", ")),
        x = NULL, y = "UMIs per spot / bin (log10)", fill = NULL
      ) +
      ggplot2::theme_minimal(base_family = "Liberation Sans") +
      ggplot2::theme(
        plot.title    = ggplot2::element_text(face = "bold", size = 13),
        plot.subtitle = ggplot2::element_text(size = 9, color = "grey30"),
        legend.position = "top",
        axis.text.x   = ggplot2::element_text(angle = 30, hjust = 1, size = 8),
        strip.text    = ggplot2::element_text(size = 8)
      )
    
    vio_base  <- file.path(figdir, sprintf("violin_crossplatform_%s_page%02d", method, pg))
    vio_width <- max(11, ceiling(n_facet / facet_nrow) * 1.1)
    ggplot2::ggsave(paste0(vio_base, ".png"), p_vio, width = vio_width, height = 5 * facet_nrow, dpi = 300, limitsize = FALSE)
    ggplot2::ggsave(paste0(vio_base, ".svg"), p_vio, width = vio_width, height = 5 * facet_nrow, limitsize = FALSE)
    message(sprintf("  Violin page %d/%d: %s.png/.svg", pg, n_pages, vio_base))
  }
} else {
  message("  No violin data available; skipping cross-platform violin plots.")
}

message("=== Aggregation done ===")