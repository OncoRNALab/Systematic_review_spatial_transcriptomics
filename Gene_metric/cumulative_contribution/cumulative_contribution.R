#!/usr/bin/env Rscript
# =============================================================================
# Cumulative contribution of individual genes to total UMI recovery
# (recreation of Supplementary Figure S15 of the UTBenchmark-SpC publication).
#
# For every Tissue_type: one row of four panels
#   A  all detected genes of each sample
#   B  genes common to all samples of that tissue type
#   C  non-common genes (complement of common genes; optionally filtered via --noncommon_fraction)
#   D  platform-unique genes (present in the replicate intersection of 1 platform only)
# Genes are ranked by decreasing UMI contribution (log10 x-axis); y = cumulative percentage of the
# sample's TOTAL UMI count (so curves in B and C stop below 100 %).
#
# High-Clarity Visualization Mode:
#   - Solid bold curves: platform median cumulative contribution.
#   - Inset bars: platform median number of detected genes with IQR (Q1-Q3) error bars.
#
# Usage (normally called from submit_cumulative_contribution.sh):
#   Rscript cumulative_contribution.R --tissue_type "Brain" [options]
#
# Options:
#   --base_dir         working folder                       [.]
#   --data_dir         folder with <ID>_underTissue.csv or <ID>_gene_summary.csv [Stats_underTissue_all]
#   --annotation       annotation file; default = annotation_gene_metric.(csv|tsv|txt|xlsx) in base_dir
#   --out_dir          output folder                        [Plots_cumulative_contribution]
#   --tissue_type      one value, comma-separated values, or "all"
#   --species          keep only this Species value
#   --platforms        comma-separated subset of platforms, also sets the order
#   --min_umis           gene detected if total UMIs >= this value   [1]  (publication: at least 1 UMI)
#   --min_spots          ... and detected in >= this many spots      [1]
#   --noncommon_fraction maximum fraction (exclusive) of platforms in which a non-common gene
#                        may occur to be included in Panel C (< fraction of platforms) [1] (1 = all non-common genes)
#   --subdivide_spots    split platforms by spot size ("auto", "all", "none")    [auto]
#   --fig_width          figure width in inches               [11]
#   --fig_height         figure height in inches (2x2 tissue) [8.5]
#   --gene_col / --umi_col / --spots_col   column names in the sample tables [gene / times_detected / n_spots]
#
# Outputs per tissue: cumulative_contribution_<tissue>.png/.pdf,
#                     platform_gene_set_summary_<tissue>.csv,
#                     gene_set_summary_<tissue>.csv,
#                     common_genes_<tissue>.csv,
#                     noncommon_genes_<tissue>.csv,
#                     platform_unique_genes_<tissue>.csv.
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(tibble); library(ggplot2)
})

# ---- arguments --------------------------------------------------------------
parse_args <- function(a) {
  o <- list(); i <- 1
  while (i <= length(a)) {
    if (!startsWith(a[i], "--")) stop("Unexpected argument: ", a[i])
    if (i == length(a)) stop("Missing value for ", a[i])
    o[[sub("^--", "", a[i])]] <- a[i + 1]; i <- i + 2
  }
  o
}
defaults <- list(base_dir = ".", data_dir = "Stats_underTissue_all", annotation = NULL,
                 out_dir = "Plots_cumulative_contribution", tissue_type = NULL, species = NULL, platforms = NULL,
                 min_umis = "1", min_spots = "1", noncommon_fraction = "1",
                 subdivide_spots = "auto",
                 fig_width = "11", fig_height = "8.5",
                 gene_col = "gene", umi_col = "times_detected", spots_col = "n_spots")
opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
if (is.null(opt$tissue_type)) stop("--tissue_type is required (a value, a comma-separated list, or 'all')")
if (!is.null(opt$common_fraction) && as.numeric(opt$common_fraction) != 1) {
  message("Note: --common_fraction is ignored; common genes are always defined as genes shared by all samples.")
}
min_umis <- as.numeric(opt$min_umis); min_spots <- as.numeric(opt$min_spots)
noncommon_fraction <- as.numeric(opt$noncommon_fraction)
fig_w <- as.numeric(opt$fig_width); fig_h <- as.numeric(opt$fig_height)
stopifnot(!is.na(noncommon_fraction), noncommon_fraction > 0, noncommon_fraction <= 1)
setwd(opt$base_dir)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
split_arg <- function(x) if (is.null(x)) NULL else str_trim(str_split(x, ",")[[1]])
nbsp_comma <- scales::label_number(big.mark = "\u00a0", accuracy = 1)

# ---- Ensembl ID conversion (cache-only; no live BioMart queries) ------------
ens_cache  <- new.env(parent = emptyenv())
cache_file <- "ensembl_gene_cache_biomart.rds"
cache_meta <- new.env(parent = emptyenv())
cache_meta$loaded <- FALSE

load_ensembl_cache <- function() {
  if (cache_meta$loaded) return(invisible())
  cache_meta$loaded <- TRUE
  if (!file.exists(cache_file)) {
    message("  WARNING: Cache file '", cache_file, "' not found in ", getwd(),
            "; retaining Ensembl IDs as uppercase.")
    return(invisible())
  }
  tryCatch({
    saved <- readRDS(cache_file)
    vals <- vapply(saved, function(v) {
      if (length(v) > 0) as.character(v[1]) else NA_character_
    }, character(1), USE.NAMES = FALSE)
    keys <- names(saved)
    keep <- !is.na(keys) & nzchar(keys) & !is.na(vals) & nzchar(vals) &
            !grepl("^ENS(MUS)?G\\d+", vals, ignore.case = TRUE)
    if (any(keep)) {
      list2env(as.list(setNames(vals[keep], keys[keep])), envir = ens_cache)
    }
  }, error = function(e) {
    message("  WARNING: Failed to read cache file '", cache_file, "': ", e$message,
            "; retaining Ensembl IDs as uppercase.")
  })
}

convert_ensembl_ids <- function(ens_ids, label = "") {
  load_ensembl_cache()

  clean_ids <- sub("\\..*$", "", str_trim(ens_ids))
  needed <- unique(clean_ids[!is.na(clean_ids) & clean_ids != ""])
  is_resolved <- function(id) {
    exists(id, envir = ens_cache, inherits = FALSE) &&
      !grepl("^ENS(MUS)?G\\d+", ens_cache[[id]], ignore.case = TRUE)
  }
  resolved   <- vapply(needed, is_resolved, logical(1))
  n_resolved <- sum(resolved)
  n_unmapped <- length(needed) - n_resolved
  pct_unmap  <- if (length(needed) > 0) (n_unmapped / length(needed)) * 100 else 0
  lbl_prefix <- if (nzchar(label)) paste0(label, ": ") else ""
  message(sprintf("    [Cache] %s%d / %d Ensembl IDs resolved from cache (%d unmapped, %.1f%% unmapped)",
                  lbl_prefix, n_resolved, length(needed), n_unmapped, pct_unmap))

  vapply(clean_ids, function(id) {
    if (is_resolved(id)) ens_cache[[id]] else toupper(id)
  }, character(1), USE.NAMES = FALSE)
}

# ---- annotation -------------------------------------------------------------
find_annotation <- function() {
  if (!is.null(opt$annotation)) return(opt$annotation)
  f <- list.files(".", pattern = "^annotation_gene_metric(\\..+)?$", full.names = TRUE)
  if (length(f) == 0) stop("annotation_gene_metric not found in ", getwd())
  f[1]
}
read_annotation <- function(f) {
  if (str_detect(f, "\\.xlsx?$")) {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl or save the annotation as csv/tsv")
    readxl::read_excel(f)
  } else {
    read_delim(f, delim = NULL, show_col_types = FALSE, locale = locale(encoding = "UTF-8"))
  }
}
norm_names <- function(x) {
  x <- gsub("\u00b5|\u03bc", "u", x)
  x <- gsub("\u00b2", "2", x)
  str_replace_all(tolower(str_trim(x)), "[^a-z0-9]+", "_")
}
ann_raw <- read_annotation(find_annotation())
nn <- norm_names(names(ann_raw))
pick <- function(pattern, required = TRUE) {
  m <- which(str_detect(nn, pattern))
  if (length(m) == 0 && !required) return(NULL)
  if (length(m) != 1) {
    if (!required) return(NULL)
    stop("Cannot identify annotation column for pattern ", pattern, "; found: ",
         paste(names(ann_raw), collapse = ", "))
  }
  names(ann_raw)[m]
}
col_spot_um <- pick("^spot_sizes?_(um|m)$", required = FALSE)

ann <- tibble(
  sample_id   = as.character(ann_raw[[pick("^sample_id$")]]),
  platform    = as.character(ann_raw[[pick("^platform$")]]),
  species     = as.character(ann_raw[[pick("^species$")]]),
  tissue_type = as.character(ann_raw[[pick("^tissue_type$")]])
)
if (!is.null(col_spot_um)) {
  ann <- add_column(ann, spot_um = parse_number(as.character(ann_raw[[col_spot_um]])))
} else {
  ann <- add_column(ann, spot_um = NA_real_)
}
ann <- ann %>% mutate(platform_orig = platform)

# Subdivide platforms for different spot resolutions per platform
if (opt$subdivide_spots != "none" && any(!is.na(ann$spot_um))) {
  if (opt$subdivide_spots == "auto") {
    multi_res <- ann %>%
      filter(!is.na(spot_um)) %>%
      group_by(platform_orig) %>%
      summarise(n_res = n_distinct(spot_um), .groups = "drop") %>%
      filter(n_res > 1) %>%
      pull(platform_orig)
    ann <- ann %>%
      mutate(platform = if_else(platform_orig %in% multi_res & !is.na(spot_um),
                                paste0(platform_orig, " (", spot_um, " \u00b5m)"),
                                platform_orig))
  } else if (opt$subdivide_spots == "all") {
    ann <- ann %>%
      mutate(platform = if_else(!is.na(spot_um),
                                paste0(platform_orig, " (", spot_um, " \u00b5m)"),
                                platform_orig))
  }
}

# ---- sample tables on disk --------------------------------------------------
# Match either *_gene_summary.csv or *_underTissue.csv
pattern_files <- "(gene_summary|underTissue)\\.csv$"
files <- list.files(opt$data_dir, pattern = pattern_files, full.names = TRUE)
file_tbl <- tibble(
  file = files,
  sample_id = str_remove(basename(files), "_?(gene_summary|underTissue)\\.csv$")
) %>% distinct(sample_id, .keep_all = TRUE)

miss_file <- setdiff(ann$sample_id, file_tbl$sample_id)
miss_ann  <- setdiff(file_tbl$sample_id, ann$sample_id)
if (length(miss_file)) message("In annotation but no table found: ", paste(miss_file, collapse = ", "))
if (length(miss_ann))  message("Table found but not in annotation (ignored): ", paste(miss_ann, collapse = ", "))
ann <- inner_join(ann, file_tbl, by = "sample_id")

# Match tissues (case-insensitively)
if (tolower(opt$tissue_type) == "all") {
  tissues <- sort(unique(ann$tissue_type))
} else {
  req_t <- split_arg(opt$tissue_type)
  matched_t <- purrr::map_chr(req_t, function(rt) {
    m <- unique(ann$tissue_type)[tolower(unique(ann$tissue_type)) == tolower(rt)]
    if (length(m) > 0) m[1] else rt
  })
  tissues <- matched_t
}

normalize_species_key <- function(sp) {
  if (is.null(sp) || length(sp) == 0) return(NA_character_)
  s <- tolower(str_trim(as.character(sp[1])))
  if (is.na(s) || !nzchar(s)) return(NA_character_)
  if (s %in% c("mouse", "mus musculus", "mm", "mmu") || grepl("mouse|mus", s)) return("mouse")
  if (s %in% c("human", "homo sapiens", "hs", "hsa") || grepl("human|homo", s)) return("human")
  NA_character_
}

format_gene_symbols <- function(genes, sp_key) {
  s <- str_trim(as.character(genes))
  out <- rep(NA_character_, length(s))
  valid <- !is.na(s) & nzchar(s)
  if (!any(valid)) return(out)
  sv <- s[valid]
  if (identical(sp_key, "mouse")) {
    is_ens_id <- grepl("^ENS(MUS)?G\\d+", sv, ignore.case = TRUE)
    res <- paste0(toupper(substr(sv, 1L, 1L)), tolower(substring(sv, 2L)))
    res[is_ens_id] <- toupper(sv[is_ens_id])
    out[valid] <- res
  } else {
    out[valid] <- toupper(sv)
  }
  out
}

read_counts <- function(f, sp = NULL) {
  d <- read_csv(f, show_col_types = FALSE)

  # Identify gene column
  gene_col <- if (opt$gene_col %in% names(d)) opt$gene_col else names(d)[1]

  # Identify UMI column
  umi_col <- if (opt$umi_col %in% names(d)) {
    opt$umi_col
  } else {
    cand <- names(d)[tolower(names(d)) %in% c("times_detected", "umis", "total_umis", "count", "counts", "umi")]
    if (length(cand) > 0) cand[1] else names(d)[2]
  }

  # Identify spots column
  spots_col <- if (opt$spots_col %in% names(d)) {
    opt$spots_col
  } else {
    cand <- names(d)[tolower(names(d)) %in% c("n_spots", "spots", "spot_count", "nspots")]
    if (length(cand) > 0) cand[1] else NULL
  }

  raw_genes <- as.character(d[[gene_col]])
  sample_sp_key <- normalize_species_key(sp)
  if (is.na(sample_sp_key)) sample_sp_key <- normalize_species_key(opt$species)

  clean_genes <- sub("\\..*$", "", str_trim(raw_genes))
  if (is.na(sample_sp_key) && any(grepl("^ENS(MUS)?G\\d+", clean_genes, ignore.case = TRUE))) {
    if (mean(grepl("^ENSMUSG\\d+", clean_genes, ignore.case = TRUE), na.rm = TRUE) > 0.5) {
      sample_sp_key <- "mouse"
    } else if (mean(grepl("^ENSG\\d+", clean_genes, ignore.case = TRUE), na.rm = TRUE) > 0.5) {
      sample_sp_key <- "human"
    }
  }
  is_ensembl <- mean(grepl("^ENS(MUS)?G\\d+", clean_genes, ignore.case = TRUE), na.rm = TRUE) > 0.3

  if (is_ensembl) {
    sym_cols <- c("gene_name", "gene_symbol", "symbol", "mgi_symbol", "external_gene_name")
    found_sym_col <- names(d)[tolower(names(d)) %in% sym_cols]
    if (length(found_sym_col) > 0) {
      cand <- as.character(d[[found_sym_col[1]]])
      if (mean(!grepl("^ENS(MUS)?G\\d+", cand, ignore.case = TRUE), na.rm = TRUE) > 0.5) {
        raw_genes <- cand
        is_ensembl <- FALSE
      }
    }
  }

  if (is_ensembl) {
    message("  Converting Ensembl IDs to gene symbols in ", basename(f))
    genes <- format_gene_symbols(convert_ensembl_ids(clean_genes, label = basename(f)), sample_sp_key)
  } else {
    genes <- format_gene_symbols(raw_genes, sample_sp_key)
  }

  umis_val <- as.numeric(d[[umi_col]])
  spots_val <- if (!is.null(spots_col) && spots_col %in% names(d)) as.numeric(d[[spots_col]]) else rep(min_spots, nrow(d))

  tibble(gene = genes, umis = umis_val, spots = spots_val) %>%
    filter(!is.na(gene), gene != "", !is.na(umis), umis > 0) %>%
    group_by(gene) %>%
    summarise(umis = sum(umis), spots = max(spots, na.rm = TRUE), .groups = "drop")
}

# ---- per tissue computation -------------------------------------------------
process_tissue <- function(tt) {
  message("== Tissue type: ", tt)
  sel <- ann %>% filter(tolower(tissue_type) == tolower(tt))
  if (!is.null(opt$species)) sel <- sel %>% filter(species == opt$species)
  if (!is.null(opt$platforms)) sel <- sel %>% filter(platform %in% split_arg(opt$platforms))
  if (nrow(sel) < 1) { message("No samples, skipped"); return(NULL) }
  if (n_distinct(sel$species) > 1)
    warning("Several species in the selection (", paste(unique(sel$species), collapse = ", "), "); use --species")
  P <- if (!is.null(opt$platforms)) intersect(split_arg(opt$platforms), unique(sel$platform)) else sort(unique(sel$platform))
  sel <- sel %>% mutate(platform = factor(platform, levels = P)) %>% arrange(platform, sample_id) %>%
    group_by(platform) %>% mutate(n_rep = n(), rep_k = row_number()) %>% ungroup() %>%
    mutate(platform = as.character(platform), set_label = ifelse(n_rep > 1, paste0(platform, " (", rep_k, ")"), platform))

  raw <- map2(sel$file, sel$species, read_counts); names(raw) <- sel$set_label
  total <- map_dbl(raw, ~ sum(.x$umis))
  det <- map(raw, ~ filter(.x, umis >= min_umis, spots >= min_spots))
  n_s <- length(det)
  n_p <- length(P)
  cnt <- table(unlist(map(det, "gene")))
  common_genes <- names(cnt)[cnt == n_s]

  # Count how many distinct platforms detect each gene
  plat_genes <- map2_dfr(det, sel$platform, ~ tibble(gene = .x$gene, platform = rep(.y, nrow(.x)))) %>%
    distinct(gene, platform)
  plat_cnt <- table(plat_genes$gene)

  noncommon_genes <- if (noncommon_fraction < 1) {
    names(plat_cnt)[!(names(plat_cnt) %in% common_genes) & plat_cnt < noncommon_fraction * n_p - 1e-9]
  } else {
    names(cnt)[cnt < n_s]
  }

  # Platform-unique genes: intersection across all replicates per platform, then genes present in 1 platform only
  plat_rep_intersections <- map(P, function(p) {
    idx <- which(sel$platform == p)
    sort(unique(Reduce(intersect, map(det[idx], "gene"))))
  })
  names(plat_rep_intersections) <- P

  plat_inter_tbl <- imap_dfr(plat_rep_intersections, ~ tibble(gene = .x, platform = rep(.y, length(.x))))
  plat_inter_cnt <- table(plat_inter_tbl$gene)
  plat_unique_genes <- if (n_p >= 2) names(plat_inter_cnt)[plat_inter_cnt == 1] else character(0)
  plat_unique_by_plat <- map(plat_rep_intersections, ~ intersect(.x, plat_unique_genes))

  message("Samples: ", n_s, " across ", n_p, " platforms | genes per sample: ", paste(lengths(map(det, "gene")), collapse = ", "),
          " | common genes (all ", n_s, " samples): ", length(common_genes),
          " | non-common genes (< ", sprintf("%.2f", noncommon_fraction), " platforms): ", length(noncommon_genes),
          " | platform-unique genes (1 platform, replicate intersection): ", length(plat_unique_genes))

  # 1. Compute full ranked curves for every sample
  one <- map(seq_len(n_s), function(i) {
    d <- det[[i]]; tot <- total[[i]]
    p_i <- sel$platform[i]
    sets <- list(
      all = d,
      common = filter(d, gene %in% common_genes),
      noncommon = filter(d, gene %in% noncommon_genes),
      platform_unique = filter(d, gene %in% plat_unique_by_plat[[p_i]])
    )
    
    full_sets <- imap(sets, function(s, nm) {
      if (nrow(s) == 0) return(tibble(rank = numeric(0), cum = numeric(0)))
      arrange(s, desc(umis)) %>% mutate(rank = row_number(), cum = cumsum(umis) / tot * 100)
    })

    # Sample-level curve for dashed replicate tracing (300 points)
    cur <- imap_dfr(full_sets, function(s, nm) {
      if (nrow(s) == 0) return(NULL)
      idx <- unique(c(1, round(10^seq(0, log10(nrow(s)), length.out = 300)), nrow(s)))
      s[idx, c("rank", "cum")] %>% mutate(panel = nm)
    }) %>% mutate(set_label = names(det)[i])

    summ <- tibble(
      tissue_type = tt, sample_id = sel$sample_id[i], set_label = names(det)[i], platform = sel$platform[i],
      total_umis = tot, n_genes_all = nrow(d), n_genes_common = nrow(sets$common),
      n_genes_noncommon = nrow(sets$noncommon),
      n_genes_platform_unique = nrow(sets$platform_unique),
      pct_umis_common = if (tot > 0) sum(sets$common$umis) / tot * 100 else 0,
      pct_umis_noncommon = if (tot > 0) sum(sets$noncommon$umis) / tot * 100 else 0,
      pct_umis_platform_unique = if (tot > 0) sum(sets$platform_unique$umis) / tot * 100 else 0
    )
    list(cur = cur, summ = summ, full_sets = full_sets)
  })

  curves_samples <- map_dfr(one, "cur") %>% mutate(tissue_type = tt) %>%
    left_join(dplyr::select(sel, set_label, platform, n_rep, rep_k), by = "set_label")
  summ <- map_dfr(one, "summ")

  # 2. Compute Platform Median Curves across a common rank grid
  all_panels <- c("all", "common", "noncommon", "platform_unique")
  plat_curves_list <- list()

  for (nm in all_panels) {
    for (p in P) {
      p_indices <- which(sel$platform == p)
      p_sample_sets <- map(p_indices, ~ one[[.x]]$full_sets[[nm]])
      max_r_p <- max(c(0, map_int(p_sample_sets, nrow)))
      if (max_r_p == 0) next

      grid_r <- unique(c(1, round(10^seq(0, log10(max_r_p), length.out = 300)), max_r_p))

      cum_matrix <- map(p_sample_sets, function(fs) {
        if (nrow(fs) == 0) return(rep(0, length(grid_r)))
        approx(x = c(0, fs$rank), y = c(0, fs$cum), xout = grid_r, method = "linear", rule = 2)$y
      })
      mat <- do.call(rbind, cum_matrix)
      cum_med <- apply(mat, 2, median, na.rm = TRUE)

      plat_curves_list[[length(plat_curves_list) + 1]] <- tibble(
        tissue_type = tt,
        platform = p,
        panel = nm,
        rank = grid_r,
        cum = cum_med
      )
    }
  }
  curves_platform <- bind_rows(plat_curves_list)

  # 3. Platform-level aggregated statistics for inset bars (Median + IQR)
  bars_plat <- summ %>%
    pivot_longer(c(n_genes_all, n_genes_common, n_genes_noncommon, n_genes_platform_unique), names_to = "panel", values_to = "n") %>%
    mutate(panel = recode(panel,
                          n_genes_all = "all",
                          n_genes_common = "common",
                          n_genes_noncommon = "noncommon",
                          n_genes_platform_unique = "platform_unique")) %>%
    group_by(tissue_type, panel, platform) %>%
    summarise(
      n_rep   = n(),
      n_med   = median(n, na.rm = TRUE),
      n_q25   = quantile(n, 0.25, na.rm = TRUE),
      n_q75   = quantile(n, 0.75, na.rm = TRUE),
      n_iqr   = n_q75 - n_q25,
      n_min   = min(n, na.rm = TRUE),
      n_max   = max(n, na.rm = TRUE),
      .groups = "drop"
    )

  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")
  write_csv(summ, file.path(opt$out_dir, paste0("gene_set_summary_", safe, ".csv")))
  write_csv(bars_plat, file.path(opt$out_dir, paste0("platform_gene_set_summary_", safe, ".csv")))
  write_csv(tibble(gene = sort(common_genes)), file.path(opt$out_dir, paste0("common_genes_", safe, ".csv")))
  write_csv(tibble(gene = sort(noncommon_genes)), file.path(opt$out_dir, paste0("noncommon_genes_", safe, ".csv")))
  plat_unique_tbl <- imap_dfr(plat_unique_by_plat, ~ tibble(platform = rep(.y, length(.x)), gene = .x)) %>%
    arrange(platform, gene)
  write_csv(plat_unique_tbl, file.path(opt$out_dir, paste0("platform_unique_genes_", safe, ".csv")))

  list(curves_samples = curves_samples, curves_platform = curves_platform, bars = bars_plat, platforms = P)
}

res <- compact(map(tissues, process_tissue))
if (length(res) == 0) stop("Nothing to plot")
curves_samples_all  <- map_dfr(res, "curves_samples")
curves_platform_all <- map_dfr(res, "curves_platform")
bars_all            <- map_dfr(res, "bars")

plat_levels <- unique(unlist(map(res, "platforms")))
if (!is.null(opt$platforms)) plat_levels <- intersect(split_arg(opt$platforms), plat_levels)

# Maximally discernable, high-contrast palette (optimized for white backgrounds & color-blind accessibility)
# Eliminates washed-out yellows and adjacent similar shades of green/teal/blue/orange.
qual_24 <- c(
  "#005AB5", # 1. Cobalt Blue
  "#D52A2A", # 2. Vivid Red
  "#008856", # 3. Emerald Green
  "#7828A0", # 4. Dark Violet / Royal Purple
  "#FF7F00", # 5. Vivid Orange
  "#00A9E0", # 6. Vivid Cyan / Sky Blue
  "#E7298A", # 7. Magenta / Hot Pink
  "#C88800", # 8. Golden Amber / Mustard (deep high-contrast gold, replacing pale yellow)
  "#8C510A", # 9. Chocolate Brown
  "#000000", # 10. Pure Black
  "#841B53", # 11. Deep Wine / Maroon
  "#66A61E", # 12. Olive / Yellow-Green
  "#F06543", # 13. Coral / Salmon
  "#1B365D", # 14. Navy / Deep Midnight Blue
  "#5B6E85", # 15. Slate Gray
  "#9E579D", # 16. Plum / Orchid
  "#A04000", # 17. Rust / Terracotta
  "#008695", # 18. Deep Turquoise
  "#CF1C90", # 19. Vivid Fuchsia
  "#4B4B8F", # 20. Indigo
  "#80BA5A", # 21. Leaf Green
  "#555555", # 22. Dark Charcoal
  "#DDAA33", # 23. Warm Ochre
  "#BB5566"  # 24. Dusty Rose
)
pal <- setNames(rep_len(qual_24, length(plat_levels)), plat_levels)
noncommon_panel_lab <- if (noncommon_fraction < 1) {
  pct_lbl <- sub("\\.?0+$", "", sprintf("%.1f", noncommon_fraction * 100))
  sprintf("C: non-common genes (< %s%% platforms)", pct_lbl)
} else {
  "C: non-common genes"
}
panel_labs <- c(
  all = "A: all genes",
  common = "B: common genes",
  noncommon = noncommon_panel_lab,
  platform_unique = "D: unique to 1 platform"
)

# ---- plotting ---------------------------------------------------------------
make_plot <- function(cur_samples, cur_platform, bars) {
  present_platforms <- unique(cur_platform$platform)
  if (length(present_platforms) == 0) return(invisible(NULL))

  xmax <- 10^ceiling(log10(max(c(cur_samples$rank, cur_platform$rank))))
  W <- 0.40 * log10(xmax)                       # inset width in log10 units

  n_tissues_in_plot <- n_distinct(cur_platform$tissue_type)

  # Determine platform ordering and palette for this specific figure/tissue
  if (!is.null(opt$platforms)) {
    user_order <- intersect(split_arg(opt$platforms), present_platforms)
    plat_order <- c(user_order, setdiff(present_platforms, user_order))
  } else if (n_tissues_in_plot == 1) {
    # For single tissue: strictly order by descending median detected genes (panel 'all')
    gene_order <- bars %>%
      filter(panel == "all") %>%
      arrange(desc(n_med)) %>%
      pull(platform) %>%
      unique() %>%
      intersect(present_platforms)
    plat_order <- c(gene_order, setdiff(present_platforms, gene_order))
  } else {
    # For multi-tissue overview: order by mean detected genes across tissues
    gene_order <- bars %>%
      filter(panel == "all") %>%
      group_by(platform) %>%
      summarise(mean_med = mean(n_med, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(mean_med)) %>%
      pull(platform) %>%
      intersect(present_platforms)
    plat_order <- c(gene_order, setdiff(present_platforms, gene_order))
  }

  N_p_plot <- length(plat_order)
  cur_pal <- setNames(rep_len(qual_24, N_p_plot), plat_order)

  cur_plat <- cur_platform %>%
    filter(platform %in% plat_order) %>%
    mutate(panel = factor(panel, levels = names(panel_labs)),
           platform = factor(platform, levels = plat_order))

  # Prepare inset bars per (tissue_type, panel) with contiguous rank j (ZERO GAPS)
  b <- bars %>%
    filter(platform %in% plat_order) %>%
    mutate(panel = factor(panel, levels = names(panel_labs)),
           platform = factor(platform, levels = plat_order)) %>%
    group_by(tissue_type, panel) %>%
    mutate(
      j = dense_rank(match(platform, plat_order)),
      n_plat_facet = max(j),
      h = pmin(4.5, max(2.6, 28 / n_plat_facet)),
      max_n = max(c(n_q75, n_med, 1), na.rm = TRUE),
      ymax = 96 - (j - 1) * h,
      ymin = ymax - 0.78 * h,
      y_mid = (ymin + ymax) / 2,
      xmax_med = 10^(n_med / max_n * W + 1e-9),
      xmax_q25 = 10^(n_q25 / max_n * W + 1e-9),
      xmax_q75 = 10^(n_q75 / max_n * W + 1e-9),
      lab = nbsp_comma(round(n_med))
    ) %>%
    ungroup()

  txt_sz <- if (max(b$j, na.rm = TRUE) <= 6) 2.4 else if (max(b$j, na.rm = TRUE) <= 12) 2.0 else 1.8

  p <- ggplot()

  # 1. Platform median curves
  p <- p + geom_line(data = cur_plat, aes(rank, cum, colour = platform, group = platform),
                     linetype = "solid", linewidth = 0.75, alpha = 1)

  # 2. Inset bars (median detected genes)
  p <- p + geom_rect(data = b, aes(xmin = 1, xmax = xmax_med, ymin = ymin, ymax = ymax, fill = platform),
                     colour = "grey20", linewidth = 0.3, show.legend = FALSE)

  # 3. Inset IQR whiskers and end ticks (for platforms with > 1 replicate and IQR > 0)
  b_iqr <- b %>% filter(n_rep > 1, xmax_q75 > xmax_q25)
  if (nrow(b_iqr) > 0) {
    p <- p +
      geom_segment(data = b_iqr, aes(x = xmax_q25, xend = xmax_q75, y = y_mid, yend = y_mid),
                   colour = "black", linewidth = 0.35) +
      geom_segment(data = b_iqr, aes(x = xmax_q25, xend = xmax_q25, y = ymin + 0.12 * h, yend = ymax - 0.12 * h),
                   colour = "black", linewidth = 0.35) +
      geom_segment(data = b_iqr, aes(x = xmax_q75, xend = xmax_q75, y = ymin + 0.12 * h, yend = ymax - 0.12 * h),
                   colour = "black", linewidth = 0.35)
  }

  # 4. Inset labels (median detected genes)
  p <- p + geom_text(data = b, aes(x = pmax(xmax_med, xmax_q75) * 1.08, y = y_mid, label = lab),
                     hjust = 0, size = txt_sz, colour = "grey20")

  # Scales, themes, and coordinates
  p <- p +
    scale_x_log10(limits = c(1, xmax), breaks = 10^(0:floor(log10(xmax))), labels = nbsp_comma,
                  expand = expansion(mult = c(0, 0.03))) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
    scale_colour_manual(values = cur_pal, name = "Platform", drop = FALSE,
                        guide = guide_legend(override.aes = list(linewidth = 1.15, linetype = "solid", alpha = 1))) +
    scale_fill_manual(values = cur_pal, guide = "none")

  if (n_tissues_in_plot == 1) {
    p <- p +
      facet_wrap(~ panel, nrow = 2, ncol = 2, labeller = labeller(panel = panel_labs)) +
      labs(title = as.character(unique(cur_plat$tissue_type)[1]))
  } else {
    p <- p + facet_grid(tissue_type ~ panel, labeller = labeller(panel = panel_labs))
  }

  p <- p +
    labs(x = "Number of genes",
         y = "Cumulative contribution to total UMI counts in tissue (%)",
         subtitle = "Solid lines: platform median cumulative contribution (C: complement of common genes; D: replicate-intersected genes unique to 1 platform).\nInset bars: platform median detected genes with IQR error bars (Q1–Q3).") +
    theme_bw(base_size = 8.5) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey90", colour = "black"),
      strip.text = element_text(face = "bold", size = 8.5),
      axis.title = element_text(face = "bold", size = 9),
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 7.5, colour = "grey30", margin = margin(b = 6)),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 8.5),
      legend.text = element_text(size = 8)
    )

  p
}

save_both <- function(p, base, w, h) {
  ggsave(paste0(base, ".png"), p, width = w, height = h, dpi = 300, bg = "white")
  dev <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  ggsave(paste0(base, ".pdf"), p, width = w, height = h, device = dev)
}

for (tt in unique(curves_platform_all$tissue_type)) {
  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")
  save_both(
    make_plot(
      filter(curves_samples_all, tissue_type == tt),
      filter(curves_platform_all, tissue_type == tt),
      filter(bars_all, tissue_type == tt)
    ),
    file.path(opt$out_dir, paste0("cumulative_contribution_", safe)),
    fig_w,
    fig_h
  )
}

if (n_distinct(curves_platform_all$tissue_type) > 1) {
  n_tt <- n_distinct(curves_platform_all$tissue_type)
  save_both(
    make_plot(curves_samples_all, curves_platform_all, bars_all),
    file.path(opt$out_dir, "cumulative_contribution_all_tissues"),
    max(fig_w, 15),
    max(3.8, fig_h * 0.5) * n_tt
  )
}

message("Wrote outputs to ", opt$out_dir)
