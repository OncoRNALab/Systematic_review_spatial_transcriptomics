#!/usr/bin/env Rscript
# =============================================================================
# gene_content_summary.R
#
# Comprehensive cross-tissue gene content comparison between platforms:
# Calculates Jaccard index (intersection / union) and Overlap coefficient
# (intersection / min(size1, size2)) for detected gene sets.
#
# Features:
#   1. Iterates over all tissue types (or a specified subset).
#   2. Determines detected gene sets per sample (with min_umis, min_spots,
#      and optional top_n / top_pct filtering).
#   3. Full species and mixed-species support (e.g. human/mouse xenografts).
#   4. Ensembl ID conversion via BioMart-derived cache file
#      (ensembl_gene_cache_biomart.rds; cache-only, no live queries).
#   5. Evaluates pairwise sample set similarities within each tissue type.
#   6. Combines all pairwise comparisons across all tissues into ONE master
#      pairwise similarity summary file: pairwise_set_similarity_all_tissues.csv.
#   7. Calculates hierarchical summary metrics:
#      - Per platform pair: median of tissue-level median Jaccard and Overlap.
#      - Per platform: median similarity with other platforms per tissue,
#        aggregated across tissues into 1 Final Summary Metric for each platform.
#   8. Produces comprehensive summary tables and publication-quality heatmaps,
#      ranking barplots, and strip plots.
#   9. NOTE: UpSet plots are omitted as requested (not informative across
#      many platforms).
#
# Usage:
#   Rscript gene_content_summary.R [options]
#   Rscript gene_content_summary.R --tissue_type all --species Mouse
#   Rscript gene_content_summary.R --tissue_type "Brain,Liver,Kidney" --top_n 200
# =============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(tibble)
  library(ggplot2)
})

select <- dplyr::select
filter <- dplyr::filter

# ---- Arguments --------------------------------------------------------------
parse_args <- function(a) {
  o <- list(); i <- 1
  while (i <= length(a)) {
    if (!startsWith(a[i], "--")) stop("Unexpected argument: ", a[i])
    if (i == length(a)) stop("Missing value for ", a[i])
    o[[sub("^--", "", a[i])]] <- a[i + 1]; i <- i + 2
  }
  o
}

defaults <- list(
  base_dir        = ".",
  data_dir        = "Stats_underTissue_all",
  annotation      = NULL,
  out_dir         = "Plots_gene_content_summary",
  tissue_type     = "all",
  species         = NULL,
  mixed_species   = "auto",
  platforms       = NULL,
  min_umis        = "1",
  min_spots       = "1",
  subdivide_spots = "auto",
  top_n           = NULL,
  top_pct         = NULL,
  cluster         = "TRUE",
  tile_text_style = "full",
  gene_col        = "gene",
  umi_col         = "times_detected",
  spots_col       = "n_spots"
)

opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
opt$cluster <- as.logical(opt$cluster)

if (!is.null(opt$top_n) && !is.null(opt$top_pct)) {
  stop("Please specify either --top_n OR --top_pct, not both.")
}
if (!is.null(opt$top_n)) {
  opt$top_n <- as.integer(opt$top_n)
  if (opt$top_n <= 0) stop("--top_n must be a positive integer.")
}
if (!is.null(opt$top_pct)) {
  opt$top_pct <- as.numeric(opt$top_pct)
  if (opt$top_pct <= 0 || (opt$top_pct > 1 && opt$top_pct > 100)) {
    stop("--top_pct must be between 0 and 1 (fraction) or 1 and 100 (percentage).")
  }
}

min_umis  <- as.numeric(opt$min_umis)
min_spots <- as.numeric(opt$min_spots)

setwd(opt$base_dir)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(opt$out_dir, "Per_Tissue"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(opt$out_dir, "Heatmaps"), showWarnings = FALSE, recursive = TRUE)

split_arg <- function(x) if (is.null(x)) NULL else str_trim(str_split(x, ",")[[1]])

# Filter tag for output files
filter_tag <- ""
filter_desc <- "all detected genes"
if (!is.null(opt$top_n)) {
  filter_tag <- paste0("_top", opt$top_n)
  filter_desc <- paste0("top ", opt$top_n, " expressed genes")
} else if (!is.null(opt$top_pct)) {
  pct_label <- if (opt$top_pct > 1) paste0(opt$top_pct, "%") else paste0(opt$top_pct * 100, "%")
  pct_tag   <- if (opt$top_pct > 1) paste0(opt$top_pct, "pct") else paste0(opt$top_pct * 100, "pct")
  filter_tag <- paste0("_top", pct_tag)
  filter_desc <- paste0("top ", pct_label, " expressed genes")
}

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

# ---- Annotation Loading -----------------------------------------------------
find_annotation <- function() {
  if (!is.null(opt$annotation)) return(opt$annotation)
  f <- list.files(".", pattern = "^annotation_gene_metric(\\..+)?$", full.names = TRUE)
  if (length(f) == 0) stop("annotation_gene_metric file not found in ", getwd())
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
  x <- str_replace_all(x, "[\u00b5\u03bc]", "u")
  x <- str_replace_all(x, "\u00b2", "2")
  str_replace_all(tolower(str_trim(x)), "[^a-z0-9]+", "_")
}

ann_raw <- read_annotation(find_annotation())
nn <- norm_names(names(ann_raw))

pick <- function(pattern, required = TRUE) {
  m <- which(str_detect(nn, pattern))
  if (length(m) == 0) {
    if (required) stop("Cannot identify annotation column for pattern ", pattern, "; found: ",
                       paste(names(ann_raw), collapse = ", "))
    return(NULL)
  }
  if (length(m) > 1) stop("Multiple annotation columns match pattern ", pattern, ": ",
                          paste(names(ann_raw)[m], collapse = ", "))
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

# Match sample tables on disk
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

# Target tissue types
tissues <- if (tolower(opt$tissue_type) == "all") sort(unique(ann$tissue_type)) else split_arg(opt$tissue_type)
message("Selected tissue types (", length(tissues), "): ", paste(tissues, collapse = ", "))

# ---- Detected Genes Extraction ----------------------------------------------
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

detected_genes <- function(f, sp = NULL) {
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

  # Handle mixed-species datasets (e.g. XYZeq xenografts containing human and mouse RNA)
  is_mixed <- (!is.null(sp) && grepl("mixed", sp, ignore.case = TRUE)) ||
              (mean(grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE), na.rm = TRUE) > 0.05 &&
               mean(grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE), na.rm = TRUE) > 0.05)

  if (is_mixed) {
    target_sp <- if (!is.null(opt$mixed_species) && tolower(str_trim(opt$mixed_species)) != "auto") {
      tolower(str_trim(opt$mixed_species))
    } else if (!is.null(opt$species) && tolower(str_trim(opt$species)) %in% c("mouse", "mus musculus", "mm")) {
      "mouse"
    } else {
      "human"
    }
    target_sp_norm <- normalize_species_key(target_sp)
    if (!is.na(target_sp_norm)) sample_sp_key <- target_sp_norm

    if (target_sp %in% c("human", "hs", "homo sapiens")) {
      is_human_pfx <- grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE)
      is_mouse_pfx <- grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE)
      is_ens_human <- grepl("^ENSG\\d+", raw_genes, ignore.case = TRUE)
      is_ens_mouse <- grepl("^ENSMUSG\\d+", raw_genes, ignore.case = TRUE)

      keep_mask <- if (any(is_human_pfx)) is_human_pfx else if (any(is_ens_human)) is_ens_human else (!is_mouse_pfx & !is_ens_mouse)
      n_dropped <- sum(!keep_mask)
      message("  Mixed-species sample ", basename(f), ": filtered out ", n_dropped,
              " non-human genes; retained ", sum(keep_mask), " human genes.")

      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- raw_genes[keep_mask]
      raw_genes <- sub("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", "", raw_genes, ignore.case = TRUE)
      d[[gene_col]] <- raw_genes
    } else if (target_sp %in% c("mouse", "mm", "mus musculus")) {
      is_mouse_pfx <- grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE)
      is_human_pfx <- grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE)
      is_ens_mouse <- grepl("^ENSMUSG\\d+", raw_genes, ignore.case = TRUE)
      is_ens_human <- grepl("^ENSG\\d+", raw_genes, ignore.case = TRUE)

      keep_mask <- if (any(is_mouse_pfx)) is_mouse_pfx else if (any(is_ens_mouse)) is_ens_mouse else (!is_human_pfx & !is_ens_human)
      n_dropped <- sum(!keep_mask)
      message("  Mixed-species sample ", basename(f), ": filtered out ", n_dropped,
              " human/non-mouse genes; retained ", sum(keep_mask), " mouse genes.")

      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- raw_genes[keep_mask]
      raw_genes <- sub("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", "", raw_genes, ignore.case = TRUE)
      d[[gene_col]] <- raw_genes
    }
  }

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
    genes <- format_gene_symbols(convert_ensembl_ids(clean_genes, label = basename(f)), sample_sp_key)
  } else {
    genes <- format_gene_symbols(raw_genes, sample_sp_key)
  }

  umis_val <- as.numeric(d[[umi_col]])
  spots_val <- if (!is.null(spots_col) && spots_col %in% names(d)) as.numeric(d[[spots_col]]) else rep(min_spots, nrow(d))

  df_filtered <- tibble(gene = genes, umis = umis_val, spots = spots_val) %>%
    filter(!is.na(gene), gene != "", !is.na(umis), umis >= min_umis, !is.na(spots), spots >= min_spots) %>%
    group_by(gene) %>%
    summarise(umis = sum(umis), spots = max(spots), .groups = "drop") %>%
    arrange(desc(umis), desc(spots))

  # Apply top_n or top_pct filtering if requested
  if (!is.null(opt$top_n)) {
    n_keep <- min(opt$top_n, nrow(df_filtered))
    df_filtered <- slice_head(df_filtered, n = n_keep)
  } else if (!is.null(opt$top_pct)) {
    pct_frac <- if (opt$top_pct > 1) opt$top_pct / 100 else opt$top_pct
    n_keep <- max(1, ceiling(nrow(df_filtered) * pct_frac))
    df_filtered <- slice_head(df_filtered, n = n_keep)
  }

  df_filtered %>%
    pull(gene) %>%
    unique()
}

# ---- Tile Formatting Helper -------------------------------------------------
# Format tile labels displaying: median, IQR, number of samples, and number of tissues
format_tile_label <- function(med, iqr, n_tis, n_samp, is_diag, style = "full") {
  out <- character(length(med))
  for (i in seq_along(med)) {
    m <- med[i]; q <- iqr[i]; tis <- n_tis[i]; s <- n_samp[i]; d <- is_diag[i]
    if (is.na(m)) {
      if (!is.na(s) && s > 0) {
        out[i] <- sprintf("NA\n(n=%d)", s)
      } else {
        out[i] <- "NA"
      }
    } else {
      # IQR string
      iqr_str <- if (is.na(q)) {
        "IQR NA"
      } else if (q < 0.005) {
        "IQR <0.01"
      } else {
        sprintf("IQR %.2f", q)
      }

      # Sample string: e.g. "n=12" or "12 samples"
      samp_short <- if (!is.na(s) && s > 0) sprintf("n=%d", s) else ""
      samp_full  <- if (!is.na(s) && s > 0) {
        if (s == 1) "1 sample" else sprintf("%d samples", s)
      } else {
        ""
      }

      # Tissue string: e.g. "4 tis" or "4 tissues"
      tis_num <- max(1, ifelse(is.na(tis), 1, tis))
      tis_short <- sprintf("%d tis", tis_num)
      tis_full  <- if (tis_num == 1) "1 tissue" else sprintf("%d tissues", tis_num)

      if (style == "compact") {
        out[i] <- sprintf("%.2f\n%s\nn=%d, %dt", m, iqr_str, ifelse(is.na(s), 0, s), tis_num)
      } else {
        if (nzchar(samp_full)) {
          out[i] <- sprintf("%.2f\n%s\n%s\n%s", m, iqr_str, samp_full, tis_full)
        } else {
          out[i] <- sprintf("%.2f\n%s\n%s", m, iqr_str, tis_full)
        }
      }
    }
  }
  out
}

# =============================================================================
# PART 1: PER-TISSUE COMPUTATION & SIMILARITIES
# =============================================================================
all_pairwise_stats <- list()
all_tissue_platform_stats <- list()
all_sample_summaries <- list()

for (tt in tissues) {
  message("\n========================================================")
  message("Processing Tissue Type: ", tt)
  message("========================================================")
  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")

  sel <- ann %>% filter(tolower(str_trim(tissue_type)) == tolower(str_trim(tt)))
  if (!is.null(opt$species)) {
    req_sp <- tolower(str_trim(opt$species))
    if (req_sp %in% c("human", "homo sapiens", "hs")) {
      sel <- sel %>% filter(tolower(str_trim(species)) %in% c("human", "homo sapiens", "mixed"))
    } else if (req_sp %in% c("mouse", "mus musculus", "mm")) {
      sel <- sel %>% filter(tolower(str_trim(species)) %in% c("mouse", "mus musculus", "mixed"))
    } else {
      sel <- sel %>% filter(tolower(str_trim(species)) == req_sp)
    }
  }
  if (!is.null(opt$platforms)) {
    req_p <- split_arg(opt$platforms)
    sel <- sel %>% filter(platform %in% req_p | platform_orig %in% req_p)
  }

  if (nrow(sel) < 2) {
    message("Fewer than 2 samples for tissue ", tt, "; skipping.")
    next
  }

  P <- if (!is.null(opt$platforms)) {
    req_p <- split_arg(opt$platforms)
    p_matched <- unlist(lapply(req_p, function(p) unique(sel$platform[sel$platform == p | sel$platform_orig == p])))
    unique(p_matched)
  } else {
    sort(unique(sel$platform))
  }

  sel <- sel %>%
    mutate(platform = factor(platform, levels = P)) %>%
    arrange(platform, sample_id) %>%
    group_by(platform) %>%
    mutate(n_rep = n(), rep_k = row_number()) %>%
    ungroup() %>%
    mutate(platform = as.character(platform),
           set_label = ifelse(n_rep > 1, paste0(platform, " (", rep_k, ")"), platform))

  # Extract detected genes for each sample
  sets <- map2(sel$file, sel$species, detected_genes)
  names(sets) <- sel$set_label
  message("Sets: ", length(sets), " | genes per set: ", paste(lengths(sets), collapse = ", "))

  # Save presence matrix, common genes, and set sizes for this tissue
  all_genes <- sort(unique(unlist(sets)))
  pres <- tibble(gene = all_genes)
  for (nm in names(sets)) pres[[nm]] <- as.integer(all_genes %in% sets[[nm]])
  write_csv(pres, file.path(opt$out_dir, "Per_Tissue", paste0("presence_matrix_", safe, filter_tag, ".csv")))

  common <- all_genes[rowSums(pres[, -1, drop = FALSE]) == length(sets)]
  write_csv(tibble(gene = common), file.path(opt$out_dir, "Per_Tissue", paste0("common_genes_", safe, filter_tag, ".csv")))

  set_sizes <- sel %>% transmute(tissue_type = tt, set_label, sample_id, platform, species, n_genes = lengths(sets))
  write_csv(set_sizes, file.path(opt$out_dir, "Per_Tissue", paste0("set_sizes_", safe, filter_tag, ".csv")))
  all_sample_summaries[[tt]] <- set_sizes

  message("Genes in the union: ", length(all_genes), " | in every set: ", length(common))

  # Compute pairwise sample set similarity
  labs_all <- names(sets)
  sim <- expand_grid(set_1 = labs_all, set_2 = labs_all) %>%
    mutate(
      tissue_type  = tt,
      n_set_1      = lengths(sets[set_1]),
      n_set_2      = lengths(sets[set_2]),
      intersection = map2_int(set_1, set_2, ~ length(intersect(sets[[.x]], sets[[.y]]))),
      union        = n_set_1 + n_set_2 - intersection,
      jaccard      = intersection / union,
      overlap_coef = intersection / pmin(n_set_1, n_set_2),
      platform_1   = sel$platform[match(set_1, sel$set_label)],
      platform_2   = sel$platform[match(set_2, sel$set_label)],
      sample_id_1  = sel$sample_id[match(set_1, sel$set_label)],
      sample_id_2  = sel$sample_id[match(set_2, sel$set_label)]
    )

  # Unique non-redundant pairs (set_1 < set_2 by index)
  sim_unique <- sim %>% filter(match(set_1, labs_all) < match(set_2, labs_all))
  write_csv(sim_unique, file.path(opt$out_dir, "Per_Tissue", paste0("pairwise_set_similarity_", safe, filter_tag, ".csv")))
  all_pairwise_stats[[tt]] <- sim_unique

  # Per-tissue platform-level comparison summary
  plat_sum_tissue <- sim %>%
    filter(platform_1 != platform_2, match(platform_1, P) < match(platform_2, P)) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      tissue_type    = tt,
      n_comparisons  = n(),
      jaccard_median = median(jaccard, na.rm = TRUE),
      jaccard_iqr    = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      jaccard_mean   = mean(jaccard, na.rm = TRUE),
      overlap_median = median(overlap_coef, na.rm = TRUE),
      overlap_iqr    = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      overlap_mean   = mean(overlap_coef, na.rm = TRUE),
      .groups        = "drop"
    )
  write_csv(plat_sum_tissue, file.path(opt$out_dir, "Per_Tissue", paste0("jaccard_platform_summary_", safe, filter_tag, ".csv")))

  # Store per-tissue platform pairs for hierarchical rollup and per-tissue heatmaps
  # 1. Cross-platform comparisons (platform_1 != platform_2)
  plat_cross <- sim %>%
    filter(platform_1 != platform_2) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      tissue_type      = tt,
      n_samples        = n_distinct(c(sample_id_1, sample_id_2)),
      k_pairs          = n(),
      jaccard_med      = median(jaccard, na.rm = TRUE),
      jaccard_iqr      = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      overlap_coef_med = median(overlap_coef, na.rm = TRUE),
      overlap_coef_iqr = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      is_diag          = FALSE,
      .groups          = "drop"
    )

  # 2. Within-platform replicate comparisons (platform_1 == platform_2, distinct pairs)
  plat_diag_reps <- sim %>%
    filter(platform_1 == platform_2, match(set_1, labs_all) < match(set_2, labs_all)) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      tissue_type      = tt,
      n_samples        = n_distinct(c(sample_id_1, sample_id_2)),
      k_pairs          = n(),
      jaccard_med      = median(jaccard, na.rm = TRUE),
      jaccard_iqr      = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      overlap_coef_med = median(overlap_coef, na.rm = TRUE),
      overlap_coef_iqr = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      is_diag          = TRUE,
      .groups          = "drop"
    )

  # 3. Single-replicate platforms (n = 1 sample in this tissue, no distinct replicate pairs: NA)
  single_plats <- setdiff(P, unique(plat_diag_reps$platform_1))
  plat_diag_singles <- tibble(
    platform_1       = single_plats,
    platform_2       = single_plats,
    tissue_type      = tt,
    n_samples        = 1L,
    k_pairs          = 0L,
    jaccard_med      = NA_real_,
    jaccard_iqr      = NA_real_,
    overlap_coef_med = NA_real_,
    overlap_coef_iqr = NA_real_,
    is_diag          = TRUE
  )

  plat_pairs_tissue <- bind_rows(plat_cross, plat_diag_reps, plat_diag_singles)
  all_tissue_platform_stats[[tt]] <- plat_pairs_tissue

  # Per-tissue sample-by-sample heatmap function
  heat_tissue <- function(metric, title_leg, suffix) {
    d <- sim %>% mutate(set_1 = factor(set_1, levels = labs_all), set_2 = factor(set_2, levels = rev(labs_all)),
                        value = .data[[metric]])
    n_s <- length(labs_all)
    sz <- max(6, min(24, 0.12 * n_s + 4))
    txt_size <- if (n_s <= 20) 2.5 else if (n_s <= 35) 1.8 else 0

    g <- ggplot(d, aes(set_1, set_2, fill = value)) +
      geom_tile(colour = if (n_s <= 40) "white" else NA, linewidth = 0.2)

    if (txt_size > 0) {
      g <- g + geom_text(aes(label = sprintf("%.2f", value)), size = txt_size)
    }

    g <- g +
      scale_fill_viridis_c(limits = c(0, 1), name = title_leg) +
      labs(title = paste0(title_leg, " Matrix: ", tt, if (filter_tag != "") paste0(" (", filter_desc, ")") else ""),
           subtitle = paste0("Pairwise ", tolower(title_leg), " between sample pairs (1 tissue)")) +
      theme_minimal(base_size = if (n_s <= 30) 10 else 7) +
      theme(
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(colour = "black", size = if (n_s <= 30) 8 else 4),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30")
      ) +
      coord_fixed()

    out_base <- file.path(opt$out_dir, "Per_Tissue", paste0(suffix, "_heatmap_", safe, filter_tag))
    ggsave(paste0(out_base, ".png"), g, width = sz + 1, height = sz, dpi = 300, bg = "white", limitsize = FALSE)
    ggsave(paste0(out_base, ".pdf"), g, width = sz + 1, height = sz, limitsize = FALSE)
  }
  heat_tissue("jaccard", "Jaccard", "jaccard")
  heat_tissue("overlap_coef", "Overlap", "overlap")

  # Per-tissue platform-level heatmap function: displays median, IQR, number of samples, and tissue count (1 tissue)
  heat_platform_tissue <- function(metric_prefix, title_metric, suffix) {
    if (length(P) < 2) return(invisible())
    med_col <- paste0(metric_prefix, "_med")
    iqr_col <- paste0(metric_prefix, "_iqr")

    d_p <- plat_pairs_tissue %>%
      mutate(
        platform_1 = factor(platform_1, levels = P),
        platform_2 = factor(platform_2, levels = rev(P)),
        value      = .data[[med_col]],
        iqr_val    = .data[[iqr_col]],
        tile_lbl   = format_tile_label(value, iqr_val, n_tis = rep(1L, n()), n_samp = n_samples, is_diag = is_diag, style = opt$tile_text_style),
        txt_col    = ifelse(is.na(value), "grey25", ifelse(value < 0.45, "white", "grey15"))
      )

    p_sz <- max(7.0, 0.65 * length(P) + 2.8)
    val_sz <- if (length(P) <= 8) 3.0 else if (length(P) <= 14) 2.3 else 1.8

    plat_counts <- sel %>% count(platform)
    axis_lbls <- setNames(paste0(plat_counts$platform, " (n=", plat_counts$n, ")"), plat_counts$platform)

    g_p <- ggplot(d_p, aes(platform_1, platform_2, fill = value)) +
      geom_tile(colour = "white", linewidth = 0.3) +
      geom_text(aes(label = tile_lbl, colour = txt_col), size = val_sz, lineheight = 0.85, show.legend = FALSE) +
      scale_colour_identity() +
      scale_fill_viridis_c(limits = c(0, 1), na.value = "grey85", name = title_metric) +
      scale_x_discrete(labels = axis_lbls) +
      scale_y_discrete(labels = axis_lbls) +
      labs(
        title = paste0("Platform-Level Median ", title_metric, ": ", tt, if (filter_tag != "") paste0(" (", filter_desc, ")") else ""),
        subtitle = paste0("Each tile shows: median ", tolower(title_metric), ", IQR, number of samples, and tissue count (1 tissue).\n",
                          "Diagonal: within-platform replicate concordance. Platform axes indicate sample counts (n).")
      ) +
      theme_minimal(base_size = 9) +
      theme(
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "grey15", face = "bold"),
        axis.text.y = element_text(colour = "grey15", face = "bold"),
        plot.title = element_text(size = 11, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "grey30")
      ) +
      coord_fixed()

    out_base <- file.path(opt$out_dir, "Per_Tissue", paste0("heatmap_platform_", suffix, "_", safe, filter_tag))
    ggsave(paste0(out_base, ".png"), g_p, width = p_sz + 1.5, height = p_sz, dpi = 300, bg = "white", limitsize = FALSE)
    ggsave(paste0(out_base, ".pdf"), g_p, width = p_sz + 1.5, height = p_sz, limitsize = FALSE)
  }
  heat_platform_tissue("jaccard", "Jaccard Index", "jaccard")
  heat_platform_tissue("overlap_coef", "Overlap Coefficient", "overlap")
}

if (length(all_pairwise_stats) == 0) {
  stop("No pairwise comparisons could be generated for any tissue.")
}

# =============================================================================
# PART 2: COMBINE ALL PAIRWISE STATS INTO ONE MASTER SUMMARY FILE
# =============================================================================
message("\n========================================================")
message("Aggregating All Tissues into Master Pairwise Summary File")
message("========================================================")

all_pairs <- bind_rows(all_pairwise_stats)
master_pairwise_file <- file.path(opt$out_dir, paste0("pairwise_set_similarity_all_tissues", filter_tag, ".csv"))
write_csv(all_pairs, master_pairwise_file)
# Also create alias for convenience
write_csv(all_pairs, file.path(opt$out_dir, "pairwise_stats_summary.csv"))
write_csv(all_pairs, file.path(opt$out_dir, "pairwise_set_similarity_summary.csv"))
message("Master pairwise stats saved to: ", master_pairwise_file, " (", nrow(all_pairs), " total pairs)")

if (length(all_sample_summaries) > 0) {
  sample_master_tbl <- bind_rows(all_sample_summaries)
  write_csv(sample_master_tbl, file.path(opt$out_dir, "sample_detected_genes_summary.csv"))
}

# =============================================================================
# PART 3: HIERARCHICAL PLATFORM SUMMARIES ACROSS TISSUES
# =============================================================================
message("\n--- Computing Hierarchical Cross-Tissue Platform Summaries ---")

# Metadata per platform
plat_meta <- ann %>%
  filter(tissue_type %in% tissues) %>%
  group_by(platform) %>%
  summarise(
    n_samples  = n_distinct(sample_id),
    n_tissues  = n_distinct(tissue_type),
    tissues    = paste(sort(unique(tissue_type)), collapse = ", "),
    .groups    = "drop"
  )

all_platforms <- if (!is.null(opt$platforms)) {
  intersect(split_arg(opt$platforms), unique(plat_meta$platform))
} else {
  sort(unique(plat_meta$platform))
}

# Combine per-tissue platform pair stats
pair_by_tissue <- bind_rows(all_tissue_platform_stats)

# Symmetrize platform pairs for full pairwise representation
pair_by_tissue_sym <- bind_rows(
  pair_by_tissue,
  pair_by_tissue %>%
    filter(platform_1 != platform_2) %>%
    rename(p1_tmp = platform_1, p2_tmp = platform_2) %>%
    mutate(platform_1 = p2_tmp, platform_2 = p1_tmp) %>%
    select(-p1_tmp, -p2_tmp)
)

# Step A: Platform-pair cross-tissue summary (Median of tissue-level medians)
plat_off_summary <- pair_by_tissue_sym %>%
  filter(!is_diag) %>%
  group_by(platform_1, platform_2) %>%
  summarise(
    jaccard_median      = median(jaccard_med, na.rm = TRUE),
    jaccard_iqr         = if (n() >= 2) IQR(jaccard_med, na.rm = TRUE) else NA_real_,
    overlap_coef_median = median(overlap_coef_med, na.rm = TRUE),
    overlap_coef_iqr    = if (n() >= 2) IQR(overlap_coef_med, na.rm = TRUE) else NA_real_,
    n_tissues           = n_distinct(tissue_type),
    k_total_pairs       = sum(k_pairs),
    is_diag             = FALSE,
    .groups             = "drop"
  )

# Diagonal within-platform replicate concordance across tissues
plat_diag_reps <- pair_by_tissue_sym %>%
  filter(is_diag) %>%
  group_by(platform_1, platform_2) %>%
  summarise(
    jaccard_median      = median(jaccard_med, na.rm = TRUE),
    jaccard_iqr         = if (n() >= 2) IQR(jaccard_med, na.rm = TRUE) else NA_real_,
    overlap_coef_median = median(overlap_coef_med, na.rm = TRUE),
    overlap_coef_iqr    = if (n() >= 2) IQR(overlap_coef_med, na.rm = TRUE) else NA_real_,
    n_tissues           = n_distinct(tissue_type),
    k_total_pairs       = sum(k_pairs),
    is_diag             = TRUE,
    .groups             = "drop"
  )

# Fill in any missing single-replicate platforms on diagonal with NA
missing_diag <- setdiff(all_platforms, plat_diag_reps$platform_1)
plat_diag_singles <- tibble(
  platform_1          = missing_diag,
  platform_2          = missing_diag,
  jaccard_median      = NA_real_,
  jaccard_iqr         = NA_real_,
  overlap_coef_median = NA_real_,
  overlap_coef_iqr    = NA_real_,
  n_tissues           = 0,
  k_total_pairs       = 0,
  is_diag             = TRUE
)

plat_pair_cross_summary <- bind_rows(plat_off_summary, plat_diag_reps, plat_diag_singles)

# Attach total unique samples involved in each platform comparison across tissues
plat_pair_samples_off <- all_pairs %>%
  filter(platform_1 != platform_2) %>%
  bind_rows(
    all_pairs %>%
      filter(platform_1 != platform_2) %>%
      rename(p1 = platform_1, p2 = platform_2, s1 = sample_id_1, s2 = sample_id_2) %>%
      mutate(platform_1 = p2, platform_2 = p1, sample_id_1 = s2, sample_id_2 = s1) %>%
      select(-p1, -p2, -s1, -s2)
  ) %>%
  group_by(platform_1, platform_2) %>%
  summarise(
    n_samples = n_distinct(c(sample_id_1, sample_id_2)),
    .groups = "drop"
  )

plat_pair_samples_diag <- all_pairs %>%
  filter(platform_1 == platform_2) %>%
  group_by(platform_1, platform_2) %>%
  summarise(
    n_samples = n_distinct(c(sample_id_1, sample_id_2)),
    .groups = "drop"
  )

plat_pair_samples_all <- bind_rows(plat_pair_samples_off, plat_pair_samples_diag)

plat_pair_cross_summary <- plat_pair_cross_summary %>%
  left_join(plat_pair_samples_all, by = c("platform_1", "platform_2")) %>%
  mutate(
    n_samples = if_else(is.na(n_samples) & platform_1 == platform_2,
                        plat_meta$n_samples[match(platform_1, plat_meta$platform)],
                        n_samples)
  )

write_csv(plat_pair_cross_summary, file.path(opt$out_dir, paste0("platform_pair_cross_tissue_summary", filter_tag, ".csv")))

# Wide platform x platform matrices of cross-tissue medians
jaccard_pair_matrix <- plat_pair_cross_summary %>%
  select(platform_1, platform_2, jaccard_median) %>%
  pivot_wider(names_from = platform_2, values_from = jaccard_median)
write_csv(jaccard_pair_matrix, file.path(opt$out_dir, paste0("platform_matrix_jaccard_median_all_tissues", filter_tag, ".csv")))

overlap_pair_matrix <- plat_pair_cross_summary %>%
  select(platform_1, platform_2, overlap_coef_median) %>%
  pivot_wider(names_from = platform_2, values_from = overlap_coef_median)
write_csv(overlap_pair_matrix, file.path(opt$out_dir, paste0("platform_matrix_overlap_median_all_tissues", filter_tag, ".csv")))

# Step B: Per-platform summary with other platforms -> Summary Tables & Final Metric
# 1. Per-tissue breakdown: median similarity of each platform with all other platforms in each tissue
plat_tissue_cross <- pair_by_tissue_sym %>%
  filter(!is_diag) %>%
  group_by(tissue_type, platform = platform_1) %>%
  summarise(
    tissue_cross_jaccard    = median(jaccard_med, na.rm = TRUE),
    tissue_cross_overlap    = median(overlap_coef_med, na.rm = TRUE),
    n_partner_platforms     = n_distinct(platform_2),
    k_cross_platform_pairs  = sum(k_pairs),
    .groups                 = "drop"
  )

# Replicate concordance per tissue
plat_tissue_within <- pair_by_tissue_sym %>%
  filter(is_diag) %>%
  group_by(tissue_type, platform = platform_1) %>%
  summarise(
    tissue_replicate_jaccard = median(jaccard_med, na.rm = TRUE),
    tissue_replicate_overlap = median(overlap_coef_med, na.rm = TRUE),
    k_replicate_pairs        = sum(k_pairs),
    .groups                  = "drop"
  )

plat_tissue_combined <- full_join(plat_tissue_cross, plat_tissue_within, by = c("tissue_type", "platform"))

# 2. Pooled direct sample-pair similarities across all other platforms
plat_pooled_stats <- all_pairs %>%
  filter(platform_1 != platform_2) %>%
  # Count each sample pair for both platforms
  bind_rows(
    all_pairs %>%
      filter(platform_1 != platform_2) %>%
      rename(p1 = platform_1, p2 = platform_2) %>%
      mutate(platform_1 = p2, platform_2 = p1) %>%
      select(-p1, -p2)
  ) %>%
  group_by(platform = platform_1) %>%
  summarise(
    pooled_cross_jaccard       = median(jaccard, na.rm = TRUE),
    pooled_cross_jaccard_iqr   = IQR(jaccard, na.rm = TRUE),
    pooled_cross_overlap       = median(overlap_coef, na.rm = TRUE),
    pooled_cross_overlap_iqr   = IQR(overlap_coef, na.rm = TRUE),
    total_cross_platform_pairs = n(),
    .groups                    = "drop"
  )

plat_pooled_reps <- all_pairs %>%
  filter(platform_1 == platform_2) %>%
  group_by(platform = platform_1) %>%
  summarise(
    pooled_replicate_jaccard   = median(jaccard, na.rm = TRUE),
    pooled_replicate_overlap   = median(overlap_coef, na.rm = TRUE),
    total_replicate_pairs      = n(),
    .groups                    = "drop"
  )

# 3. Platform 1 FINAL SUMMARY METRIC: median of tissue-level medians
platform_final_summary <- plat_tissue_combined %>%
  group_by(platform) %>%
  summarise(
    final_summary_jaccard          = median(tissue_cross_jaccard, na.rm = TRUE),
    iqr_tissue_jaccard             = IQR(tissue_cross_jaccard, na.rm = TRUE),
    final_summary_overlap          = median(tissue_cross_overlap, na.rm = TRUE),
    iqr_tissue_overlap             = IQR(tissue_cross_overlap, na.rm = TRUE),
    final_replicate_ceiling_jaccard = median(tissue_replicate_jaccard, na.rm = TRUE),
    final_replicate_ceiling_overlap = median(tissue_replicate_overlap, na.rm = TRUE),
    n_tissues_benchmarked          = n_distinct(tissue_type[!is.na(tissue_cross_jaccard)]),
    tissues_benchmarked            = paste(sort(unique(tissue_type[!is.na(tissue_cross_jaccard)])), collapse = ", "),
    .groups                        = "drop"
  ) %>%
  left_join(dplyr::select(plat_meta, platform, n_samples), by = "platform") %>%
  left_join(plat_pooled_stats, by = "platform") %>%
  left_join(plat_pooled_reps, by = "platform") %>%
  arrange(desc(final_summary_jaccard))

# 4. Comprehensive Platform Summary Table (2-Step Hierarchical Median)
platform_summary_table <- platform_final_summary %>%
  dplyr::select(
    platform,
    n_samples,
    n_tissues = n_tissues_benchmarked,
    two_step_median_jaccard_with_others   = final_summary_jaccard,
    median_jaccard_with_other_platforms   = final_summary_jaccard,
    iqr_jaccard_across_tissues            = iqr_tissue_jaccard,
    two_step_median_overlap_with_others   = final_summary_overlap,
    median_overlap_with_other_platforms   = final_summary_overlap,
    iqr_overlap_across_tissues            = iqr_tissue_overlap,
    pooled_median_jaccard_with_others     = pooled_cross_jaccard,
    pooled_jaccard_iqr_with_others        = pooled_cross_jaccard_iqr,
    pooled_median_overlap_with_others     = pooled_cross_overlap,
    replicate_ceiling_jaccard             = final_replicate_ceiling_jaccard,
    replicate_ceiling_overlap             = final_replicate_ceiling_overlap,
    total_cross_platform_pairs,
    total_replicate_pairs,
    tissues_benchmarked
  )

# 5. Wide matrices: Platform x Tissue showing 2-step median and per-tissue medians
plat_tissue_jaccard_wide <- plat_tissue_combined %>%
  filter(!is.na(tissue_cross_jaccard)) %>%
  dplyr::select(platform, tissue_type, tissue_cross_jaccard) %>%
  pivot_wider(names_from = tissue_type, values_from = tissue_cross_jaccard)

platform_jaccard_by_tissue_matrix <- platform_summary_table %>%
  dplyr::select(
    platform,
    n_samples,
    n_tissues,
    two_step_median_jaccard_with_others,
    replicate_ceiling_jaccard
  ) %>%
  mutate(overall_median_jaccard_with_others = two_step_median_jaccard_with_others) %>%
  left_join(plat_tissue_jaccard_wide, by = "platform") %>%
  arrange(desc(two_step_median_jaccard_with_others))

plat_tissue_overlap_wide <- plat_tissue_combined %>%
  filter(!is.na(tissue_cross_overlap)) %>%
  dplyr::select(platform, tissue_type, tissue_cross_overlap) %>%
  pivot_wider(names_from = tissue_type, values_from = tissue_cross_overlap)

platform_overlap_by_tissue_matrix <- platform_summary_table %>%
  dplyr::select(
    platform,
    n_samples,
    n_tissues,
    two_step_median_overlap_with_others,
    replicate_ceiling_overlap
  ) %>%
  mutate(overall_median_overlap_with_others = two_step_median_overlap_with_others) %>%
  left_join(plat_tissue_overlap_wide, by = "platform") %>%
  arrange(desc(two_step_median_overlap_with_others))

# Export summary tables
write_csv(platform_final_summary, file.path(opt$out_dir, paste0("platform_gene_content_overall_metrics", filter_tag, ".csv")))
write_csv(platform_summary_table, file.path(opt$out_dir, paste0("platform_gene_content_summary_table", filter_tag, ".csv")))
write_csv(platform_summary_table, file.path(opt$out_dir, "platform_summary.csv"))
write_csv(platform_jaccard_by_tissue_matrix, file.path(opt$out_dir, paste0("platform_jaccard_by_tissue_matrix", filter_tag, ".csv")))
write_csv(platform_overlap_by_tissue_matrix, file.path(opt$out_dir, paste0("platform_overlap_by_tissue_matrix", filter_tag, ".csv")))
write_csv(plat_tissue_combined, file.path(opt$out_dir, paste0("platform_gene_content_by_tissue_tidy", filter_tag, ".csv")))

message("\n=== Platform Summary: 2-Step Hierarchical Median (Median across tissues of per-tissue medians) ===")
print(as.data.frame(platform_summary_table %>%
  dplyr::select(platform, n_samples, n_tissues,
                two_step_median_jaccard = two_step_median_jaccard_with_others,
                rep_ceiling_jaccard = replicate_ceiling_jaccard,
                two_step_median_overlap = two_step_median_overlap_with_others,
                rep_ceiling_overlap = replicate_ceiling_overlap,
                tissues = tissues_benchmarked)))

# =============================================================================
# PART 4: HEATMAPS & VISUALIZATIONS
# =============================================================================
message("\n--- Constructing Hierarchical Heatmaps, Barplots & Strip Plots ---")

# Determine platform ordering via hierarchical clustering if requested
p_order <- all_platforms
if (opt$cluster && length(all_platforms) >= 3) {
  p_mat <- plat_pair_cross_summary %>%
    select(platform_1, platform_2, jaccard_median) %>%
    pivot_wider(names_from = platform_2, values_from = jaccard_median, values_fill = 0) %>%
    column_to_rownames("platform_1")
  common_names <- intersect(all_platforms, rownames(p_mat))
  if (length(common_names) >= 3) {
    p_mat <- as.matrix(p_mat[common_names, common_names])
    p_sym <- (p_mat + t(p_mat)) / 2
    diag(p_sym) <- 1
    p_dist <- as.dist(1 - p_sym)
    p_dist[is.na(p_dist)] <- 1
    tryCatch({
      hc <- hclust(p_dist, method = "complete")
      p_order <- hc$labels[hc$order]
    }, error = function(e) {
      p_order <- all_platforms
    })
  }
}

# Heatmap function for cross-tissue platform pairs
heat_cross_platform <- function(metric_col, title_metric, file_prefix) {
  iqr_col <- if (metric_col == "jaccard_median") "jaccard_iqr" else "overlap_coef_iqr"

  d_plot <- plat_pair_cross_summary %>%
    filter(platform_1 %in% p_order, platform_2 %in% p_order) %>%
    mutate(
      platform_1 = factor(platform_1, levels = p_order),
      platform_2 = factor(platform_2, levels = rev(p_order)),
      value      = .data[[metric_col]],
      iqr_val    = .data[[iqr_col]],
      tile_lbl   = format_tile_label(value, iqr_val, n_tissues, n_samples, is_diag, style = opt$tile_text_style),
      txt_col    = ifelse(is.na(value), "grey25", ifelse(value < 0.45, "white", "grey15"))
    )

  n_p   <- length(p_order)
  fig_w <- max(8.5, 0.75 * n_p + 3.5)
  fig_h <- max(8.0, 0.75 * n_p + 3.0)
  val_size <- if (n_p <= 8) 3.1 else if (n_p <= 14) 2.4 else if (n_p <= 20) 1.9 else 1.5

  plat_counts <- plat_meta %>% filter(platform %in% p_order)
  axis_lbls <- setNames(paste0(plat_counts$platform, " (n=", plat_counts$n_samples, ", ", plat_counts$n_tissues, " tis)"), plat_counts$platform)

  g <- ggplot(d_plot, aes(platform_1, platform_2, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    geom_text(aes(label = tile_lbl, colour = txt_col), size = val_size, lineheight = 0.85, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_viridis_c(limits = c(0, 1), na.value = "grey85", name = paste("Median", title_metric)) +
    scale_x_discrete(labels = axis_lbls) +
    scale_y_discrete(labels = axis_lbls) +
    labs(
      title = paste0("Cross-Tissue Platform Comparison: Median ", title_metric),
      subtitle = paste0("Each tile shows: median ", tolower(title_metric), ", IQR, number of samples, and number of tissues (", filter_desc, ").\n",
                        "Hierarchical summary: median per tissue, then median across tissues. Diagonal: replicate concordance."),
      caption = "Grey tiles: no overlapping tissues between platforms."
    ) +
    theme_minimal(base_size = if (n_p <= 20) 10 else 8) +
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "grey15", face = "bold"),
      axis.text.y = element_text(colour = "grey15", face = "bold"),
      plot.title = element_text(size = 12, face = "bold"),
      plot.subtitle = element_text(size = 8.5, colour = "grey30"),
      plot.caption = element_text(size = 8, colour = "grey50"),
      legend.key.height = unit(1.0, "cm"),
      legend.key.width = unit(0.4, "cm")
    ) +
    coord_fixed()

  out_base <- file.path(opt$out_dir, "Heatmaps", paste0(file_prefix, "_all_tissues", filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = fig_w, height = fig_h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(paste0(out_base, ".pdf"), g, width = fig_w, height = fig_h, limitsize = FALSE)
  # Also copy to root out_dir
  ggsave(file.path(opt$out_dir, paste0(file_prefix, "_all_tissues", filter_tag, ".png")),
         g, width = fig_w, height = fig_h, dpi = 300, bg = "white", limitsize = FALSE)
}

heat_cross_platform("jaccard_median", "Jaccard Index", "heatmap_platform_jaccard")
heat_cross_platform("overlap_coef_median", "Overlap Coefficient", "heatmap_platform_overlap")

# Ranking Barplots / Lollipop Plots for Final Platform Metrics
bar_ranking <- function(metric_col, title_metric, file_prefix) {
  d_bar <- platform_summary_table %>%
    filter(!is.na(.data[[metric_col]])) %>%
    mutate(platform = factor(platform, levels = rev(platform[order(.data[[metric_col]])])))

  if (nrow(d_bar) == 0) return(invisible())
  sz_h <- max(5, 0.35 * nrow(d_bar) + 2)

  g <- ggplot(d_bar, aes(x = platform, y = .data[[metric_col]])) +
    geom_col(fill = "#2c7bb6", width = 0.65, alpha = 0.85) +
    geom_text(aes(label = sprintf("%.2f", .data[[metric_col]])), hjust = -0.15, size = 3.2) +
    coord_flip() +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.1))) +
    labs(
      title = paste0("Platform Ranking: 1 Final Summary Metric (", title_metric, ")"),
      subtitle = paste0("Median across tissues of each platform's median ", tolower(title_metric), " with other platforms"),
      x = "Platform",
      y = paste("Median Cross-Platform", title_metric)
    ) +
    theme_minimal(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      axis.text = element_text(colour = "black"),
      plot.title = element_text(size = 12, face = "bold")
    )

  out_base <- file.path(opt$out_dir, paste0(file_prefix, filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 8, height = sz_h, dpi = 300, bg = "white")
  ggsave(paste0(out_base, ".pdf"), g, width = 8, height = sz_h)
}

bar_ranking("median_jaccard_with_other_platforms", "Jaccard Index", "barplot_platform_final_jaccard")
bar_ranking("median_overlap_with_other_platforms", "Overlap Coefficient", "barplot_platform_final_overlap")

# Benchmark Ranking Chart: 2-Step Hierarchical Median + Individual Tissue Medians
plot_benchmark_ranking <- function(metric_prefix, title_metric, file_prefix) {
  final_col <- paste0("final_summary_", metric_prefix)
  tissue_col <- paste0("tissue_cross_", metric_prefix)

  ranked_df <- platform_final_summary %>%
    filter(!is.na(.data[[final_col]])) %>%
    arrange(.data[[final_col]]) %>%
    mutate(platform_ranked = factor(platform, levels = platform))

  if (nrow(ranked_df) == 0) return(invisible())

  plot_tissue_pts <- plat_tissue_combined %>%
    filter(!is.na(.data[[tissue_col]])) %>%
    mutate(
      platform_ranked = factor(platform, levels = levels(ranked_df$platform_ranked)),
      val = .data[[tissue_col]]
    )

  sz_h <- max(5.5, 0.38 * nrow(ranked_df) + 2.5)

  g <- ggplot(ranked_df, aes(x = .data[[final_col]], y = platform_ranked)) +
    geom_vline(xintercept = seq(0, 1, 0.2), colour = "grey90", linewidth = 0.3) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey70", linewidth = 0.4) +
    # 2-Step Median Vertical Stripe Marker (thin grey line, Step 2: median across tissues)
    geom_crossbar(
      aes(xmin = .data[[final_col]], xmax = .data[[final_col]]),
      width = 0.6, colour = "grey50", linewidth = 0.4
    ) +
    # Individual tissue medians (Step 1, drawn on top of thin line for best dot visibility)
    geom_point(
      data = plot_tissue_pts,
      aes(x = val, y = platform_ranked, colour = tissue_type),
      size = 2.4, alpha = 0.85, shape = 16, inherit.aes = FALSE
    ) +
    geom_text(
      aes(x = 1.03,
          label = sprintf("%.2f (%d %s, n=%d)",
                          .data[[final_col]],
                          n_tissues_benchmarked,
                          ifelse(n_tissues_benchmarked == 1, "tissue", "tissues"),
                          n_samples)),
      hjust = 0, size = 3.0, fontface = "bold", colour = "grey20"
    ) +
    scale_colour_brewer(palette = "Dark2", name = "Tissue Type") +
    scale_x_continuous(limits = c(0, 1.28), breaks = seq(0, 1.0, 0.2)) +
    labs(
      title = paste0("Platform benchmark ranking: ", title_metric),
      subtitle = paste0("Grey vertical stripe = 2-step median (median of tissue-level cross-platform medians).\n",
                        "Colored circles = individual tissue medians. Fair cross-tissue benchmark (", filter_desc, ")."),
      x = paste("2-Step Cross-Platform Median", title_metric),
      y = "Platform (Ranked)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.text.x = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.title = element_text(size = 9.5, face = "bold"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      plot.title = element_text(size = 11.5, face = "bold"),
      plot.subtitle = element_text(size = 8.0, colour = "grey30")
    )

  out_base <- file.path(opt$out_dir, paste0(file_prefix, filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 9.0, height = sz_h, dpi = 300, bg = "white")
  ggsave(paste0(out_base, ".pdf"), g, width = 9.0, height = sz_h)
  message("Saved final summary benchmark ranking plot: ", out_base, ".(png|pdf)")
}

plot_benchmark_ranking("jaccard", "Jaccard Index", "barplot_platform_final_summary_metric_jaccard")
plot_benchmark_ranking("jaccard", "Jaccard Index", "barplot_platform_final_summary_metric")
plot_benchmark_ranking("overlap", "Overlap Coefficient", "barplot_platform_final_summary_metric_overlap")

# Benchmark Ranking Comparison: Median Jaccard vs. Median Overlap per Platform
plot_benchmark_ranking_comparison <- function(file_prefix = "barplot_platform_final_summary_jaccard_vs_overlap") {
  ranked_df <- platform_final_summary %>%
    filter(!is.na(final_summary_jaccard), !is.na(final_summary_overlap)) %>%
    arrange(final_summary_jaccard) %>%
    mutate(platform_ranked = factor(platform, levels = platform))

  if (nrow(ranked_df) == 0) return(invisible())

  sz_h <- max(5.5, 0.38 * nrow(ranked_df) + 2.5)

  g <- ggplot(ranked_df, aes(y = platform_ranked)) +
    geom_vline(xintercept = seq(0, 1, 0.2), colour = "grey90", linewidth = 0.3) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey70", linewidth = 0.4) +
    # Dumbbell segment connecting Jaccard median to Overlap median
    geom_segment(
      aes(x = final_summary_jaccard, xend = final_summary_overlap,
          y = platform_ranked, yend = platform_ranked),
      colour = "grey65", linewidth = 1.0, alpha = 0.7
    ) +
    # Jaccard median point
    geom_point(
      aes(x = final_summary_jaccard, colour = "Jaccard Index"),
      size = 3.0, shape = 16
    ) +
    # Overlap coefficient point
    geom_point(
      aes(x = final_summary_overlap, colour = "Overlap Coefficient"),
      size = 3.0, shape = 16
    ) +
    # Text on the right showing both metrics
    geom_text(
      aes(x = 1.03,
          label = sprintf("J=%.2f, O=%.2f (%d %s)",
                          final_summary_jaccard,
                          final_summary_overlap,
                          n_tissues_benchmarked,
                          ifelse(n_tissues_benchmarked == 1, "tissue", "tissues"))),
      hjust = 0, size = 2.8, fontface = "bold", colour = "grey20"
    ) +
    scale_colour_manual(
      name = "2-Step Median Metric",
      values = c("Jaccard Index" = "#2c7bb6", "Overlap Coefficient" = "#d7191c")
    ) +
    scale_x_continuous(limits = c(0, 1.35), breaks = seq(0, 1.0, 0.2)) +
    labs(
      title = "Platform Benchmark Comparison: Median Jaccard vs. Overlap",
      subtitle = paste0("Platforms ordered by 2-step median Jaccard index (", filter_desc, ").\n",
                        "Segments show the gap between Jaccard (sensitive to set size) and Overlap (size-independent)."),
      x = "2-Step Cross-Platform Median Metric Value",
      y = "Platform (Ranked)"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.text.x = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.title = element_text(size = 9.5, face = "bold"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      plot.title = element_text(size = 11.5, face = "bold"),
      plot.subtitle = element_text(size = 8.0, colour = "grey30")
    )

  out_base <- file.path(opt$out_dir, paste0(file_prefix, filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 9.0, height = sz_h, dpi = 300, bg = "white")
  ggsave(paste0(out_base, ".pdf"), g, width = 9.0, height = sz_h)
  message("Saved Jaccard vs Overlap ranking comparison plot: ", out_base, ".(png|pdf)")

  if (nzchar(filter_tag)) {
    ggsave(file.path(opt$out_dir, paste0(file_prefix, ".png")), g, width = 9.0, height = sz_h, dpi = 300, bg = "white")
    ggsave(file.path(opt$out_dir, paste0(file_prefix, ".pdf")), g, width = 9.0, height = sz_h)
  }
}

plot_benchmark_ranking_comparison("barplot_platform_final_summary_jaccard_vs_overlap")

# Scatter Plot: 2-Step Median Jaccard Index vs. Median Overlap Coefficient
plot_jaccard_vs_overlap <- function(file_prefix = "scatterplot_platform_jaccard_vs_overlap") {
  plot_df <- platform_final_summary %>%
    filter(!is.na(final_summary_jaccard), !is.na(final_summary_overlap))

  if (nrow(plot_df) == 0) {
    message("Notice: No data available for Jaccard vs Overlap scatter plot; skipped.")
    return(invisible())
  }

  r_val <- if (nrow(plot_df) >= 3) {
    tryCatch(cor(plot_df$final_summary_jaccard, plot_df$final_summary_overlap, method = "pearson"),
             error = function(e) NA_real_)
  } else NA_real_
  corr_txt <- if (!is.na(r_val)) sprintf(" (Pearson r = %.2f)", r_val) else ""

  g <- ggplot(plot_df, aes(x = final_summary_jaccard, y = final_summary_overlap)) +
    geom_vline(xintercept = seq(0, 1, 0.2), colour = "grey92", linewidth = 0.3) +
    geom_hline(yintercept = seq(0, 1, 0.2), colour = "grey92", linewidth = 0.3) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey65", linewidth = 0.5) +
    annotate("text", x = 0.82, y = 0.80, label = "y = x (equal gene set size)",
             angle = 45, size = 2.8, colour = "grey50", fontface = "italic") +
    # Platform 2-step median points only
    geom_point(
      shape = 21, size = 3.8, colour = "grey20", fill = "#2c7bb6", stroke = 0.8
    )

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    g <- g + ggrepel::geom_text_repel(
      aes(label = platform),
      size = 3.2, fontface = "bold", colour = "grey15",
      max.overlaps = 30, box.padding = 0.35, point.padding = 0.3
    )
  } else {
    g <- g + geom_text(
      aes(label = platform),
      hjust = -0.15, vjust = -0.3, size = 3.0, fontface = "bold", colour = "grey15"
    )
  }

  g <- g +
    scale_x_continuous(limits = c(0, 1.05), breaks = seq(0, 1.0, 0.2), expand = expansion(mult = c(0.02, 0.05))) +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1.0, 0.2), expand = expansion(mult = c(0.02, 0.05))) +
    coord_equal() +
    labs(
      title = "Platform Gene Content Concordance: Median Jaccard vs. Overlap",
      subtitle = paste0("2-step cross-platform medians across tissues", corr_txt, " (", filter_desc, ").\n",
                        "Points above y = x reflect gene set size asymmetry (smaller panel nested in larger panel)."),
      x = "2-Step Cross-Platform Median Jaccard Index",
      y = "2-Step Cross-Platform Median Overlap Coefficient"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.title = element_text(size = 9.5, face = "bold"),
      panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = 11.5, face = "bold"),
      plot.subtitle = element_text(size = 8.0, colour = "grey30")
    )

  out_base <- file.path(opt$out_dir, paste0(file_prefix, filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 7.5, height = 7.5, dpi = 300, bg = "white")
  ggsave(paste0(out_base, ".pdf"), g, width = 7.5, height = 7.5)
  message("Saved Jaccard vs Overlap scatter plot: ", out_base, ".(png|pdf)")
}

plot_jaccard_vs_overlap("scatterplot_platform_jaccard_vs_overlap")

# Strip Plot showing distribution of sample similarities, ordered strictly by 2-step median
strip_summary <- function(metric_col, title_metric, file_prefix) {
  final_col <- if (metric_col == "jaccard") "final_summary_jaccard" else "final_summary_overlap"
  p_order_2step <- platform_final_summary %>%
    filter(!is.na(.data[[final_col]])) %>%
    arrange(.data[[final_col]]) %>%
    pull(platform)

  d_strip <- all_pairs %>%
    filter(platform_1 != platform_2) %>%
    bind_rows(
      all_pairs %>%
        filter(platform_1 != platform_2) %>%
        rename(p1 = platform_1, p2 = platform_2) %>%
        mutate(platform_1 = p2, platform_2 = p1) %>%
        select(-p1, -p2)
    ) %>%
    filter(platform_1 %in% p_order_2step) %>%
    mutate(
      value = .data[[metric_col]],
      platform_1 = factor(platform_1, levels = p_order_2step)
    )

  n_p <- length(p_order_2step)
  sz_h <- max(5, 0.35 * n_p + 2)

  g <- ggplot(d_strip, aes(x = platform_1, y = value)) +
    geom_boxplot(outlier.shape = NA, fill = "grey92", colour = "grey40", width = 0.5) +
    geom_jitter(aes(colour = tissue_type), width = 0.2, alpha = 0.65, size = 1.4) +
    coord_flip() +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    labs(
      title = paste0("Cross-Platform ", title_metric, " Distribution"),
      subtitle = paste0("Platforms ordered strictly by 2-step hierarchical median across tissues (", filter_desc, ")."),
      x = "Platform (Ranked by 2-Step Median)",
      y = title_metric,
      colour = "Tissue Type"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text = element_text(colour = "black"),
      plot.title = element_text(size = 12, face = "bold"),
      legend.position = "right"
    )

  out_base <- file.path(opt$out_dir, paste0(file_prefix, "_all_tissues", filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 9, height = sz_h, dpi = 300, bg = "white")
  ggsave(paste0(out_base, ".pdf"), g, width = 9, height = sz_h)
}

strip_summary("jaccard", "Jaccard Index", "stripplot_by_platform_jaccard")
strip_summary("overlap_coef", "Overlap Coefficient", "stripplot_by_platform_overlap")

message("\n========================================================")
message("Gene Content Summary Analysis Complete!")
message("Results saved in: ", opt$out_dir)
message("  * Ranking plots: Jaccard, Overlap & Jaccard vs Overlap comparison")
message("  * Scatter plot: Median Jaccard vs Overlap (scatterplot_platform_jaccard_vs_overlap)")
message("  * Strip plots by platform for all tissues")
message("========================================================\n")

