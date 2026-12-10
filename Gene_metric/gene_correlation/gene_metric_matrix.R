#!/usr/bin/env Rscript
# =============================================================================
# Gene-by-gene comparison of CPM-normalized UMIs per um2 of functional surface
# area between platforms, with replicates overlaid in the same panel.
#
# Usage (normally called from submit_gene_metric.sh):
#   Rscript gene_metric_matrix.R --tissue_type "Brain" [options]
#
# Options (all optional except --tissue_type):
#   --base_dir    working folder                       [.]
#   --data_dir    folder with <ID>_gene_summary.csv     [Stats_underTissue_all]
#   --annotation  annotation file; default = annotation_gene_metric.(csv|tsv|txt|xlsx) in base_dir
#   --out_dir     output folder                        [Plots_gene_metric]
#   --tissue_type one value, comma-separated values, or "all"
#   --species     keep only this Species value (e.g. "Mouse", "Human")
#   --mixed_species auto | human | mouse : for samples annotated as "mixed", filter out non-target genes [auto = follows --species]
#   --platforms   comma-separated subset of platforms, also sets the panel order
#   --common      all = genes shared by every selected sample (default, as in the benchmark paper)
#                 pair = genes shared by the two samples of each comparison
#   --cor_scale   log10 | raw : Pearson scale printed on the panels [log10]
#   --area_unit   um2 | mm2 : unit of the surface area used for normalization [um2]
#   --subdivide_spots auto | all | none : subdivide platforms with different spot resolutions [auto]
#   --gene_col    gene column in the sample tables     [gene]
#   --umi_col     total UMI column in the sample tables [times_detected]
#
# Annotation columns: Sample_ID, Platform, Species, Tissue_origin, Tissue_type,
#                     Spots_under_tissue, Spot_size_µm (optional), Spot_sizes_µm² (area of one spot in um2).
# Matrix layout: lower triangle = gene-by-gene scatter between platforms (replicate pairs in different colours),
# diagonal = distribution (density) of the values of each sample of that platform, replicates in different colours,
# upper triangle = Pearson r and median log2FC per replicate pair.
# Functional surface area = Spots_under_tissue x spot area.
# Value per gene = UMIs / total UMIs of the sample x 1e6 (CPM) / functional surface area.
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(tibble); library(ggplot2); library(ggpointdensity)
})
select <- dplyr::select
filter <- dplyr::filter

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
                 out_dir = "Plots_gene_metric", tissue_type = NULL, species = NULL,
                 mixed_species = "auto",
                 platforms = NULL, common = "all", cor_scale = "log10", area_unit = "um2",
                 subdivide_spots = "auto", gene_col = "gene", umi_col = "times_detected",
                 scatter_mode = "representative", auto_heatmap = "TRUE")
opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
if (is.null(opt$tissue_type)) stop("--tissue_type is required (a value, a comma-separated list, or 'all')")
stopifnot(opt$common %in% c("all", "pair"), opt$cor_scale %in% c("log10", "raw", "spearman"),
          opt$area_unit %in% c("um2", "mm2"), opt$subdivide_spots %in% c("auto", "all", "none"),
          opt$scatter_mode %in% c("representative", "overlay", "none"),
          tolower(opt$mixed_species) %in% c("auto", "human", "mouse", "hs", "mm"))
setwd(opt$base_dir)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
split_arg <- function(x) if (is.null(x)) NULL else str_trim(str_split(x, ",")[[1]])
unit_label <- if (opt$area_unit == "um2") "\u00b5m\u00b2" else "mm\u00b2"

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
  x <- str_replace_all(x, "[\u00b5\u03bc]", "u")  # normalize micro / mu to u
  x <- str_replace_all(x, "\u00b2", "2")          # normalize superscript 2 to 2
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

# Identify spot area (Spot_sizes_µm² / Spot_size_µm² / Spot_sizes_um2)
# and optional spot size/diameter (Spot_size_µm / Spot_sizes_µm / Spot_size_um)
col_spot_um2 <- pick("^spot_sizes?_.*(2|sq)$", required = FALSE)
col_spot_um  <- pick("^spot_sizes?_(um|m)$", required = FALSE)

# Fallback: if only a single spot size column was provided in legacy tables
if (is.null(col_spot_um2)) {
  all_spot_cols <- which(str_detect(nn, "^spot_sizes?"))
  if (length(all_spot_cols) == 1) {
    col_spot_um2 <- names(ann_raw)[all_spot_cols]
  } else {
    stop("Cannot identify spot area column (e.g. Spot_sizes_µm² or Spot_size_µm²); found: ",
         paste(names(ann_raw), collapse = ", "))
  }
}

ann <- tibble(
  sample_id   = as.character(ann_raw[[pick("^sample_id$")]]),
  platform    = as.character(ann_raw[[pick("^platform$")]]),
  species     = str_trim(as.character(ann_raw[[pick("^species$")]])),
  tissue_type = as.character(ann_raw[[pick("^tissue_type$")]]),
  spots       = parse_number(as.character(ann_raw[[pick("^spots_under_tissue$")]])),
  spot_um2    = parse_number(as.character(ann_raw[[col_spot_um2]]))
)
if (!is.null(col_spot_um)) {
  ann <- add_column(ann, spot_um = parse_number(as.character(ann_raw[[col_spot_um]])), .before = "spot_um2")
} else {
  ann <- add_column(ann, spot_um = NA_real_, .before = "spot_um2")
}
ann <- ann %>%
  mutate(area_um2 = spots * spot_um2,
         area = if (opt$area_unit == "um2") area_um2 else area_um2 / 1e6,
         platform_orig = platform)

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
if (anyNA(ann$area) || any(ann$area <= 0)) {
  bad <- ann$sample_id[is.na(ann$area) | ann$area <= 0]
  stop("Missing or non-positive surface area for: ", paste(bad, collapse = ", "))
}

# ---- sample tables on disk --------------------------------------------------
files <- list.files(opt$data_dir, pattern = "gene_summary\\.csv$", full.names = TRUE)
file_tbl <- tibble(file = files,
                   sample_id = str_remove(basename(files), "_?gene_summary\\.csv$"))
miss_file <- setdiff(ann$sample_id, file_tbl$sample_id)
miss_ann  <- setdiff(file_tbl$sample_id, ann$sample_id)
if (length(miss_file)) message("In annotation but no table found: ", paste(miss_file, collapse = ", "))
if (length(miss_ann))  message("Table found but not in annotation (ignored): ", paste(miss_ann, collapse = ", "))
ann <- inner_join(ann, file_tbl, by = "sample_id")

# ---- selected tissue types --------------------------------------------------
tissues <- if (tolower(opt$tissue_type) == "all") sort(unique(ann$tissue_type)) else split_arg(opt$tissue_type)

okabe <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000")

ens_cache  <- new.env(parent = emptyenv())
cache_file <- "ensembl_gene_cache_biomart.rds"
cache_meta <- new.env(parent = emptyenv())
cache_meta$loaded  <- FALSE
cache_meta$status  <- "not_needed"
cache_meta$entries <- 0L
cache_meta$details <- ""

load_ensembl_cache <- function() {
  if (cache_meta$loaded) return(invisible())
  cache_meta$loaded <- TRUE
  if (!file.exists(cache_file)) {
    cache_meta$status  <- "missing"
    cache_meta$details <- paste("File not found in", getwd())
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
    cache_meta$status  <- "loaded"
    cache_meta$entries <- sum(keep)
    cache_meta$details <- ""
  }, error = function(e) {
    cache_meta$status  <- "load_error"
    cache_meta$details <- e$message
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
  resolved       <- vapply(needed, is_resolved, logical(1))
  failed_ids     <- needed[!resolved]
  n_resolved_tot <- sum(resolved)
  n_failed       <- length(failed_ids)
  pct_failed     <- if (length(needed) > 0) (n_failed / length(needed)) * 100 else 0

  lbl_prefix <- if (nzchar(label)) paste0(label, ": ") else ""
  message(sprintf("    [Cache] %s%d / %d Ensembl IDs resolved from cache (%d unmapped, %.1f%% unmapped)",
                  lbl_prefix, n_resolved_tot, length(needed), n_failed, pct_failed))

  symbols <- vapply(clean_ids, function(id) {
    if (is_resolved(id)) ens_cache[[id]] else toupper(id)
  }, character(1), USE.NAMES = FALSE)

  list(
    symbols = symbols,
    stats = tibble(
      n_unique_ensembl_ids = length(needed),
      n_resolved           = n_resolved_tot,
      n_failed             = n_failed,
      pct_failed           = round(pct_failed, 2)
    ),
    failed_ids = failed_ids
  )
}

write_biomart_log_files <- function(counts_df, unmapped_df, log_file, counts_csv, unmapped_csv, tissue_label = "all") {
  write_csv(counts_df, counts_csv)
  write_csv(unmapped_df, unmapped_csv)

  cache_df <- tibble(
    cache_file     = cache_file,
    status         = cache_meta$status,
    cached_entries = cache_meta$entries,
    details        = cache_meta$details
  )

  tot_ens  <- sum(counts_df$n_unique_ensembl_ids, na.rm = TRUE)
  tot_res  <- sum(counts_df$n_resolved, na.rm = TRUE)
  tot_fail <- sum(counts_df$n_failed, na.rm = TRUE)
  pct_fail <- if (tot_ens > 0) round((tot_fail / tot_ens) * 100, 2) else 0

  old_w <- getOption("width")
  log_lines <- tryCatch({
    options(width = 1000)
    c(
      "================================================================================",
      "Ensembl-to-Symbol Cache Annotation Coverage Log",
      "================================================================================",
      paste0("Timestamp:         ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste0("R version:         ", R.version.string),
      paste0("Annotation cache:  ", cache_file),
      paste0("Tissue scope:      ", tissue_label),
      paste0("Total samples:     ", nrow(counts_df)),
      paste0("Ensembl IDs total: ", tot_ens, " | Resolved: ", tot_res,
             " | Unmapped: ", tot_fail, " (", pct_fail, "%)"),
      "",
      "--- 1. Annotation Cache Status ---",
      capture.output(print(as.data.frame(cache_df), row.names = FALSE, right = FALSE)),
      "",
      "--- 2. Per-Sample Annotation & Unmapped ID Counts ---",
      capture.output(print(as.data.frame(counts_df), row.names = FALSE, right = FALSE)),
      "",
      paste0("Unmapped IDs table: ", unmapped_csv, " (", nrow(unmapped_df), " rows)"),
      "================================================================================"
    )
  }, finally = options(width = old_w))
  write_lines(log_lines, log_file)
  message("Saved annotation log: ", log_file)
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

read_sample <- function(f, area, sp = NULL) {
  d <- read_csv(f, show_col_types = FALSE)
  if (!all(c(opt$gene_col, opt$umi_col) %in% names(d)))
    stop("Columns ", opt$gene_col, " / ", opt$umi_col, " not found in ", f)

  raw_genes <- as.character(d[[opt$gene_col]])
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

      keep_mask <- if (any(is_human_pfx)) {
        is_human_pfx
      } else if (any(is_ens_human)) {
        is_ens_human
      } else {
        !is_mouse_pfx & !is_ens_mouse
      }

      n_dropped <- sum(!keep_mask)
      message("  Mixed-species sample ", basename(f), ": filtered out ", n_dropped,
              " non-human genes; retained ", sum(keep_mask), " human genes.")

      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- raw_genes[keep_mask]
      # Strip human prefix so genes match standard symbols across platforms
      raw_genes <- sub("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", "", raw_genes, ignore.case = TRUE)
      d[[opt$gene_col]] <- raw_genes
    } else if (target_sp %in% c("mouse", "mm", "mus musculus")) {
      is_mouse_pfx <- grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE)
      is_human_pfx <- grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE)
      is_ens_mouse <- grepl("^ENSMUSG\\d+", raw_genes, ignore.case = TRUE)
      is_ens_human <- grepl("^ENSG\\d+", raw_genes, ignore.case = TRUE)

      keep_mask <- if (any(is_mouse_pfx)) {
        is_mouse_pfx
      } else if (any(is_ens_mouse)) {
        is_ens_mouse
      } else {
        !is_human_pfx & !is_ens_human
      }

      n_dropped <- sum(!keep_mask)
      message("  Mixed-species sample ", basename(f), ": filtered out ", n_dropped,
              " non-mouse genes; retained ", sum(keep_mask), " mouse genes.")

      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- raw_genes[keep_mask]
      # Strip mouse prefix so genes match standard symbols across platforms
      raw_genes <- sub("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", "", raw_genes, ignore.case = TRUE)
      d[[opt$gene_col]] <- raw_genes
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

  id_mode <- "symbol_column"
  conv_stats <- tibble(
    n_unique_ensembl_ids = 0L,
    n_resolved           = 0L,
    n_failed             = 0L,
    pct_failed           = 0
  )
  failed_ids_vec <- character(0)

  # If gene column has Ensembl IDs, check if an existing symbol column is already present in the table
  if (is_ensembl) {
    sym_cols <- c("gene_name", "gene_symbol", "symbol", "mgi_symbol", "external_gene_name")
    found_sym_col <- names(d)[tolower(names(d)) %in% sym_cols]
    if (length(found_sym_col) > 0) {
      cand <- as.character(d[[found_sym_col[1]]])
      if (mean(!grepl("^ENS(MUS)?G\\d+", cand, ignore.case = TRUE), na.rm = TRUE) > 0.5) {
        message("  Found existing symbol column '", found_sym_col[1], "' in ", basename(f), "; using it directly.")
        raw_genes <- cand
        is_ensembl <- FALSE
        id_mode <- "inline_symbol_column"
      }
    }
  }

  if (is_ensembl) {
    message("  Converting Ensembl IDs to gene symbols in ", basename(f))
    conv_res <- convert_ensembl_ids(clean_genes, label = basename(f))
    genes <- format_gene_symbols(conv_res$symbols, sample_sp_key)
    conv_stats <- conv_res$stats
    failed_ids_vec <- conv_res$failed_ids
    id_mode <- "biomart_cache"
  } else {
    genes <- format_gene_symbols(raw_genes, sample_sp_key)
  }

  expr_df <- d %>% mutate(gene = genes, umis = as.numeric(.data[[opt$umi_col]])) %>%
    filter(!is.na(gene), gene != "", !is.na(umis), umis > 0) %>%
    group_by(gene) %>% summarise(umis = sum(umis), .groups = "drop") %>%
    mutate(cpm = umis / sum(umis) * 1e6, value = cpm / area)

  attr(expr_df, "annot_log") <- conv_stats %>%
    mutate(file = basename(f), id_mode = id_mode, n_nonzero_genes = nrow(expr_df))
  attr(expr_df, "failed_df") <- if (length(failed_ids_vec) > 0) {
    expr_df %>%
      filter(gene %in% toupper(failed_ids_vec)) %>%
      transmute(ensembl_id = gene, umis = umis) %>%
      full_join(tibble(ensembl_id = toupper(failed_ids_vec)), by = "ensembl_id") %>%
      mutate(umis = replace_na(umis, 0))
  } else {
    tibble(ensembl_id = character(0), umis = numeric(0))
  }
  expr_df
}

run_tissue <- function(tt) {
  message("== Tissue type: ", tt)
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
  if (n_distinct(sel$species) > 1)
    message("WARNING: Multiple species detected in selection (", paste(unique(sel$species), collapse = ", "),
            "). Please use --species; gene names will not overlap across species.")
  P <- if (!is.null(opt$platforms)) {
    req_p <- split_arg(opt$platforms)
    p_matched <- unlist(lapply(req_p, function(p) {
      unique(sel$platform[sel$platform == p | sel$platform_orig == p])
    }))
    unique(p_matched)
  } else {
    sort(unique(sel$platform))
  }
  if (length(P) < 1 || nrow(sel) < 2) { message("Fewer than 2 samples, skipped"); return(invisible()) }
  sel <- sel %>% mutate(platform = factor(platform, levels = P)) %>% arrange(platform, sample_id) %>%
    mutate(platform = as.character(platform))

  dat <- pmap(list(sel$file, sel$area, sel$species), function(f, a, sp) read_sample(f, a, sp))
  names(dat) <- sel$sample_id

  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")
  annot_counts_df <- map2_dfr(dat, seq_len(nrow(sel)), function(df_x, idx) {
    attr(df_x, "annot_log") %>%
      mutate(tissue_type = tt, sample_id = sel$sample_id[idx], platform = sel$platform[idx]) %>%
      select(tissue_type, sample_id, platform, file, id_mode, n_nonzero_genes,
             n_unique_ensembl_ids, n_resolved, n_failed, pct_failed)
  })
  unmapped_df <- map2_dfr(dat, seq_len(nrow(sel)), function(df_x, idx) {
    fd <- attr(df_x, "failed_df")
    if (nrow(fd) == 0) return(NULL)
    fd %>%
      mutate(tissue_type = tt, sample_id = sel$sample_id[idx], platform = sel$platform[idx]) %>%
      select(tissue_type, sample_id, platform, ensembl_id, umis)
  })
  if (nrow(unmapped_df) == 0) {
    unmapped_df <- tibble(tissue_type = character(0), sample_id = character(0),
                          platform = character(0), ensembl_id = character(0), umis = numeric(0))
  }
  write_biomart_log_files(
    counts_df    = annot_counts_df,
    unmapped_df  = unmapped_df,
    log_file     = file.path(opt$out_dir, paste0("biomart_annotation_log_", safe, ".log")),
    counts_csv   = file.path(opt$out_dir, paste0("biomart_annotation_counts_", safe, ".csv")),
    unmapped_csv = file.path(opt$out_dir, paste0("biomart_unmapped_ids_", safe, ".csv")),
    tissue_label = tt
  )

  # Detect and drop samples with cross-species gene prefix mismatch (e.g. unhandled cross-species prefixes)
  if (!is.null(opt$species)) {
    req_sp <- tolower(str_trim(opt$species))
    if (req_sp %in% c("mouse", "mus musculus", "mm")) {
      is_hg19 <- vapply(dat, function(x) mean(grepl("^HG19_", x$gene, ignore.case = TRUE)) > 0.1, logical(1))
      if (any(is_hg19)) {
        drop_ids <- names(dat)[is_hg19]
        message("  Notice: Dropping ", length(drop_ids), " sample(s) containing human (HG19_*) genes despite mouse run: ",
                paste(drop_ids, collapse = ", "))
        sel <- sel %>% filter(!sample_id %in% drop_ids)
        dat <- dat[!names(dat) %in% drop_ids]
        P <- intersect(P, unique(sel$platform))
      }
    } else if (req_sp %in% c("human", "homo sapiens", "hs")) {
      is_mm10 <- vapply(dat, function(x) mean(grepl("^MM10_", x$gene, ignore.case = TRUE)) > 0.1, logical(1))
      if (any(is_mm10)) {
        drop_ids <- names(dat)[is_mm10]
        message("  Notice: Dropping ", length(drop_ids), " sample(s) containing mouse (MM10_*) genes despite human run: ",
                paste(drop_ids, collapse = ", "))
        sel <- sel %>% filter(!sample_id %in% drop_ids)
        dat <- dat[!names(dat) %in% drop_ids]
        P <- intersect(P, unique(sel$platform))
      }
    }
  }

  summ <- sel %>% mutate(n_genes = map_int(dat, nrow), total_umis = map_dbl(dat, ~ sum(.x$umis))) %>%
    dplyr::select(sample_id, platform, any_of("platform_orig"), species, tissue_type, spots, any_of("spot_um"), spot_um2, area_um2, n_genes, total_umis)
  common_genes <- Reduce(intersect, map(dat, "gene"))
  message("Samples: ", nrow(sel), " | platforms: ", length(P), " | genes in every sample: ", length(common_genes))
  if (opt$common == "all") {
    if (length(common_genes) < 3) {
      if (is.null(opt$species) && n_distinct(sel$species) > 1) {
        message("\n  Notice: The tissue '", tt, "' contains multiple species in selection (",
                paste(unique(sel$species), collapse = ", "),
                ").\n  Consider running with --species Mouse or --species Human to analyze each species cohort separately.\n")
      }
      # Detailed diagnostics to pinpoint exactly which samples cause zero intersection
      freq <- table(unlist(map(dat, function(x) unique(x$gene))))
      high_freq_genes <- names(freq)[freq >= max(1, length(dat) * 0.8)]

      sample_report <- map_dfr(names(dat), function(id) {
        gs <- unique(dat[[id]]$gene)
        tibble(
          sample_id = id,
          platform = sel$platform[sel$sample_id == id][1],
          n_genes = length(gs),
          shared_with_majority = sum(gs %in% high_freq_genes),
          example_genes = paste(head(gs, 4), collapse = ", ")
        )
      })

      zero_samples <- sample_report %>% filter(shared_with_majority == 0)
      if (nrow(zero_samples) > 0) {
        message("\n*** Outlier samples with 0 overlap with the 80% majority gene pool ***")
        for (i in seq_len(nrow(zero_samples))) {
          message(sprintf("  * %s (%s): %d genes | Examples: %s",
                          zero_samples$sample_id[i], zero_samples$platform[i],
                          zero_samples$n_genes[i], zero_samples$example_genes[i]))
        }
      }

      low_gene_samples <- sample_report %>% filter(n_genes < 100)
      if (nrow(low_gene_samples) > 0) {
        message("\n*** Samples with very few detected genes (< 100) ***")
        for (i in seq_len(nrow(low_gene_samples))) {
          message(sprintf("  * %s (%s): %d genes",
                          low_gene_samples$sample_id[i], low_gene_samples$platform[i], low_gene_samples$n_genes[i]))
        }
      }

      stop("Only ", length(common_genes), " common genes shared across all ", nrow(sel),
           " samples. Please run with --common pair or filter platforms with --platforms.")
    }
    dat <- map(dat, ~ filter(.x, gene %in% common_genes))
  }
  plat_of <- setNames(sel$platform, sel$sample_id)

  # ordered sample pairs: different platforms in both directions, same platform once
  ids <- sel$sample_id
  pairs <- expand_grid(sy = ids, sx = ids) %>% filter(sy != sx) %>%
    filter(plat_of[sy] != plat_of[sx] | sy < sx)

  one_pair <- function(sy, sx) {
    j <- inner_join(dat[[sx]][, c("gene", "value")], dat[[sy]][, c("gene", "value")],
                    by = "gene", suffix = c("_x", "_y")) %>% filter(value_x > 0, value_y > 0)
    if (nrow(j) < 3) return(NULL)
    lfc <- log2(j$value_x / j$value_y)
    list(
      stats = tibble(tissue_type = tt, platform_y = plat_of[[sy]], sample_y = sy,
                     platform_x = plat_of[[sx]], sample_x = sx, n_genes = nrow(j),
                     pearson_raw = cor(j$value_x, j$value_y),
                     pearson_log10 = cor(log10(j$value_x), log10(j$value_y)),
                     spearman = cor(j$value_x, j$value_y, method = "spearman"),
                     median_log2FC_x_over_y = median(lfc), IQR_log2FC = IQR(lfc)),
      pts = j %>% mutate(sample_y = sy, sample_x = sx))
  }
  res <- map2(pairs$sy, pairs$sx, one_pair) %>% compact()
  if (length(res) == 0) {
    message("No sample pairs had >= 3 common genes with non-zero expression. Skipped tissue ", tt)
    return(invisible())
  }
  stats <- map_dfr(res, "stats")
  pts   <- map_dfr(res, "pts")

  stats <- stats %>% mutate(row_i = match(platform_y, P), col_j = match(platform_x, P)) %>%
    arrange(row_i, col_j, sample_y, sample_x) %>%
    group_by(row_i, col_j) %>% mutate(pair_k = row_number()) %>% ungroup()
  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")
  write_csv(dplyr::select(stats, -row_i, -col_j, -pair_k), file.path(opt$out_dir, paste0("pairwise_stats_", safe, ".csv")))
  write_csv(summ, file.path(opt$out_dir, paste0("sample_summary_", safe, ".csv")))

  # Platform summary table: median correlation with other platforms for each platform in this tissue
  s_cross <- stats %>%
    filter(platform_y != platform_x) %>%
    bind_rows(stats %>% filter(platform_y != platform_x) %>%
                transmute(tissue_type, platform_y = platform_x, sample_y = sample_x,
                          platform_x = platform_y, sample_x = sample_y,
                          pearson_log10, spearman = if ("spearman" %in% names(stats)) spearman else NA_real_,
                          pearson_raw, median_log2FC_x_over_y = -median_log2FC_x_over_y, IQR_log2FC)) %>%
    distinct(sample_y, sample_x, .keep_all = TRUE) %>%
    group_by(platform = platform_y) %>%
    summarise(
      median_cor_with_other_platforms_log10    = median(pearson_log10, na.rm = TRUE),
      iqr_cor_with_other_platforms_log10       = IQR(pearson_log10, na.rm = TRUE),
      median_cor_with_other_platforms_spearman = if ("spearman" %in% names(stats)) median(spearman, na.rm = TRUE) else NA_real_,
      median_cor_with_other_platforms_raw      = median(pearson_raw, na.rm = TRUE),
      median_log2FC_vs_others                  = median(median_log2FC_x_over_y, na.rm = TRUE),
      n_partner_platforms                      = n_distinct(platform_x),
      k_cross_platform_pairs                   = n(),
      .groups                                  = "drop"
    )

  s_within <- stats %>%
    filter(platform_y == platform_x) %>%
    group_by(platform = platform_y) %>%
    summarise(
      replicate_concordance_median_log10    = median(pearson_log10, na.rm = TRUE),
      replicate_concordance_median_spearman = if ("spearman" %in% names(stats)) median(spearman, na.rm = TRUE) else NA_real_,
      k_replicate_pairs                     = n(),
      .groups                               = "drop"
    )

  plat_summary <- summ %>%
    count(platform, name = "n_samples") %>%
    left_join(s_cross, by = "platform") %>%
    left_join(s_within, by = "platform") %>%
    mutate(tissue_type = tt) %>%
    arrange(desc(median_cor_with_other_platforms_log10))

  write_csv(plat_summary, file.path(opt$out_dir, paste0("platform_summary_", safe, ".csv")))
  write_csv(plat_summary, file.path(opt$out_dir, paste0("platform_correlation_summary_", safe, ".csv")))
  message("Saved pairwise stats, sample summary, and platform summary table for ", tt, " to ", opt$out_dir)

  # ---- plot data ------------------------------------------------------------
  allv <- unlist(map(dat, "value"))
  rng <- range(allv[allv > 0]); lim <- c(10^floor(log10(rng[1])), 10^ceiling(log10(rng[2])))
  brk <- 10^seq(log10(lim[1]), log10(lim[2]))
  span <- log10(lim[2]) - log10(lim[1])
  cor_col <- switch(opt$cor_scale,
    "log10"    = "pearson_log10",
    "spearman" = "spearman",
    "raw"      = "pearson_raw"
  )

  # --- 1. Representative Pair Scatter & MA Plots (Recommended for review) ---
  if (opt$scatter_mode == "representative") {
    message("Generating representative scatter and MA plots (pair with median correlation per platform pair)...")

    # Select representative replicate pair closest to median correlation for each platform pair
    rep_off <- stats %>%
      filter(row_i > col_j) %>%
      group_by(platform_y, platform_x) %>%
      mutate(
        k_pairs = n(),
        med_r = median(.data[[cor_col]], na.rm = TRUE),
        diff_med = abs(.data[[cor_col]] - med_r)
      ) %>%
      arrange(diff_med) %>%
      slice(1) %>%
      ungroup()

    # Also for within-platform replicate pairs
    rep_diag <- stats %>%
      filter(row_i == col_j) %>%
      group_by(platform_y) %>%
      mutate(
        k_pairs = n(),
        med_r = median(.data[[cor_col]], na.rm = TRUE),
        diff_med = abs(.data[[cor_col]] - med_r)
      ) %>%
      arrange(diff_med) %>%
      slice(1) %>%
      ungroup()

    rep_all <- bind_rows(rep_off, rep_diag)

    if (nrow(rep_all) > 0) {
      rep_pts <- pts %>%
        inner_join(
          rep_all %>% select(sample_y, sample_x, platform_y, platform_x, k_pairs, med_r, median_log2FC_x_over_y, IQR_log2FC),
          by = c("sample_y", "sample_x")
        ) %>%
        mutate(
          A = (log10(value_x) + log10(value_y)) / 2,
          M = log2(value_x / value_y),
          pair_title = if_else(
            platform_y == platform_x,
            paste0(platform_y, " (replicates)"),
            paste0(platform_y, " vs ", platform_x)
          ),
          pair_sub = sprintf("%s vs %s | r = %.2f (k = %d)", sample_y, sample_x, med_r, k_pairs),
          panel_lbl = paste0(pair_title, "\n", pair_sub)
        )

      n_panels <- n_distinct(rep_pts$panel_lbl)
      ncol_p <- min(6, ceiling(sqrt(n_panels)))
      nrow_p <- ceiling(n_panels / ncol_p)
      rep_w <- max(8, 2.4 * ncol_p + 1.5)
      rep_h <- max(7, 2.4 * nrow_p + 1.5)

      # 1A. Representative Scatter Plots
      p_rep_scatter <- ggplot(rep_pts, aes(x = value_x, y = value_y)) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
        geom_pointdensity(size = 0.35, alpha = 0.5) +
        scale_color_viridis_c(option = "inferno", name = "Density") +
        scale_x_log10(limits = lim, labels = scales::label_log()) +
        scale_y_log10(limits = lim, labels = scales::label_log()) +
        coord_fixed() +
        facet_wrap(~ panel_lbl, scales = "fixed", ncol = ncol_p) +
        labs(
          title = paste0("Representative Gene Expression Scatter Plots: ", tt),
          subtitle = paste0("Representative replicate pair (median correlation) per platform comparison on log10 CPM/", unit_label, ".\n",
                            "Dashed line = y = x. Point coloring shows 2D local density (geom_pointdensity)."),
          x = paste0("CPM/", unit_label, " (Platform X)"),
          y = paste0("CPM/", unit_label, " (Platform Y)")
        ) +
        theme_bw(base_size = 8) +
        theme(
          strip.background = element_rect(fill = "grey92", colour = "grey50"),
          strip.text = element_text(size = 6.5, lineheight = 0.85, face = "bold"),
          panel.grid.minor = element_blank(),
          legend.position = "right"
        )

      out_scat <- file.path(opt$out_dir, paste0("representative_scatter_", safe))
      ggsave(paste0(out_scat, ".png"), p_rep_scatter, width = rep_w, height = rep_h, dpi = 300, limitsize = FALSE)
      ggsave(paste0(out_scat, ".pdf"), p_rep_scatter, width = rep_w, height = rep_h, limitsize = FALSE)
      message("Saved representative scatter plots: ", out_scat, ".(png|pdf)")

      # 1B. Representative MA Plots (Fold-change vs Average expression)
      ma_lim_m <- max(4, ceiling(max(abs(rep_pts$M), na.rm = TRUE)))
      ma_hline_data <- rep_all %>%
        mutate(
          pair_title = if_else(
            platform_y == platform_x,
            paste0(platform_y, " (replicates)"),
            paste0(platform_y, " vs ", platform_x)
          ),
          pair_sub = sprintf("%s vs %s | r = %.2f (k = %d)", sample_y, sample_x, med_r, k_pairs),
          panel_lbl = paste0(pair_title, "\n", pair_sub)
        )

      p_rep_ma <- ggplot(rep_pts, aes(x = A, y = M)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
        geom_pointdensity(size = 0.35, alpha = 0.5) +
        scale_color_viridis_c(option = "inferno", name = "Density") +
        geom_hline(data = ma_hline_data, aes(yintercept = median_log2FC_x_over_y), colour = "red", linetype = "solid", linewidth = 0.4) +
        coord_cartesian(ylim = c(-ma_lim_m, ma_lim_m)) +
        facet_wrap(~ panel_lbl, scales = "fixed", ncol = ncol_p) +
        labs(
          title = paste0("Representative MA Plots (log2FC vs Mean Expression): ", tt),
          subtitle = paste0("A = 0.5 * (log10(X) + log10(Y)), M = log2(X / Y). Dashed line = M = 0 (no difference).\n",
                            "Red solid line = median log2FC. Point coloring shows 2D local density (geom_pointdensity)."),
          x = "Mean log10 CPM/area (A)",
          y = "log2 Fold-Change (M = X / Y)"
        ) +
        theme_bw(base_size = 8) +
        theme(
          strip.background = element_rect(fill = "grey92", colour = "grey50"),
          strip.text = element_text(size = 6.5, lineheight = 0.85, face = "bold"),
          panel.grid.minor = element_blank(),
          legend.position = "right"
        )

      out_ma <- file.path(opt$out_dir, paste0("representative_MA_", safe))
      ggsave(paste0(out_ma, ".png"), p_rep_ma, width = rep_w, height = rep_h, dpi = 300, limitsize = FALSE)
      ggsave(paste0(out_ma, ".pdf"), p_rep_ma, width = rep_w, height = rep_h, limitsize = FALSE)
      message("Saved representative MA plots: ", out_ma, ".(png|pdf)")
    }
  }

  # --- 2. Legacy Full Matrix Overlay Plot (Optional) ---
  if (opt$scatter_mode == "overlay") {
    message("Generating legacy multi-replicate overlay matrix...")
    sel <- sel %>% group_by(platform) %>% mutate(rep_k = row_number()) %>% ungroup()
    off <- stats %>% filter(row_i != col_j)
    npair <- max(c(1, off$pair_k)); nrep <- max(sel$rep_k)
    pair_levels <- paste("Replicate pair", seq_len(npair)); rep_levels <- paste("Replicate", seq_len(nrep))
    pal <- c(setNames(rep_len(okabe, npair), pair_levels), setNames(rep_len(okabe, nrep), rep_levels))
    panel_fac <- function(d) mutate(d, row_platform = factor(P[row_i], levels = P), col_platform = factor(P[col_j], levels = P))

    pts_overlay <- pts %>% left_join(dplyr::select(stats, sample_y, sample_x, row_i, col_j, pair_k), by = c("sample_y", "sample_x")) %>%
      filter(row_i > col_j) %>% panel_fac() %>%
      mutate(pair_lab = factor(paste("Replicate pair", pair_k), levels = pair_levels))
    grid_lower <- pts_overlay %>% distinct(row_platform, col_platform) %>% mutate(x0 = lim[1], x1 = lim[2])

    txt <- off %>% filter(row_i < col_j) %>% panel_fac() %>%
      mutate(pair_lab = factor(paste("Replicate pair", pair_k), levels = pair_levels),
             tx = 10^(log10(lim[1]) + 0.05 * span),
             ty = 10^(log10(lim[2]) - (0.07 + 0.16 * (pair_k - 1)) * span),
             lab = sprintf("%s | %s\nr = %.2f, log2FC = %.2f", sample_y, sample_x, .data[[cor_col]], median_log2FC_x_over_y))

    dens <- map_dfr(sel$sample_id, function(id) {
      d <- density(log10(dat[[id]]$value), n = 256, cut = 0)
      tibble(sample_id = id, lx = d$x, dy = d$y)
    }) %>% left_join(dplyr::select(sel, sample_id, platform, rep_k), by = "sample_id") %>%
      group_by(platform) %>% mutate(h = dy / max(dy)) %>% ungroup() %>%
      mutate(x = 10^lx, ymin = lim[1], ymax = 10^(log10(lim[1]) + 0.85 * h * span),
             row_platform = factor(platform, levels = P), col_platform = factor(platform, levels = P),
             rep_lab = factor(paste("Replicate", rep_k), levels = rep_levels))

    dtxt <- stats %>% filter(row_i == col_j) %>% panel_fac() %>%
      mutate(tx = 10^(log10(lim[1]) + 0.05 * span),
             ty = 10^(log10(lim[2]) - (0.07 + 0.16 * (pair_k - 1)) * span),
             lab = sprintf("%s | %s\nr = %.2f, log2FC = %.2f", sample_y, sample_x, .data[[cor_col]], median_log2FC_x_over_y))
    grid <- expand_grid(row_platform = factor(P, levels = P), col_platform = factor(P, levels = P))

    p <- ggplot() +
      geom_blank(data = mutate(grid, x = lim[1], y = lim[1]), aes(x, y)) +
      geom_segment(data = grid_lower, aes(x = x0, xend = x1, y = x0, yend = x1),
                   linetype = "longdash", linewidth = 0.3) +
      geom_pointdensity(data = pts_overlay, aes(value_x, value_y, colour = pair_lab), size = 0.25, alpha = 0.35) +
      geom_ribbon(data = dens, aes(x = x, ymin = ymin, ymax = ymax, fill = rep_lab, colour = rep_lab),
                  alpha = 0.3, linewidth = 0.4) +
      geom_text(data = txt, aes(tx, ty, label = lab, colour = pair_lab), hjust = 0, vjust = 1,
                size = 1.9, lineheight = 0.9, show.legend = FALSE) +
      geom_text(data = dtxt, aes(tx, ty, label = lab), colour = "grey30", hjust = 0, vjust = 1,
                size = 1.7, lineheight = 0.9) +
      scale_x_log10(limits = lim, breaks = brk, labels = scales::label_log()) +
      scale_y_log10(limits = lim, breaks = brk, labels = scales::label_log()) +
      scale_colour_manual(values = pal, guide = "none") +
      scale_fill_manual(values = pal, guide = "none") +
      facet_grid(row_platform ~ col_platform, switch = "y") +
      labs(title = paste0("Gene-by-gene comparison, ", tt),
           subtitle = str_wrap(paste0("CPM-normalized UMIs per ", unit_label, " of functional surface area. Columns = x-axis platform, rows = y-axis platform. ",
                             "Diagonal: sample density scaled to panel height with replicate agreement."), width = 100),
           x = paste0("CPM-normalized UMIs/", unit_label, " (column platform)"),
           y = paste0("CPM-normalized UMIs/", unit_label, " (row platform)")) +
      theme_bw(base_size = 8) +
      theme(strip.background = element_rect(fill = "grey90", colour = "black"),
            strip.text = element_text(size = 7), panel.grid.minor = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none",
            plot.subtitle = element_text(size = 6))
    w <- max(5, 2.4 * length(P) + 1); h <- max(5, 2.4 * length(P) + 1)
    ggsave(file.path(opt$out_dir, paste0("gene_matrix_", safe, ".png")), p, width = w, height = h, dpi = 300)
    ggsave(file.path(opt$out_dir, paste0("gene_matrix_", safe, ".pdf")), p, width = w, height = h)
  }

  # --- 3. Automatic Invocation of heatmap_gene_metric.R ---
  if (as.logical(opt$auto_heatmap)) {
    script_dir <- tryCatch({
      c_args <- commandArgs(trailingOnly = FALSE)
      f_arg <- grep("^--file=", c_args, value = TRUE)
      if (length(f_arg) > 0) dirname(sub("^--file=", "", f_arg[1])) else "."
    }, error = function(e) ".")

    script_candidates <- c(
      file.path(opt$base_dir, "Scripts", "heatmap_gene_metric.R"),
      file.path("Scripts", "heatmap_gene_metric.R"),
      file.path(script_dir, "heatmap_gene_metric.R"),
      "heatmap_gene_metric.R"
    )
    hm_script <- script_candidates[file.exists(script_candidates)][1]
    if (!is.na(hm_script) && file.exists(hm_script)) {
      message("\n== Triggering heatmap_gene_metric.R automatically ==")
      stats_csv <- file.path(opt$out_dir, paste0("pairwise_stats_", safe, ".csv"))
      summ_csv  <- file.path(opt$out_dir, paste0("sample_summary_", safe, ".csv"))
      hm_args <- c(
        hm_script,
        "--input", stats_csv,
        "--sample_summary", summ_csv,
        "--out_dir", file.path(opt$out_dir, "Heatmaps"),
        "--tissue", shQuote(tt)
      )
      tryCatch({
        system2("Rscript", hm_args)
      }, error = function(e) {
        message("Notice: auto-run of heatmap script failed (", e$message, "). You can run heatmap_gene_metric.R manually.")
      })
    }
  }

  message("Wrote all outputs for ", tt, " to ", opt$out_dir)
  invisible(stats)
}

walk(tissues, run_tissue)
