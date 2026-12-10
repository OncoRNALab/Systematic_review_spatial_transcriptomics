#!/usr/bin/env Rscript
# =============================================================================
# Cross-Tissue Platform Summary & Gene Metric Benchmark
#
# Computes CPM-normalized UMIs per um2 functional area gene metrics, calculates
# cross-platform correlations across all specified tissue types into ONE combined
# pairwise_stats summary file, and constructs hierarchical summary heatmaps.
#
# Methodology for fair cross-tissue platform comparison:
#   1. Calculate pairwise sample correlations & fold-changes within each tissue type
#      across shared genes (CPM/area normalized).
#   2. Within each tissue type, calculate the median correlation per platform pair.
#   3. Across tissue types, calculate the median of these tissue-level medians for
#      each platform pair to build the global cross-tissue platform matrix.
#   4. For each platform, compute its median cross-platform correlation in each tissue,
#      and then take the median across all evaluated tissues to establish ONE final
#      summary benchmark metric per platform, enabling robust inclusion of platforms
#      tested on different tissue subsets.
#
# Usage (normally called via submit_gene_metric_summary.sh):
#   Rscript gene_metric_matrix_summary.R [options]
#
# Options:
#   --base_dir        working folder                           [.]
#   --data_dir        folder with <ID>_gene_summary.csv         [Stats_underTissue_all]
#   --annotation      annotation file                          [auto: annotation_gene_metric.*]
#   --out_dir         output folder                            [Plots_gene_metric_summary]
#   --tissue_type     one value, comma-separated, or "all"     [all]
#   --species         keep only this Species value (e.g. Mouse, Human) [NULL]
#   --mixed_species   auto | human | mouse : target for mixed samples [auto]
#   --platforms       comma-separated subset of platforms      [NULL]
#   --common          all | pair                               [all]
#   --cor_scale       log10 | raw | spearman                   [log10]
#   --cor_metric      both | log10 | spearman | raw            [both]
#   --area_unit       um2 | mm2                                [um2]
#   --subdivide_spots auto | all | none                        [auto]
#   --scatter_mode    representative | none | overlay          [representative]
#   --cluster         TRUE | FALSE                             [TRUE]
#   --tile_text_style full | compact                           [full]
#   --gene_col        gene column in sample tables             [gene]
#   --umi_col         total UMI column in sample tables        [times_detected]
# =============================================================================

options(bitmapType = "cairo")

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(tibble); library(ggplot2); library(scales)
  if (requireNamespace("ggpointdensity", quietly = TRUE)) library(ggpointdensity)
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

defaults <- list(
  base_dir = ".",
  data_dir = "Stats_underTissue_all",
  annotation = NULL,
  out_dir = "Plots_gene_metric_summary",
  tissue_type = "all",
  species = NULL,
  mixed_species = "auto",
  platforms = NULL,
  common = "all",
  cor_scale = "log10",
  cor_metric = "both",
  area_unit = "um2",
  subdivide_spots = "auto",
  scatter_mode = "representative",
  cluster = "TRUE",
  tile_text_style = "full",
  gene_col = "gene",
  umi_col = "times_detected"
)

opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
opt$cluster <- as.logical(opt$cluster)
stopifnot(opt$common %in% c("all", "pair"),
          opt$cor_scale %in% c("log10", "raw", "spearman"),
          opt$cor_metric %in% c("both", "log10", "spearman", "raw"),
          opt$area_unit %in% c("um2", "mm2"),
          opt$subdivide_spots %in% c("auto", "all", "none"),
          opt$scatter_mode %in% c("representative", "overlay", "none"),
          tolower(opt$mixed_species) %in% c("auto", "human", "mouse", "hs", "mm"))

setwd(opt$base_dir)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(opt$out_dir, "Scatter"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(opt$out_dir, "Per_Tissue"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(opt$out_dir, "Heatmaps"), showWarnings = FALSE, recursive = TRUE)

split_arg <- function(x) if (is.null(x)) NULL else str_trim(str_split(x, ",")[[1]])
unit_label <- if (opt$area_unit == "um2") "\u00b5m\u00b2" else "mm\u00b2"

# ---- annotation -------------------------------------------------------------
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

col_spot_um2 <- pick("^spot_sizes?_.*(2|sq)$", required = FALSE)
col_spot_um  <- pick("^spot_sizes?_(um|m)$", required = FALSE)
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

# Match sample tables on disk
files <- list.files(opt$data_dir, pattern = "gene_summary\\.csv$", full.names = TRUE)
file_tbl <- tibble(file = files,
                   sample_id = str_remove(basename(files), "_?gene_summary\\.csv$"))
miss_file <- setdiff(ann$sample_id, file_tbl$sample_id)
miss_ann  <- setdiff(file_tbl$sample_id, ann$sample_id)
if (length(miss_file)) message("In annotation but no table found: ", paste(miss_file, collapse = ", "))
if (length(miss_ann))  message("Table found but not in annotation (ignored): ", paste(miss_ann, collapse = ", "))
ann <- inner_join(ann, file_tbl, by = "sample_id")

# Target tissue types
tissues <- if (tolower(opt$tissue_type) == "all") sort(unique(ann$tissue_type)) else split_arg(opt$tissue_type)
message("Selected tissue types (", length(tissues), "): ", paste(tissues, collapse = ", "))

# Ensembl symbol cache (cache-only; no live BioMart queries)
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

      keep_mask <- if (any(is_human_pfx)) is_human_pfx else if (any(is_ens_human)) is_ens_human else (!is_mouse_pfx & !is_ens_mouse)
      n_dropped <- sum(!keep_mask)
      message("  Mixed-species sample ", basename(f), ": filtered out ", n_dropped,
              " non-human genes; retained ", sum(keep_mask), " human genes.")

      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- raw_genes[keep_mask]
      raw_genes <- sub("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", "", raw_genes, ignore.case = TRUE)
      d[[opt$gene_col]] <- raw_genes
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

# =============================================================================
# PART 1: PER-TISSUE COMPUTATION & SCATTER PLOTS
# =============================================================================
all_pairwise_stats <- list()
all_sample_summaries <- list()
all_biomart_counts <- list()
all_biomart_unmapped <- list()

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
  if (n_distinct(sel$species) > 1) {
    message("WARNING: Multiple species in selection for ", tt, " (", paste(unique(sel$species), collapse = ", "),
            "). Consider setting --species.")
  }

  P <- if (!is.null(opt$platforms)) {
    req_p <- split_arg(opt$platforms)
    p_matched <- unlist(lapply(req_p, function(p) unique(sel$platform[sel$platform == p | sel$platform_orig == p])))
    unique(p_matched)
  } else {
    sort(unique(sel$platform))
  }

  if (length(P) < 1 || nrow(sel) < 2) {
    message("Fewer than 2 samples for tissue ", tt, "; skipping.")
    next
  }

  sel <- sel %>% mutate(platform = factor(platform, levels = P)) %>% arrange(platform, sample_id) %>%
    mutate(platform = as.character(platform))

  dat <- pmap(list(sel$file, sel$area, sel$species), function(f, a, sp) read_sample(f, a, sp))
  names(dat) <- sel$sample_id

  all_biomart_counts[[tt]] <- map2_dfr(dat, seq_len(nrow(sel)), function(df_x, idx) {
    attr(df_x, "annot_log") %>%
      mutate(tissue_type = tt, sample_id = sel$sample_id[idx], platform = sel$platform[idx]) %>%
      select(tissue_type, sample_id, platform, file, id_mode, n_nonzero_genes,
             n_unique_ensembl_ids, n_resolved, n_failed, pct_failed)
  })
  tt_unmapped <- map2_dfr(dat, seq_len(nrow(sel)), function(df_x, idx) {
    fd <- attr(df_x, "failed_df")
    if (nrow(fd) == 0) return(NULL)
    fd %>%
      mutate(tissue_type = tt, sample_id = sel$sample_id[idx], platform = sel$platform[idx]) %>%
      select(tissue_type, sample_id, platform, ensembl_id, umis)
  })
  if (nrow(tt_unmapped) > 0) all_biomart_unmapped[[tt]] <- tt_unmapped

  # Prefix cross-species safety check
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

  if (nrow(sel) < 2) {
    message("Fewer than 2 samples after safety filtering for ", tt, "; skipping.")
    next
  }

  summ <- sel %>% mutate(n_genes = map_int(dat, nrow), total_umis = map_dbl(dat, ~ sum(.x$umis))) %>%
    dplyr::select(sample_id, platform, any_of("platform_orig"), species, tissue_type, spots, any_of("spot_um"), spot_um2, area_um2, n_genes, total_umis)
  all_sample_summaries[[tt]] <- summ

  common_genes <- Reduce(intersect, map(dat, "gene"))
  message("Tissue: ", tt, " | Samples: ", nrow(sel), " | Platforms: ", length(P), " | Genes in all samples: ", length(common_genes))

  if (opt$common == "all") {
    if (length(common_genes) < 3) {
      message("Warning: Only ", length(common_genes), " common genes across all samples in ", tt, "; falling back to pairwise common genes for this tissue.")
    } else {
      dat <- map(dat, ~ filter(.x, gene %in% common_genes))
    }
  }

  plat_of <- setNames(sel$platform, sel$sample_id)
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
    message("No sample pairs had >= 3 common genes with non-zero expression in ", tt, "; skipping.")
    next
  }

  t_stats <- map_dfr(res, "stats")
  t_pts   <- map_dfr(res, "pts")

  t_stats <- t_stats %>% mutate(row_i = match(platform_y, P), col_j = match(platform_x, P)) %>%
    arrange(row_i, col_j, sample_y, sample_x) %>%
    group_by(row_i, col_j) %>% mutate(pair_k = row_number()) %>% ungroup()

  # Save per-tissue tables in Per_Tissue/
  write_csv(dplyr::select(t_stats, -row_i, -col_j, -pair_k), file.path(opt$out_dir, "Per_Tissue", paste0("pairwise_stats_", safe, ".csv")))
  write_csv(summ, file.path(opt$out_dir, "Per_Tissue", paste0("sample_summary_", safe, ".csv")))

  # Per-tissue platform summary table (median correlation with other platforms in this tissue)
  t_cross <- t_stats %>%
    filter(platform_y != platform_x) %>%
    bind_rows(t_stats %>% filter(platform_y != platform_x) %>%
                transmute(tissue_type, platform_y = platform_x, sample_y = sample_x,
                          platform_x = platform_y, sample_x = sample_y,
                          pearson_log10, spearman = if ("spearman" %in% names(t_stats)) spearman else NA_real_,
                          pearson_raw, median_log2FC_x_over_y = -median_log2FC_x_over_y, IQR_log2FC)) %>%
    distinct(sample_y, sample_x, .keep_all = TRUE) %>%
    group_by(platform = platform_y) %>%
    summarise(
      tissue_type                       = tt,
      median_cor_with_others_log10      = median(pearson_log10, na.rm = TRUE),
      iqr_cor_with_others_log10         = IQR(pearson_log10, na.rm = TRUE),
      median_cor_with_others_spearman   = if ("spearman" %in% names(t_stats)) median(spearman, na.rm = TRUE) else NA_real_,
      median_cor_with_others_raw        = median(pearson_raw, na.rm = TRUE),
      n_partner_platforms               = n_distinct(platform_x),
      k_cross_platform_pairs            = n(),
      .groups                           = "drop"
    )

  t_within <- t_stats %>%
    filter(platform_y == platform_x) %>%
    group_by(platform = platform_y) %>%
    summarise(
      replicate_concordance_median_log10    = median(pearson_log10, na.rm = TRUE),
      replicate_concordance_median_spearman = if ("spearman" %in% names(t_stats)) median(spearman, na.rm = TRUE) else NA_real_,
      k_replicate_pairs                     = n(),
      .groups                               = "drop"
    )

  t_plat_summary <- summ %>%
    count(platform, name = "n_samples") %>%
    left_join(t_cross, by = "platform") %>%
    left_join(t_within, by = "platform") %>%
    arrange(desc(median_cor_with_others_log10))

  write_csv(t_plat_summary, file.path(opt$out_dir, "Per_Tissue", paste0("platform_summary_", safe, ".csv")))
  write_csv(t_plat_summary, file.path(opt$out_dir, "Per_Tissue", paste0("platform_correlation_summary_", safe, ".csv")))
  all_pairwise_stats[[tt]] <- dplyr::select(t_stats, -row_i, -col_j, -pair_k)

  # Generate Representative Scatter & MA Plots for this tissue
  if (opt$scatter_mode == "representative") {
    message("Generating representative scatter and MA plots for ", tt, "...")
    allv <- unlist(map(dat, "value"))
    rng <- range(allv[allv > 0])
    lim <- c(10^floor(log10(rng[1])), 10^ceiling(log10(rng[2])))
    brk <- 10^seq(log10(lim[1]), log10(lim[2]))

    rep_diff <- t_stats %>%
      filter(platform_y != platform_x) %>%
      group_by(platform_y, platform_x) %>%
      mutate(k_pairs = n(), med_r = median(pearson_log10, na.rm = TRUE), diff_from_med = abs(pearson_log10 - med_r)) %>%
      slice_min(diff_from_med, n = 1, with_ties = FALSE) %>%
      ungroup()

    rep_same <- t_stats %>%
      filter(platform_y == platform_x) %>%
      group_by(platform_y) %>%
      mutate(k_pairs = n(), med_r = median(pearson_log10, na.rm = TRUE), diff_from_med = abs(pearson_log10 - med_r)) %>%
      slice_min(diff_from_med, n = 1, with_ties = FALSE) %>%
      ungroup()

    rep_all <- bind_rows(rep_diff, rep_same) %>%
      arrange(match(platform_y, P), match(platform_x, P))

    if (nrow(rep_all) > 0) {
      rep_pts <- t_pts %>%
        inner_join(dplyr::select(rep_all, sample_y, sample_x, platform_y, platform_x, pearson_log10, median_log2FC_x_over_y, k_pairs, med_r),
                   by = c("sample_y", "sample_x")) %>%
        mutate(
          pair_title = if_else(platform_y == platform_x, paste0(platform_y, " (replicates)"), paste0(platform_y, " vs ", platform_x)),
          pair_sub = sprintf("%s vs %s | r = %.2f (k = %d)", sample_y, sample_x, med_r, k_pairs),
          panel_lbl = paste0(pair_title, "\n", pair_sub),
          A = 0.5 * (log10(value_x) + log10(value_y)),
          M = log2(value_x / value_y)
        )

      n_panels <- n_distinct(rep_pts$panel_lbl)
      ncol_p <- min(5, ceiling(sqrt(n_panels * 1.3)))
      nrow_p <- ceiling(n_panels / ncol_p)
      rep_w  <- max(7, ncol_p * 2.6 + 1.2)
      rep_h  <- max(6, nrow_p * 2.5 + 1.2)

      p_rep_scatter <- ggplot(rep_pts, aes(x = value_x, y = value_y)) +
        geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
        geom_pointdensity(size = 0.35, alpha = 0.5) +
        scale_color_viridis_c(option = "inferno", name = "Density") +
        scale_x_log10(limits = lim, breaks = brk, labels = scales::label_log()) +
        scale_y_log10(limits = lim, breaks = brk, labels = scales::label_log()) +
        coord_fixed() +
        facet_wrap(~ panel_lbl, scales = "fixed", ncol = ncol_p) +
        labs(
          title = paste0("Representative Platform Comparisons: ", tt),
          subtitle = paste0("Showing the replicate pair closest to the median correlation per platform pair.\n",
                            "Values: CPM-normalized UMIs per ", unit_label, " functional area. Dashed line: y = x identity."),
          x = paste0("CPM-normalized UMIs / ", unit_label, " (Platform X)"),
          y = paste0("CPM-normalized UMIs / ", unit_label, " (Platform Y)")
        ) +
        theme_bw(base_size = 8) +
        theme(strip.background = element_rect(fill = "grey92", colour = "grey50"),
              strip.text = element_text(size = 6.5, lineheight = 0.85, face = "bold"),
              panel.grid.minor = element_blank(), legend.position = "right")

      out_scat <- file.path(opt$out_dir, "Scatter", paste0("representative_scatter_", safe))
      ggsave(paste0(out_scat, ".png"), p_rep_scatter, width = rep_w, height = rep_h, dpi = 300, limitsize = FALSE)
      ggsave(paste0(out_scat, ".pdf"), p_rep_scatter, width = rep_w, height = rep_h, limitsize = FALSE)

      ma_lim_m <- max(4, ceiling(max(abs(rep_pts$M), na.rm = TRUE)))
      ma_hline_data <- rep_all %>%
        mutate(
          pair_title = if_else(platform_y == platform_x, paste0(platform_y, " (replicates)"), paste0(platform_y, " vs ", platform_x)),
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
          subtitle = paste0("A = 0.5 * (log10(X) + log10(Y)), M = log2(X / Y). Red line = median log2FC."),
          x = "Mean log10 CPM/area (A)",
          y = "log2 Fold-Change (M = X / Y)"
        ) +
        theme_bw(base_size = 8) +
        theme(strip.background = element_rect(fill = "grey92", colour = "grey50"),
              strip.text = element_text(size = 6.5, lineheight = 0.85, face = "bold"),
              panel.grid.minor = element_blank(), legend.position = "right")

      out_ma <- file.path(opt$out_dir, "Scatter", paste0("representative_MA_", safe))
      ggsave(paste0(out_ma, ".png"), p_rep_ma, width = rep_w, height = rep_h, dpi = 300, limitsize = FALSE)
      ggsave(paste0(out_ma, ".pdf"), p_rep_ma, width = rep_w, height = rep_h, limitsize = FALSE)
    }
  }
}

if (length(all_biomart_counts) > 0) {
  master_bm_counts <- bind_rows(all_biomart_counts)
  master_bm_unmapped <- if (length(all_biomart_unmapped) > 0) {
    bind_rows(all_biomart_unmapped)
  } else {
    tibble(tissue_type = character(0), sample_id = character(0),
           platform = character(0), ensembl_id = character(0), umis = numeric(0))
  }
  write_biomart_log_files(
    counts_df    = master_bm_counts,
    unmapped_df  = master_bm_unmapped,
    log_file     = file.path(opt$out_dir, "biomart_annotation_log.log"),
    counts_csv   = file.path(opt$out_dir, "biomart_annotation_counts_all_tissues.csv"),
    unmapped_csv = file.path(opt$out_dir, "biomart_unmapped_ids_all_tissues.csv"),
    tissue_label = paste(tissues, collapse = ", ")
  )
}

if (length(all_pairwise_stats) == 0) {
  stop("No pairwise statistics could be computed across any of the selected tissues.")
}

# =============================================================================
# PART 2: COMBINE INTO 1 PAIRWISE_STATS SUMMARY FILE
# =============================================================================
message("\n========================================================")
message("Combining All Tissue Results into 1 Pairwise Stats Summary File")
message("========================================================")

raw_stats <- bind_rows(all_pairwise_stats)
master_sample_summary <- bind_rows(all_sample_summaries) %>% distinct(sample_id, .keep_all = TRUE)

summary_stats_file <- file.path(opt$out_dir, "pairwise_stats_all_tissues.csv")
write_csv(raw_stats, summary_stats_file)
# Also save convenient alias
write_csv(raw_stats, file.path(opt$out_dir, "pairwise_stats_summary.csv"))

summary_samples_file <- file.path(opt$out_dir, "sample_summary_all_tissues.csv")
write_csv(master_sample_summary, summary_samples_file)
write_csv(master_sample_summary, file.path(opt$out_dir, "sample_summary_summary.csv"))

has_spearman <- "spearman" %in% names(raw_stats)
message("Successfully wrote 1 master pairwise stats file: ", summary_stats_file)
message("Total pairwise comparisons across all tissues: ", nrow(raw_stats))
message("Total unique samples across all tissues: ", nrow(master_sample_summary))

# Sample count & tissue count per platform
plat_meta <- master_sample_summary %>%
  group_by(platform) %>%
  summarise(
    n_samples  = n_distinct(sample_id),
    n_tissues  = n_distinct(tissue_type),
    tissues    = paste(sort(unique(tissue_type)), collapse = ", "),
    .groups    = "drop"
  )
plat_axis_labels <- setNames(
  paste0(plat_meta$platform, " (n=", plat_meta$n_samples, ", ", plat_meta$n_tissues, " tis)"),
  plat_meta$platform
)

# Symmetrize comparisons across both directions
rev_stats <- raw_stats %>%
  transmute(
    tissue_type = tissue_type,
    platform_y = platform_x,
    sample_y = sample_x,
    platform_x = platform_y,
    sample_x = sample_y,
    n_genes = n_genes,
    pearson_raw = pearson_raw,
    pearson_log10 = pearson_log10,
    spearman = if (has_spearman) spearman else NA_real_,
    median_log2FC_x_over_y = -median_log2FC_x_over_y,
    IQR_log2FC = IQR_log2FC
  )
all_pairs <- bind_rows(raw_stats, rev_stats) %>%
  distinct(tissue_type, sample_y, sample_x, .keep_all = TRUE)

all_platforms <- sort(unique(c(all_pairs$platform_y, all_pairs$platform_x)))
message("Unique platforms benchmarked (", length(all_platforms), "): ", paste(all_platforms, collapse = ", "))

# =============================================================================
# PART 3: HIERARCHICAL METRIC CALCULATION
# Step A: Median correlation & FC per platform pair per tissue type
# Step B: Median of tissue-level medians per platform pair (Platform Heatmap Matrix)
# Step C: Median correlation per tissue per platform -> 1 Final Summary Metric
# =============================================================================
message("\n--- Calculating Hierarchical Medians Across Tissues ---")

# --- Step A: Within each tissue type, median metric per platform pair ---
pair_by_tissue <- all_pairs %>%
  group_by(tissue_type, platform_y, platform_x) %>%
  summarise(
    pearson_log10_med = median(pearson_log10, na.rm = TRUE),
    spearman_med      = if (has_spearman) median(spearman, na.rm = TRUE) else NA_real_,
    pearson_raw_med   = median(pearson_raw, na.rm = TRUE),
    median_log2FC     = if_else(platform_y[1] == platform_x[1], 0.0, median(median_log2FC_x_over_y, na.rm = TRUE)),
    IQR_log2FC        = median(IQR_log2FC, na.rm = TRUE),
    k_pairs           = n(),
    is_diag           = (platform_y[1] == platform_x[1]),
    .groups           = "drop"
  )
write_csv(pair_by_tissue, file.path(opt$out_dir, "platform_pair_by_tissue_summary.csv"))

# --- Step B: Across tissues, median of tissue-level medians per platform pair ---
# Cross-platform pairs (off-diagonal)
plat_off_summary <- pair_by_tissue %>%
  filter(!is_diag) %>%
  group_by(platform_y, platform_x) %>%
  summarise(
    pearson_log10_med = median(pearson_log10_med, na.rm = TRUE),
    pearson_log10_iqr = IQR(pearson_log10_med, na.rm = TRUE),
    spearman_med      = if (has_spearman) median(spearman_med, na.rm = TRUE) else NA_real_,
    spearman_iqr      = if (has_spearman) IQR(spearman_med, na.rm = TRUE) else NA_real_,
    pearson_raw_med   = median(pearson_raw_med, na.rm = TRUE),
    pearson_raw_iqr   = IQR(pearson_raw_med, na.rm = TRUE),
    median_log2FC     = median(median_log2FC, na.rm = TRUE),
    IQR_log2FC        = median(IQR_log2FC, na.rm = TRUE),
    n_tissues         = n_distinct(tissue_type),
    k_total_pairs     = sum(k_pairs),
    is_diag           = FALSE,
    .groups           = "drop"
  )

# Within-platform replicate concordance (diagonal)
# Platforms with >= 2 replicates in at least one tissue
plat_diag_reps <- pair_by_tissue %>%
  filter(is_diag) %>%
  group_by(platform_y) %>%
  summarise(
    platform_x        = platform_y[1],
    pearson_log10_med = median(pearson_log10_med, na.rm = TRUE),
    pearson_log10_iqr = IQR(pearson_log10_med, na.rm = TRUE),
    spearman_med      = if (has_spearman) median(spearman_med, na.rm = TRUE) else NA_real_,
    spearman_iqr      = if (has_spearman) IQR(spearman_med, na.rm = TRUE) else NA_real_,
    pearson_raw_med   = median(pearson_raw_med, na.rm = TRUE),
    pearson_raw_iqr   = IQR(pearson_raw_med, na.rm = TRUE),
    median_log2FC     = 0.0,
    IQR_log2FC        = median(IQR_log2FC, na.rm = TRUE),
    n_tissues         = n_distinct(tissue_type),
    k_total_pairs     = sum(k_pairs),
    is_diag           = TRUE,
    .groups           = "drop"
  )

# Platforms with n=1 replicate across all evaluated tissues (no replicate pairs)
single_reps <- setdiff(all_platforms, plat_diag_reps$platform_y)
plat_diag_singles <- tibble(
  platform_y        = single_reps,
  platform_x        = single_reps,
  pearson_log10_med = NA_real_,
  pearson_log10_iqr = NA_real_,
  spearman_med      = NA_real_,
  spearman_iqr      = NA_real_,
  pearson_raw_med   = NA_real_,
  pearson_raw_iqr   = NA_real_,
  median_log2FC     = NA_real_,
  IQR_log2FC        = NA_real_,
  n_tissues         = 0,
  k_total_pairs     = 0,
  is_diag           = TRUE
)

plat_full_summary <- bind_rows(plat_off_summary, plat_diag_reps, plat_diag_singles)

# Attach total unique samples involved in each platform comparison across tissues
plat_pair_samples_off <- all_pairs %>%
  filter(platform_y != platform_x) %>%
  bind_rows(
    all_pairs %>%
      filter(platform_y != platform_x) %>%
      rename(py = platform_y, px = platform_x, sy = sample_y, sx = sample_x) %>%
      mutate(platform_y = px, platform_x = py, sample_y = sx, sample_x = sy) %>%
      select(-py, -px, -sy, -sx)
  ) %>%
  group_by(platform_y, platform_x) %>%
  summarise(
    n_samples = n_distinct(c(sample_y, sample_x)),
    .groups = "drop"
  )

plat_pair_samples_diag <- all_pairs %>%
  filter(platform_y == platform_x) %>%
  group_by(platform_y, platform_x) %>%
  summarise(
    n_samples = n_distinct(c(sample_y, sample_x)),
    .groups = "drop"
  )

plat_pair_samples_all <- bind_rows(plat_pair_samples_off, plat_pair_samples_diag)

plat_full_summary <- plat_full_summary %>%
  left_join(plat_pair_samples_all, by = c("platform_y", "platform_x")) %>%
  mutate(
    n_samples = if_else(is.na(n_samples) & platform_y == platform_x,
                        plat_meta$n_samples[match(platform_y, plat_meta$platform)],
                        n_samples)
  )

write_csv(plat_full_summary, file.path(opt$out_dir, "platform_pair_cross_tissue_summary.csv"))

# --- Step C: Per-platform correlation with other platforms -> Summary Tables & Final Metric ---
# 1. Per-tissue breakdown: median correlation of each platform with all other platforms in each tissue
plat_tissue_cross <- pair_by_tissue %>%
  filter(!is_diag) %>%
  group_by(tissue_type, platform = platform_y) %>%
  summarise(
    tissue_cross_r_log10       = median(pearson_log10_med, na.rm = TRUE),
    tissue_cross_spearman      = if (has_spearman) median(spearman_med, na.rm = TRUE) else NA_real_,
    tissue_cross_r_raw         = median(pearson_raw_med, na.rm = TRUE),
    tissue_cross_signed_log2FC = median(-median_log2FC, na.rm = TRUE),
    tissue_median_log2FC       = median(abs(median_log2FC), na.rm = TRUE),
    n_partner_platforms        = n_distinct(platform_x),
    k_cross_platform_pairs     = sum(k_pairs),
    .groups                    = "drop"
  )

# Within-platform replicate concordance per tissue
plat_tissue_within <- pair_by_tissue %>%
  filter(is_diag) %>%
  group_by(tissue_type, platform = platform_y) %>%
  summarise(
    tissue_replicate_r_log10  = median(pearson_log10_med, na.rm = TRUE),
    tissue_replicate_spearman = if (has_spearman) median(spearman_med, na.rm = TRUE) else NA_real_,
    k_replicate_pairs         = sum(k_pairs),
    .groups                   = "drop"
  )

plat_tissue_combined <- full_join(plat_tissue_cross, plat_tissue_within, by = c("tissue_type", "platform"))

# 2. Pooled direct sample-pair correlations across all other platforms
plat_pooled_stats <- all_pairs %>%
  filter(platform_y != platform_x) %>%
  group_by(platform = platform_y) %>%
  summarise(
    pooled_cross_r_log10       = median(pearson_log10, na.rm = TRUE),
    pooled_cross_r_iqr         = IQR(pearson_log10, na.rm = TRUE),
    pooled_cross_spearman      = if (has_spearman) median(spearman, na.rm = TRUE) else NA_real_,
    pooled_cross_r_raw         = median(pearson_raw, na.rm = TRUE),
    total_cross_platform_pairs = n(),
    .groups                    = "drop"
  )

plat_pooled_reps <- all_pairs %>%
  filter(platform_y == platform_x) %>%
  group_by(platform = platform_y) %>%
  summarise(
    pooled_replicate_r_log10   = median(pearson_log10, na.rm = TRUE),
    pooled_replicate_spearman  = if (has_spearman) median(spearman, na.rm = TRUE) else NA_real_,
    total_replicate_pairs      = n(),
    .groups                    = "drop"
  )

# 3. Platform 1 FINAL SUMMARY METRIC: median of tissue-level medians
platform_final_summary <- plat_tissue_combined %>%
  group_by(platform) %>%
  summarise(
    final_summary_pearson_log10     = median(tissue_cross_r_log10, na.rm = TRUE),
    iqr_tissue_pearson_log10        = IQR(tissue_cross_r_log10, na.rm = TRUE),
    final_summary_spearman          = if (has_spearman) median(tissue_cross_spearman, na.rm = TRUE) else NA_real_,
    iqr_tissue_spearman             = if (has_spearman) IQR(tissue_cross_spearman, na.rm = TRUE) else NA_real_,
    final_summary_pearson_raw       = median(tissue_cross_r_raw, na.rm = TRUE),
    final_replicate_ceiling_log10   = median(tissue_replicate_r_log10, na.rm = TRUE),
    final_replicate_ceiling_spearman= if (has_spearman) median(tissue_replicate_spearman, na.rm = TRUE) else NA_real_,
    final_summary_signed_log2FC     = median(tissue_cross_signed_log2FC, na.rm = TRUE),
    iqr_tissue_signed_log2FC        = IQR(tissue_cross_signed_log2FC, na.rm = TRUE),
    final_median_abs_log2FC         = median(tissue_median_log2FC, na.rm = TRUE),
    n_tissues_benchmarked           = n_distinct(tissue_type[!is.na(tissue_cross_r_log10)]),
    tissues_benchmarked             = paste(sort(unique(tissue_type[!is.na(tissue_cross_r_log10)])), collapse = ", "),
    .groups                         = "drop"
  ) %>%
  left_join(dplyr::select(plat_meta, platform, n_samples), by = "platform") %>%
  left_join(plat_pooled_stats, by = "platform") %>%
  left_join(plat_pooled_reps, by = "platform") %>%
  arrange(desc(final_summary_pearson_log10))

# 4. Construct comprehensive platform summary table (2-Step Hierarchical Median)
platform_summary_table <- platform_final_summary %>%
  dplyr::select(
    platform,
    n_samples,
    n_tissues = n_tissues_benchmarked,
    two_step_median_cor_with_others_log10 = final_summary_pearson_log10,
    two_step_median_r_with_others_log10   = final_summary_pearson_log10,
    median_cor_with_other_platforms_log10 = final_summary_pearson_log10,
    iqr_across_tissues_log10              = iqr_tissue_pearson_log10,
    two_step_median_spearman_with_others  = final_summary_spearman,
    median_cor_with_other_platforms_spearman = final_summary_spearman,
    two_step_median_cor_with_others_raw   = final_summary_pearson_raw,
    median_cor_with_other_platforms_raw   = final_summary_pearson_raw,
    two_step_median_signed_log2FC_focal_over_others = final_summary_signed_log2FC,
    iqr_signed_log2FC_across_tissues      = iqr_tissue_signed_log2FC,
    two_step_median_abs_log2FC            = final_median_abs_log2FC,
    pooled_median_cor_with_others_log10   = pooled_cross_r_log10,
    pooled_iqr_with_others_log10          = pooled_cross_r_iqr,
    pooled_median_cor_with_others_spearman= pooled_cross_spearman,
    replicate_ceiling_log10               = final_replicate_ceiling_log10,
    replicate_ceiling_spearman            = final_replicate_ceiling_spearman,
    total_cross_platform_pairs,
    total_replicate_pairs,
    tissues_benchmarked
  )

# 5. Wide matrix: Platform x Tissue showing 2-step median and per-tissue medians
plat_tissue_cross_wide <- plat_tissue_combined %>%
  filter(!is.na(tissue_cross_r_log10)) %>%
  dplyr::select(platform, tissue_type, tissue_cross_r_log10) %>%
  pivot_wider(names_from = tissue_type, values_from = tissue_cross_r_log10)

platform_by_tissue_matrix <- platform_summary_table %>%
  dplyr::select(
    platform,
    n_samples,
    n_tissues,
    two_step_median_r_with_others_log10,
    replicate_ceiling_log10
  ) %>%
  mutate(overall_median_r_with_others_log10 = two_step_median_r_with_others_log10) %>%
  left_join(plat_tissue_cross_wide, by = "platform") %>%
  arrange(desc(two_step_median_r_with_others_log10))

# Save summary tables
write_csv(platform_final_summary, file.path(opt$out_dir, "platform_overall_summary_metrics.csv"))
write_csv(platform_summary_table, file.path(opt$out_dir, "platform_correlation_summary_table.csv"))
write_csv(platform_summary_table, file.path(opt$out_dir, "platform_summary.csv"))
write_csv(platform_by_tissue_matrix, file.path(opt$out_dir, "platform_correlation_by_tissue_matrix.csv"))
write_csv(plat_tissue_combined, file.path(opt$out_dir, "platform_correlation_by_tissue_tidy.csv"))

message("\n=== Platform Summary: 2-Step Hierarchical Median (Median across tissues of per-tissue medians) ===")
print(as.data.frame(platform_summary_table %>%
  dplyr::select(platform, n_samples, n_tissues,
                two_step_median_r = two_step_median_cor_with_others_log10,
                rep_ceiling = replicate_ceiling_log10,
                tissues = tissues_benchmarked)))

# =============================================================================
# PART 4: HEATMAPS & VISUALIZATIONS
# =============================================================================
message("\n--- Constructing Hierarchical Heatmaps & Strip Plots ---")

# Hierarchical clustering platform ordering based on cross-tissue correlation profile
p_order <- all_platforms
if (opt$cluster && length(all_platforms) >= 3) {
  p_mat <- plat_full_summary %>%
    select(platform_y, platform_x, pearson_log10_med) %>%
    pivot_wider(names_from = platform_x, values_from = pearson_log10_med, values_fill = 0.5) %>%
    column_to_rownames("platform_y")
  p_mat <- as.matrix(p_mat[all_platforms, all_platforms])
  p_sym <- (p_mat + t(p_mat)) / 2
  diag(p_sym) <- 1
  p_dist <- as.dist(1 - p_sym)
  p_dist[is.na(p_dist)] <- 1
  hc <- hclust(p_dist, method = "complete")
  p_order <- hc$labels[hc$order]
  message("Platforms clustered based on cross-tissue Pearson log10 correlation profile.")
}

plat_full_summary <- plat_full_summary %>%
  mutate(
    platform_y = factor(platform_y, levels = rev(p_order)),
    platform_x = factor(platform_x, levels = p_order)
  )

# Export Wide Matrices
export_mat <- function(metric_col, fname) {
  m <- plat_full_summary %>%
    select(platform_y, platform_x, all_of(metric_col)) %>%
    pivot_wider(names_from = platform_x, values_from = all_of(metric_col))
  write_csv(m, file.path(opt$out_dir, fname))
}
export_mat("pearson_log10_med", "platform_matrix_pearson_log10_median_all_tissues.csv")
if (has_spearman) export_mat("spearman_med", "platform_matrix_spearman_median_all_tissues.csv")
export_mat("median_log2FC", "platform_matrix_median_log2FC_all_tissues.csv")
export_mat("IQR_log2FC", "platform_matrix_IQR_log2FC_all_tissues.csv")

# Dynamic Dimensions
n_p <- length(all_platforms)
fig_w <- max(8.5, 0.75 * n_p + 3.5)
fig_h <- max(8.0, 0.75 * n_p + 3.0)

theme_platform_hm <- function(n_plat) {
  txt_size <- if (n_plat <= 10) 9.5 else if (n_plat <= 18) 8.0 else 7.0
  val_size <- if (n_plat <= 8) 3.1 else if (n_plat <= 14) 2.4 else if (n_plat <= 20) 1.9 else 1.5
  list(
    val_size = val_size,
    theme = list(
      theme_minimal(base_size = 9),
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = txt_size, colour = "grey15", face = "bold"),
        axis.text.y = element_text(size = txt_size, colour = "grey15", face = "bold"),
        axis.title = element_text(size = txt_size + 2, face = "bold"),
        panel.grid = element_blank(),
        plot.title = element_text(size = 12, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8.5, colour = "grey30", hjust = 0),
        legend.title = element_text(size = 8.5, face = "bold"),
        legend.text = element_text(size = 7.5),
        legend.key.height = unit(1.0, "cm"),
        legend.key.width = unit(0.4, "cm")
      ),
      coord_fixed()
    )
  )
}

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

# --- 1. Correlation Heatmaps (Spearman & Pearson log10) ---
metrics_to_plot <- character(0)
if (opt$cor_metric %in% c("log10", "both")) metrics_to_plot <- c(metrics_to_plot, "pearson_log10")
if (opt$cor_metric %in% c("spearman", "both") && has_spearman) metrics_to_plot <- c(metrics_to_plot, "spearman")
if (opt$cor_metric == "raw") metrics_to_plot <- c(metrics_to_plot, "pearson_raw")

for (cm in metrics_to_plot) {
  med_col <- paste0(cm, "_med")
  iqr_col <- paste0(cm, "_iqr")

  scale_name <- switch(cm,
    "pearson_log10" = "Pearson r\n(log10)",
    "spearman"      = "Spearman\nrho",
    "pearson_raw"   = "Pearson r\n(raw)"
  )
  title_lbl <- switch(cm,
    "pearson_log10" = "Global Platform Correlation Heatmap: Pearson r (log10)",
    "spearman"      = "Global Platform Correlation Heatmap: Spearman Correlation",
    "pearson_raw"   = "Global Platform Correlation Heatmap: Pearson r (raw)"
  )
  sub_lbl <- paste0(
    "All Tissues Summary (", length(tissues), " tissues) | 2-Step Hierarchical Median: median correlation per tissue, then median across tissues.\n",
    "Each tile shows: median r, IQR, number of samples, and number of tissues. Diagonal: within-platform replicate concordance."
  )

  plot_df <- plat_full_summary %>%
    mutate(
      tile_text = format_tile_label(.data[[med_col]], .data[[iqr_col]], n_tissues, n_samples, is_diag, style = opt$tile_text_style),
      text_color = ifelse(is.na(.data[[med_col]]), "grey15", ifelse(.data[[med_col]] < 0.55, "white", "grey15"))
    )

  th <- theme_platform_hm(n_p)
  min_val <- min(0, min(plot_df[[med_col]], na.rm = TRUE))

  p_hm <- ggplot(plot_df, aes(x = platform_x, y = platform_y, fill = .data[[med_col]])) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = tile_text, colour = text_color), size = th$val_size, lineheight = 0.85, show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_viridis_c(
      option = "inferno",
      limits = c(min_val, 1),
      breaks = seq(0, 1, by = 0.2),
      labels = scales::number_format(accuracy = 0.1),
      na.value = "grey80",
      name = scale_name
    ) +
    scale_x_discrete(labels = plat_axis_labels) +
    scale_y_discrete(labels = plat_axis_labels) +
    labs(
      title = title_lbl,
      subtitle = sub_lbl,
      x = "Platform X",
      y = "Platform Y"
    ) +
    th$theme

  out_prefix <- file.path(opt$out_dir, "Heatmaps", paste0("heatmap_platform_", cm, "_all_tissues"))
  ggsave(paste0(out_prefix, ".png"), p_hm, width = fig_w, height = fig_h, dpi = 300)
  ggsave(paste0(out_prefix, ".pdf"), p_hm, width = fig_w, height = fig_h)
  message("Saved global platform correlation heatmap: ", out_prefix, ".(png|pdf)")
}

# --- 2. Median Fold-Change & Dispersion Heatmaps ---
th_lfc <- theme_platform_hm(n_p)
max_abs_lfc <- max(abs(plat_full_summary$median_log2FC), na.rm = TRUE)
max_abs_lfc <- max(2, ceiling(max_abs_lfc * 2) / 2)

p_lfc <- ggplot(plat_full_summary, aes(x = platform_x, y = platform_y, fill = median_log2FC)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(
    label = ifelse(is.na(median_log2FC), "NA", sprintf("%+.2f\nIQR %.2f", median_log2FC, IQR_log2FC)),
    colour = ifelse(is.na(median_log2FC), FALSE, abs(median_log2FC) > (0.65 * max_abs_lfc))
  ), size = th_lfc$val_size, lineheight = 0.85, show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey15")) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0,
    limits = c(-max_abs_lfc, max_abs_lfc),
    breaks = seq(-max_abs_lfc, max_abs_lfc, length.out = 5),
    labels = scales::number_format(accuracy = 0.1),
    na.value = "grey80",
    name = "Median\nlog2FC\n(X / Y)"
  ) +
  scale_x_discrete(labels = plat_axis_labels) +
  scale_y_discrete(labels = plat_axis_labels) +
  labs(
    title = "Platform Median log2 Fold-Change (All Tissues Summary)",
    subtitle = "Hierarchical median log2FC across tissues (Platform X over Platform Y). Red = higher in X, Blue = higher in Y.",
    x = "Platform X (numerator)",
    y = "Platform Y (denominator)"
  ) +
  th_lfc$theme

out_lfc <- file.path(opt$out_dir, "Heatmaps", "heatmap_platform_median_log2FC_all_tissues")
ggsave(paste0(out_lfc, ".png"), p_lfc, width = fig_w, height = fig_h, dpi = 300)
ggsave(paste0(out_lfc, ".pdf"), p_lfc, width = fig_w, height = fig_h)
message("Saved platform median log2FC heatmap: ", out_lfc, ".(png|pdf)")

th_iqr <- theme_platform_hm(n_p)
max_iqr <- max(plat_full_summary$IQR_log2FC, na.rm = TRUE)
max_iqr <- ceiling(max_iqr * 2) / 2

p_iqr <- ggplot(plat_full_summary, aes(x = platform_x, y = platform_y, fill = IQR_log2FC)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(
    label = ifelse(is.na(IQR_log2FC), "NA", sprintf("%.2f", IQR_log2FC)),
    colour = ifelse(is.na(IQR_log2FC), FALSE, IQR_log2FC > (0.7 * max_iqr))
  ), size = th_iqr$val_size, show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey15")) +
  scale_fill_viridis_c(
    option = "mako",
    direction = -1,
    limits = c(0, max_iqr),
    breaks = seq(0, max_iqr, length.out = 5),
    labels = scales::number_format(accuracy = 0.1),
    na.value = "grey80",
    name = "IQR\nlog2FC"
  ) +
  scale_x_discrete(labels = plat_axis_labels) +
  scale_y_discrete(labels = plat_axis_labels) +
  labs(
    title = "Platform Fold-Change Dispersion: IQR log2FC (All Tissues Summary)",
    subtitle = "Hierarchical median of IQR log2FC across tissues (lower/light = tighter cross-platform concordance).",
    x = "Platform X",
    y = "Platform Y"
  ) +
  th_iqr$theme

out_iqr <- file.path(opt$out_dir, "Heatmaps", "heatmap_platform_IQR_log2FC_all_tissues")
ggsave(paste0(out_iqr, ".png"), p_iqr, width = fig_w, height = fig_h, dpi = 300)
ggsave(paste0(out_iqr, ".pdf"), p_iqr, width = fig_w, height = fig_h)
message("Saved platform IQR log2FC heatmap: ", out_iqr, ".(png|pdf)")

# --- 3. FINAL SUMMARY METRIC BENCHMARK BARPLOT / RANKING CHARTS ---
message("\n--- Generating Platform Final Summary Benchmark Ranking Plots ---")

plot_benchmark_ranking_metric <- function(metric_type, metric_label, final_col, tissue_col, file_prefix) {
  ranked_df <- platform_final_summary %>%
    filter(!is.na(.data[[final_col]])) %>%
    arrange(.data[[final_col]]) %>%
    mutate(platform_ranked = factor(platform, levels = platform))

  if (nrow(ranked_df) == 0) {
    message("Notice: No data available for ", metric_label, " ranking plot; skipped.")
    return(invisible())
  }

  plot_tissue_pts <- plat_tissue_combined %>%
    filter(!is.na(.data[[tissue_col]])) %>%
    mutate(
      platform_ranked = factor(platform, levels = levels(ranked_df$platform_ranked)),
      val = .data[[tissue_col]]
    )

  sz_h <- max(6.5, 0.38 * nrow(ranked_df) + 2.5)

  if (metric_type == "log2fc") {
    all_vals <- c(ranked_df[[final_col]], plot_tissue_pts$val)
    data_min <- min(0, all_vals, na.rm = TRUE)
    data_max <- max(0, all_vals, na.rm = TRUE)
    span <- max(1.0, data_max - data_min)
    min_val <- data_min - 0.06 * span
    max_plot_x <- data_max + 0.04 * span
    text_x <- max_plot_x + 0.03 * span
    x_lim_max <- text_x + 0.30 * span
    x_breaks <- pretty(c(data_min, data_max), n = 6)
    x_breaks <- x_breaks[x_breaks >= min_val & x_breaks <= max_plot_x]
    ref_x <- 0
    prefix_sym <- "log2FC"
    sub_txt <- "Grey vertical stripe = 2-step median (median of tissue-level cross-platform median log2FC).\nColored circles = individual tissue medians. > 0 = higher signal than other platforms; < 0 = lower signal."
    ranked_df <- ranked_df %>%
      mutate(lbl_txt = sprintf("%s = %+.2f (%d %s, n=%d)",
                               prefix_sym, .data[[final_col]], n_tissues_benchmarked,
                               ifelse(n_tissues_benchmarked == 1, "tissue", "tissues"), n_samples))
  } else {
    min_val <- min(0, min(plot_tissue_pts$val, na.rm = TRUE) - 0.05)
    text_x <- 1.03
    x_lim_max <- 1.28
    x_breaks <- seq(0, 1.0, 0.2)
    ref_x <- 0.5
    prefix_sym <- if (metric_type == "spearman") "rho" else "r"
    sub_txt <- "Grey vertical stripe = 1 Final Summary Metric (median of tissue-level cross-platform correlations).\nColored circles = individual tissue medians. Allows fair ranking across platforms evaluated on different tissue subsets."
    ranked_df <- ranked_df %>%
      mutate(lbl_txt = sprintf("%s = %.2f (%d %s, n=%d)",
                               prefix_sym, .data[[final_col]], n_tissues_benchmarked,
                               ifelse(n_tissues_benchmarked == 1, "tissue", "tissues"), n_samples))
  }

  p <- ggplot(ranked_df, aes(x = .data[[final_col]], y = platform_ranked)) +
    geom_vline(xintercept = x_breaks, colour = "grey90", linewidth = 0.3) +
    geom_vline(xintercept = ref_x, linetype = "dashed", colour = "grey70", linewidth = 0.4) +
    # Vertical stripe marker for the 1 Final Summary Metric (thin grey line, median across tissues)
    geom_crossbar(
      aes(xmin = .data[[final_col]], xmax = .data[[final_col]]),
      width = 0.6, colour = "grey50", linewidth = 0.4
    ) +
    # Individual tissue median points for each platform (drawn on top of thin line for best dot visibility)
    geom_point(
      data = plot_tissue_pts,
      aes(x = val, y = platform_ranked, colour = tissue_type),
      size = 2.4, alpha = 0.85, shape = 16, inherit.aes = FALSE
    ) +
    geom_text(
      aes(label = lbl_txt),
      x = text_x, hjust = 0, size = 3.0, fontface = "bold", colour = "grey20"
    ) +
    scale_colour_brewer(palette = "Dark2", name = "Tissue Type") +
    scale_x_continuous(limits = c(min_val, x_lim_max), breaks = x_breaks) +
    labs(
      title = paste0("Platform benchmark ranking: ", metric_label),
      subtitle = sub_txt,
      x = paste("Cross-Platform", metric_label),
      y = "Platform (Ranked)"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.y = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.text.x = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.title = element_text(size = 9.5, face = "bold"),
      panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      plot.title = element_text(size = 11.5, face = "bold"),
      plot.subtitle = element_text(size = 7.8, colour = "grey30")
    )

  out_path <- file.path(opt$out_dir, file_prefix)
  ggsave(paste0(out_path, ".png"), p, width = 9.0, height = sz_h, dpi = 300)
  ggsave(paste0(out_path, ".pdf"), p, width = 9.0, height = sz_h)
  message("Saved final summary benchmark ranking plot: ", out_path, ".(png|pdf)")
}

# Generate ranking plot for Pearson r (log10)
plot_benchmark_ranking_metric("pearson_log10", "Pearson Correlation (log10 CPM/area)",
                              "final_summary_pearson_log10", "tissue_cross_r_log10",
                              "barplot_platform_final_summary_metric_pearson_log10")
# Also save as default barplot_platform_final_summary_metric for backward compatibility
plot_benchmark_ranking_metric("pearson_log10", "Pearson Correlation (log10 CPM/area)",
                              "final_summary_pearson_log10", "tissue_cross_r_log10",
                              "barplot_platform_final_summary_metric")

# Generate ranking plot for Spearman rank correlation
if (has_spearman) {
  plot_benchmark_ranking_metric("spearman", "Spearman Rank Correlation",
                                "final_summary_spearman", "tissue_cross_spearman",
                                "barplot_platform_final_summary_metric_spearman")
}

# Generate ranking plot for Signed log2FC (focal / others)
plot_benchmark_ranking_metric("log2fc", "Signed log2 Fold-Change (Focal / Others)",
                              "final_summary_signed_log2FC", "tissue_cross_signed_log2FC",
                              "barplot_platform_final_summary_metric_log2FC")

# --- 4. Overview Strip Plot by Platform Across All Tissues ---
message("\n--- Generating Platform Overview Strip Plot ---")
focal_strip_df <- all_pairs %>%
  mutate(
    is_within = (platform_y == platform_x),
    focal_platform = factor(platform_y, levels = rev(p_order))
  )

focal_summary <- focal_strip_df %>%
  group_by(focal_platform, is_within) %>%
  summarise(
    med_val = median(pearson_log10, na.rm = TRUE),
    .groups = "drop"
  )

within_ceiling_all <- focal_strip_df %>% filter(is_within) %>% pull(pearson_log10)
within_ceiling_med <- if (length(within_ceiling_all) > 0) median(within_ceiling_all, na.rm = TRUE) else NA_real_

p_strip_overview <- ggplot(focal_strip_df, aes(x = pearson_log10, y = focal_platform)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey65", linewidth = 0.4) +
  geom_vline(xintercept = 1, linetype = "dotted", colour = "grey65", linewidth = 0.4) +
  { if (!is.na(within_ceiling_med)) geom_vline(xintercept = within_ceiling_med, linetype = "longdash", colour = "#D55E00", linewidth = 0.5, alpha = 0.7) } +
  geom_jitter(
    data = filter(focal_strip_df, !is_within),
    colour = "#0072B2", alpha = 0.3, size = 1.0, height = 0.18, width = 0
  ) +
  geom_jitter(
    data = filter(focal_strip_df, is_within),
    colour = "#D55E00", alpha = 0.75, size = 1.5, height = 0.18, width = 0
  ) +
  geom_crossbar(
    data = focal_summary,
    aes(x = med_val, y = focal_platform, xmin = med_val, xmax = med_val, colour = is_within),
    linewidth = 0.6, width = 0.65, inherit.aes = FALSE
  ) +
  scale_colour_manual(
    values = c("TRUE" = "#D55E00", "FALSE" = "#0072B2"),
    labels = c("TRUE" = "Within-platform replicates (reference ceiling)", "FALSE" = "Cross-platform comparisons"),
    name = "Comparison"
  ) +
  scale_y_discrete(labels = plat_axis_labels) +
  scale_x_continuous(breaks = seq(-0.2, 1.0, by = 0.2),
                     limits = c(min(-0.15, min(focal_strip_df$pearson_log10, na.rm = TRUE) - 0.05), 1.05)) +
  labs(
    title = "Platform Agreement & Replicate Ceilings (All Tissues Summary)",
    subtitle = "Points represent pairwise sample comparisons across shared genes (Pearson r log10 CPM/area).\nOrange = within-platform replicate concordance (ceiling); Blue = cross-platform comparisons.",
    x = "Pearson correlation on log10 CPM/area",
    y = "Focal Platform"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_text(size = 8, colour = "grey15", face = "bold"),
    axis.text.x = element_text(size = 8, colour = "grey15", face = "bold"),
    axis.title = element_text(size = 9.5, face = "bold"),
    panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    legend.position = "top",
    plot.title = element_text(size = 11, face = "bold"),
    plot.subtitle = element_text(size = 7.5, colour = "grey30")
  )

out_strip_overview <- file.path(opt$out_dir, "stripplot_by_platform_all_tissues")
ggsave(paste0(out_strip_overview, ".png"), p_strip_overview, width = 7.5, height = fig_h, dpi = 300)
ggsave(paste0(out_strip_overview, ".pdf"), p_strip_overview, width = 7.5, height = fig_h)
message("Saved platform overview strip plot: ", out_strip_overview, ".(png|pdf)")

message("\n========================================================")
message("=== All Cross-Tissue Gene Metric Summary Tasks Completed! ===")
message("Outputs generated in: ", opt$out_dir)
message("  * 1 Combined pairwise stats: pairwise_stats_all_tissues.csv")
message("  * 1 Combined sample summary: sample_summary_all_tissues.csv")
message("  * Platform summary table: platform_correlation_summary_table.csv")
message("  * Platform x Tissue matrix: platform_correlation_by_tissue_matrix.csv")
message("  * Platform tidy breakdown: platform_correlation_by_tissue_tidy.csv")
message("  * Final platform benchmark: platform_overall_summary_metrics.csv")
message("  * Hierarchical platform heatmaps & strip plots in: Heatmaps/")
message("  * Per-tissue scatter and MA plots in: Scatter/")
message("  * Per-tissue platform summaries in: Per_Tissue/platform_summary_<tissue>.csv")
message("========================================================")
