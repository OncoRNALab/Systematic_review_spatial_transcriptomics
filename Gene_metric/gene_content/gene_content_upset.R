#!/usr/bin/env Rscript
# =============================================================================
# Gene content comparison between all samples/platforms of a tissue type:
# UpSet plot of detected genes + pairwise Jaccard index (and overlap coefficient).
# Based on the gene-set analysis of the UTBenchmark-SpC publication
# (presence matrix -> UpSet plot, Jaccard = intersection / union, overlap = intersection / min set size).
#
# Usage (normally called from submit_gene_content.sh):
#   Rscript gene_content_upset.R --tissue_type "Brain" [options]
#
# Options (all optional except --tissue_type):
#   --base_dir       working folder                       [.]
#   --data_dir       folder with <ID>_underTissue.csv     [Stats_underTissue_all]
#   --annotation     annotation file; default = annotation_gene_metric.(csv|tsv|txt|xlsx) in base_dir
#   --out_dir        output folder                        [Plots_gene_content]
#   --tissue_type    one value, comma-separated values, or "all"
#   --species        keep only this Species value (e.g. "Mouse", "Human")
#   --mixed_species  auto | human | mouse : for samples annotated as "mixed", filter out non-target genes [auto]
#   --platforms      comma-separated subset of platforms, also sets the order
#   --min_umis       a gene is detected if total UMIs >= this value     [1]  (publication: > 0)
#   --min_spots      ... and it is detected in >= this many spots       [1]
#   --top_n          keep only top N most expressed genes per sample    [NULL, e.g. 100, 200]
#   --top_pct        keep only top X% most expressed genes per sample   [NULL, e.g. 5 for 5%, 0.1 for 10%]
#   --nintersects          (deprecated; platform UpSet uses --platform_nintersects) [5]
#   --platform_nintersects top gene groups in platform UpSet plot           [5]
#   --subdivide_spots auto | all | none : subdivide platforms with different spot resolutions [auto]
#   --cores          number of parallel cores across tissues            [auto: SLURM_CPUS_PER_TASK or 1]
#   --threads        alias for --cores
#   --gene_col       gene column in the sample tables                   [gene]
#   --umi_col        total UMI column in the sample tables              [times_detected]
#   --spots_col      spots-with-counts column in the sample tables      [n_spots]
#
# Annotation columns: Sample_ID, Platform, Species, Tissue_origin, Tissue_type, ...
# Samples with the same Platform and Tissue_type are labelled "Platform (1)", "Platform (2)", ...
# =============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(purrr)
  library(stringr); library(tibble); library(ggplot2)
})
if (!requireNamespace("UpSetR", quietly = TRUE))
  stop("Package UpSetR is not installed: install.packages('UpSetR')")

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
                 out_dir = "Plots_gene_content", tissue_type = NULL, species = NULL,
                 mixed_species = "auto", platforms = NULL,
                 min_umis = "1", min_spots = "1", nintersects = "5", platform_nintersects = "10",
                 subdivide_spots = "auto",
                 top_n = NULL, top_pct = NULL,
                 cores = NULL, threads = NULL,
                 gene_col = "gene", umi_col = "times_detected", spots_col = "n_spots")
opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
if (is.null(opt$tissue_type)) stop("--tissue_type is required (a value, a comma-separated list, or 'all')")
stopifnot(tolower(opt$mixed_species) %in% c("auto", "human", "mouse", "hs", "mm"),
          opt$subdivide_spots %in% c("auto", "all", "none"))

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

min_umis <- as.numeric(opt$min_umis); min_spots <- as.numeric(opt$min_spots)
nint <- as.integer(opt$nintersects)
plat_nint <- as.integer(opt$platform_nintersects)
stopifnot(!is.na(nint), nint > 0, !is.na(plat_nint), plat_nint > 0)
setwd(opt$base_dir)
dir.create(opt$out_dir, showWarnings = FALSE, recursive = TRUE)
split_arg <- function(x) if (is.null(x)) NULL else str_trim(str_split(x, ",")[[1]])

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
  species     = str_trim(as.character(ann_raw[[pick("^species$")]])),
  tissue_type = str_trim(as.character(ann_raw[[pick("^tissue_type$")]]))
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
tissues <- if (tolower(opt$tissue_type) == "all") {
  sort(unique(ann$tissue_type))
} else {
  split_arg(opt$tissue_type)
}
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

# Shared UpSet rendering helper (PNG + PDF)
render_upset_plot <- function(upset_df, u_sets, n_int, sets_x_label, out_prefix, h_in, w_in, title_text = NULL) {
  if (length(u_sets) < 2 || nrow(upset_df) == 0) return(invisible(FALSE))
  h_px <- round(h_in * 300)
  w_px <- round(w_in * 300)

  dev_open <- function(file) {
    if (grepl("\\.pdf$", file)) {
      grDevices::pdf(file, width = w_in, height = h_in)
    } else {
      grDevices::png(file, width = w_px, height = h_px, res = 300,
                     type = if (capabilities("cairo")) "cairo" else "Xlib")
    }
  }

  for (ext in c("png", "pdf")) {
    tryCatch({
      dev_open(paste0(out_prefix, ".", ext))
      u_obj <- UpSetR::upset(upset_df, sets = u_sets, keep.order = TRUE, nsets = length(u_sets),
                             nintersects = n_int, order.by = "freq",
                             mainbar.y.label = "Gene intersections", sets.x.label = sets_x_label,
                             text.scale = c(1.3, 1.1, 1.1, 1.0, 1.0, 0.9),
                             mb.ratio = c(0.50, 0.50),
                             number.angles = 0, main.bar.color = "black", sets.bar.color = "black",
                             matrix.color = "black", shade.color = "grey90", point.size = 2.8, line.size = 0.8)
      if (!is.null(title_text) && nzchar(title_text)) {
        grid::grid.newpage()
        grid::pushViewport(grid::viewport(x = 0.5, y = 0, width = 1, height = 0.93, just = c("center", "bottom")))
        print(u_obj, newpage = FALSE)
        grid::upViewport(0)
        grid::grid.text(
          title_text,
          x = 0.5, y = 0.965,
          just = "center",
          gp = grid::gpar(fontsize = 15, fontface = "bold", col = "grey10")
        )
      } else {
        print(u_obj)
      }
      grDevices::dev.off()
    }, error = function(e) {
      warning("UpSet plot generation warning (", basename(out_prefix), "): ", e$message)
      try(grDevices::dev.off(), silent = TRUE)
    })
  }
  invisible(TRUE)
}

# ---- Per-Tissue Analysis Function -------------------------------------------
run_tissue <- function(tt) {
  message("\n========================================================")
  message("== Tissue type: ", tt)
  message("========================================================")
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
    message("Fewer than 2 samples for tissue '", tt, "', skipped")
    return(invisible())
  }
  if (n_distinct(sel$species) > 1) {
    message("WARNING: Multiple species detected in selection (", paste(unique(sel$species), collapse = ", "),
            "). Please use --species; gene names will not overlap across species.")
  }
  P <- if (!is.null(opt$platforms)) {
    req_p <- split_arg(opt$platforms)
    p_matched <- unlist(lapply(req_p, function(p) {
      unique(sel$platform[sel$platform == p | sel$platform_orig == p])
    }))
    unique(p_matched)
  } else {
    sort(unique(sel$platform))
  }
  if (length(P) < 1) {
    message("No matching platforms for tissue '", tt, "', skipped")
    return(invisible())
  }

  sel <- sel %>% mutate(platform = factor(platform, levels = P)) %>% arrange(platform, sample_id) %>%
    group_by(platform) %>% mutate(n_rep = n(), rep_k = row_number()) %>% ungroup() %>%
    mutate(platform = as.character(platform),
           set_label = ifelse(n_rep > 1, paste0(platform, " (", rep_k, ")"), platform))

  # Setup filter description and filename tags
  filter_tag <- ""
  filter_desc <- "all detected genes"
  sets_x_lab <- "Genes per sample"

  if (!is.null(opt$top_n)) {
    filter_tag <- paste0("_top", opt$top_n)
    filter_desc <- paste0("top ", opt$top_n, " most expressed genes")
    sets_x_lab <- paste0("Top ", opt$top_n, " genes per sample")
  } else if (!is.null(opt$top_pct)) {
    pct_label <- if (opt$top_pct > 1) paste0(opt$top_pct, "%") else paste0(opt$top_pct * 100, "%")
    pct_tag <- if (opt$top_pct > 1) paste0(opt$top_pct, "pct") else paste0(opt$top_pct * 100, "pct")
    filter_tag <- paste0("_top", pct_tag)
    filter_desc <- paste0("top ", pct_label, " most expressed genes")
    sets_x_lab <- paste0("Top ", pct_label, " genes per sample")
  }
  message("Gene selection filter: ", filter_desc)

  sets <- map2(sel$file, sel$species, detected_genes)
  names(sets) <- sel$set_label
  safe <- str_replace_all(tt, "[^A-Za-z0-9]+", "_")
  message("Sets: ", length(sets), " | genes per set: ", paste(lengths(sets), collapse = ", "))

  # presence matrix
  all_genes <- sort(unique(unlist(sets)))
  pres <- tibble(gene = all_genes)
  for (nm in names(sets)) pres[[nm]] <- as.integer(all_genes %in% sets[[nm]])
  write_csv(pres, file.path(opt$out_dir, paste0("presence_matrix_", safe, filter_tag, ".csv")))
  common <- all_genes[rowSums(pres[, -1]) == length(sets)]
  write_csv(tibble(gene = common), file.path(opt$out_dir, paste0("common_genes_", safe, filter_tag, ".csv")))
  set_sizes <- sel %>% transmute(set_label, sample_id, platform, n_genes = lengths(sets))
  write_csv(set_sizes, file.path(opt$out_dir, paste0("set_sizes_", safe, filter_tag, ".csv")))
  message("Genes in the union: ", length(all_genes), " | in every set: ", length(common))

  # ---- Platform-Level UpSet plot (replicate intersections, all platforms, top N gene groups) ----
  plat_sets <- map(P, function(p) {
    idx <- which(sel$platform == p)
    sort(unique(Reduce(intersect, sets[idx])))
  })
  names(plat_sets) <- P

  plat_all_genes <- sort(unique(unlist(plat_sets)))
  plat_pres <- tibble(gene = plat_all_genes)
  for (p in names(plat_sets)) plat_pres[[p]] <- as.integer(plat_all_genes %in% plat_sets[[p]])
  write_csv(plat_pres, file.path(opt$out_dir, paste0("presence_matrix_platforms_", safe, filter_tag, ".csv")))

  plat_set_sizes <- tibble(
    platform = names(plat_sets),
    n_replicates = map_int(names(plat_sets), ~ sum(sel$platform == .x)),
    n_genes_intersected = lengths(plat_sets)
  )
  write_csv(plat_set_sizes, file.path(opt$out_dir, paste0("set_sizes_platforms_", safe, filter_tag, ".csv")))
  message("Platform replicate-intersection gene counts: ",
          paste0(plat_set_sizes$platform, "=", plat_set_sizes$n_genes_intersected, collapse = ", "))

  nonempty_plats <- names(plat_sets)[lengths(plat_sets) > 0]
  if (length(nonempty_plats) < length(plat_sets)) {
    empty_plats <- setdiff(names(plat_sets), nonempty_plats)
    message("Note: Platform(s) with 0 intersected genes across replicates omitted from platform UpSet plot: ",
            paste(empty_plats, collapse = ", "))
  }

  if (length(nonempty_plats) >= 2 && length(plat_all_genes) > 0) {
    plat_upset_data <- as.data.frame(plat_pres[, -1, drop = FALSE]); rownames(plat_upset_data) <- plat_pres$gene
    u_plat_sets <- rev(nonempty_plats)
    n_pu <- length(u_plat_sets)
    plat_sets_x_lab <- paste0(sub(" per sample$", "", sets_x_lab), " per platform (replicate intersection)")
    plat_upset_out <- file.path(opt$out_dir, paste0("upset_platforms_", safe, filter_tag))

    render_upset_plot(
      upset_df = plat_upset_data,
      u_sets = u_plat_sets,
      n_int = plat_nint,
      sets_x_label = plat_sets_x_lab,
      out_prefix = plat_upset_out,
      h_in = max(8, 0.40 * n_pu + 3.5),
      w_in = max(10, 0.70 * plat_nint + 7.5),
      title_text = tt
    )
    message("Saved platform UpSet plot (", n_pu, " platforms, top ", plat_nint, " gene groups): ",
            plat_upset_out, ".(png|pdf)")
  } else {
    message("Note: Fewer than 2 non-empty platform gene sets for tissue '", tt, "'; platform UpSet plot skipped.")
  }

  # ---- Jaccard index and overlap coefficient --------------------------------
  labs_all <- names(sets)
  sim <- expand_grid(set_1 = labs_all, set_2 = labs_all) %>%
    mutate(n_set_1 = lengths(sets[set_1]), n_set_2 = lengths(sets[set_2]),
           intersection = map2_int(set_1, set_2, ~ length(intersect(sets[[.x]], sets[[.y]]))),
           union = n_set_1 + n_set_2 - intersection,
           jaccard = intersection / union,
           overlap_coef = intersection / pmin(n_set_1, n_set_2),
           platform_1 = sel$platform[match(set_1, sel$set_label)], platform_2 = sel$platform[match(set_2, sel$set_label)])
  write_csv(sim %>% filter(match(set_1, labs_all) < match(set_2, labs_all)),
            file.path(opt$out_dir, paste0("pairwise_set_similarity_", safe, filter_tag, ".csv")))

  # Detailed summary table for distinct platform comparisons (median, IQR, mean, min, max)
  plat_sum <- sim %>% filter(platform_1 != platform_2, match(platform_1, P) < match(platform_2, P)) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      n_comparisons = n(),
      jaccard_median = median(jaccard, na.rm = TRUE),
      jaccard_iqr = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      jaccard_mean = mean(jaccard, na.rm = TRUE),
      jaccard_min = min(jaccard, na.rm = TRUE),
      jaccard_max = max(jaccard, na.rm = TRUE),
      overlap_median = median(overlap_coef, na.rm = TRUE),
      overlap_iqr = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      overlap_mean = mean(overlap_coef, na.rm = TRUE),
      overlap_min = min(overlap_coef, na.rm = TRUE),
      overlap_max = max(overlap_coef, na.rm = TRUE),
      .groups = "drop"
    )
  write_csv(plat_sum, file.path(opt$out_dir, paste0("jaccard_platform_summary_", safe, filter_tag, ".csv")))

  heat <- function(metric, title_leg, suffix) {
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
           subtitle = paste0("Pairwise ", tolower(title_leg), " across ", filter_desc)) +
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

    out_base <- file.path(opt$out_dir, paste0(suffix, "_heatmap_", safe, filter_tag))
    ggsave(paste0(out_base, ".png"), g, width = sz + 1, height = sz, dpi = 300, bg = "white", limitsize = FALSE)
    ggsave(paste0(out_base, ".pdf"), g, width = sz + 1, height = sz, limitsize = FALSE)
  }
  heat("jaccard", "Jaccard", "jaccard")
  heat("overlap_coef", "Overlap", "overlap")

  # ---- Platform-level summary heatmaps -------------------------------------
  # Compute platform sample counts for axis labels
  plat_counts <- sel %>% count(platform)
  plat_axis_labels <- setNames(paste0(plat_counts$platform, " (n = ", plat_counts$n, ")"), plat_counts$platform)

  # Cross-platform comparisons (platform_1 != platform_2)
  plat_cross <- sim %>%
    filter(platform_1 != platform_2) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      jaccard = median(jaccard, na.rm = TRUE),
      jaccard_iqr = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      overlap_coef = median(overlap_coef, na.rm = TRUE),
      overlap_coef_iqr = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      n_comparisons = n(),
      is_diag = FALSE,
      .groups = "drop"
    )

  # Within-platform replicate comparisons (platform_1 == platform_2, distinct pairs)
  plat_diag_reps <- sim %>%
    filter(platform_1 == platform_2, match(set_1, labs_all) < match(set_2, labs_all)) %>%
    group_by(platform_1, platform_2) %>%
    summarise(
      jaccard = median(jaccard, na.rm = TRUE),
      jaccard_iqr = if (n() >= 2) IQR(jaccard, na.rm = TRUE) else NA_real_,
      overlap_coef = median(overlap_coef, na.rm = TRUE),
      overlap_coef_iqr = if (n() >= 2) IQR(overlap_coef, na.rm = TRUE) else NA_real_,
      n_comparisons = n(),
      is_diag = TRUE,
      .groups = "drop"
    )

  # Single-replicate platforms (n = 1 sample, no distinct replicate pairs: NA)
  all_plats <- P
  reps_plats <- unique(plat_diag_reps$platform_1)
  single_plats <- setdiff(all_plats, reps_plats)
  plat_diag_singles <- tibble(
    platform_1 = single_plats,
    platform_2 = single_plats,
    jaccard = NA_real_,
    jaccard_iqr = NA_real_,
    overlap_coef = NA_real_,
    overlap_coef_iqr = NA_real_,
    n_comparisons = 0,
    is_diag = TRUE
  )

  plat_sim <- bind_rows(plat_cross, plat_diag_reps, plat_diag_singles)

  format_plat_tile <- function(med, iqr, k, is_diag) {
    out <- character(length(med))
    for (i in seq_along(med)) {
      m <- med[i]; q <- iqr[i]; num_k <- k[i]; d <- is_diag[i]
      if (is.na(m)) {
        out[i] <- "NA"
      } else if (num_k <= 1 || is.na(q)) {
        out[i] <- sprintf("%.2f\n(k=%d)", m, round(num_k))
      } else if (q < 0.005) {
        out[i] <- sprintf("%.2f\nIQR <0.01\nk=%d", m, round(num_k))
      } else {
        out[i] <- sprintf("%.2f\nIQR %.2f\nk=%d", m, q, round(num_k))
      }
    }
    out
  }

  heat_platform <- function(metric, title_leg, suffix) {
    if (length(P) < 2) return(invisible())
    iqr_col <- paste0(metric, "_iqr")
    d_p <- plat_sim %>%
      mutate(platform_1 = factor(platform_1, levels = P),
             platform_2 = factor(platform_2, levels = rev(P)),
             value = .data[[metric]],
             iqr_val = .data[[iqr_col]],
             tile_lbl = format_plat_tile(value, iqr_val, n_comparisons, is_diag),
             txt_col = ifelse(is.na(value), "grey15", ifelse(value < 0.5, "white", "grey15")))

    p_sz <- max(6.5, 0.55 * length(P) + 2.5)
    val_sz <- if (length(P) <= 10) 2.8 else if (length(P) <= 18) 2.1 else 1.6

    g_p <- ggplot(d_p, aes(platform_1, platform_2, fill = value)) +
      geom_tile(colour = "white", linewidth = 0.3) +
      geom_text(aes(label = tile_lbl, colour = txt_col), size = val_sz, lineheight = 0.85, show.legend = FALSE) +
      scale_colour_identity() +
      scale_fill_viridis_c(limits = c(0, 1), na.value = "grey80", name = title_leg) +
      scale_x_discrete(labels = plat_axis_labels) +
      scale_y_discrete(labels = plat_axis_labels) +
      labs(title = paste0("Platform-Level Median ", title_leg, ": ", tt, if (filter_tag != "") paste0(" (", filter_desc, ")") else ""),
           subtitle = paste0("Each tile shows: median ", tolower(title_leg), ", IQR, and number of replicate pairs (k).\n",
                             "Diagonal shows within-platform replicate concordance (NA when n=1). Platform axes indicate sample counts (n).")) +
      theme_minimal(base_size = 9) +
      theme(
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8, colour = "grey15", face = "bold"),
        axis.text.y = element_text(size = 8, colour = "grey15", face = "bold"),
        plot.title = element_text(size = 11, face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8, colour = "grey30", hjust = 0),
        legend.title = element_text(size = 8, face = "bold"),
        legend.text = element_text(size = 7),
        legend.key.height = unit(0.8, "cm"),
        legend.key.width = unit(0.35, "cm")
      ) +
      coord_fixed()

    out_p_base <- file.path(opt$out_dir, paste0(suffix, "_platform_heatmap_", safe, filter_tag))
    ggsave(paste0(out_p_base, ".png"), g_p, width = p_sz + 1, height = p_sz, dpi = 300, bg = "white")
    ggsave(paste0(out_p_base, ".pdf"), g_p, width = p_sz + 1, height = p_sz)
  }
  heat_platform("jaccard", "Jaccard", "jaccard")
  heat_platform("overlap_coef", "Overlap", "overlap")

  message("Wrote outputs for ", tt, " to ", opt$out_dir)
  invisible(sim)
}

# ---- parallel execution across tissues --------------------------------------
num_cores <- if (!is.null(opt$cores)) {
  as.integer(opt$cores)
} else if (!is.null(opt$threads)) {
  as.integer(opt$threads)
} else {
  slurm_cpus <- Sys.getenv("SLURM_CPUS_PER_TASK")
  if (nzchar(slurm_cpus) && !is.na(as.integer(slurm_cpus))) {
    as.integer(slurm_cpus)
  } else {
    1L
  }
}
num_cores <- max(1L, min(num_cores, length(tissues)))

if (num_cores > 1 && .Platform$OS.type == "unix") {
  message(sprintf("Running %d tissue types in parallel across %d cores (mclapply)...", length(tissues), num_cores))
  res <- parallel::mclapply(tissues, run_tissue, mc.cores = num_cores)
  errs <- vapply(res, inherits, what = "try-error", logical(1))
  if (any(errs)) {
    warning("Errors encountered during parallel processing of tissues: ", paste(tissues[errs], collapse = ", "))
  }
} else {
  if (num_cores > 1) {
    message(sprintf("Multi-threading requested (%d cores), but running sequentially on %s OS...", num_cores, .Platform$OS.type))
  }
  walk(tissues, run_tissue)
}
