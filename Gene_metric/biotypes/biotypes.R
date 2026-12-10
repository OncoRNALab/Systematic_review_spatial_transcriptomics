#!/usr/bin/env Rscript
# =============================================================================
# biotypes.R
#
# Stratified gene biotype analysis across spatial transcriptomics platforms:
#   1. Iterates over all tissue types (or a specified subset).
#   2. Extracts detected genes and total UMIs per sample (supporting min_umis,
#      min_spots, top_n / top_pct filtering, and mixed-species datasets).
#   3. Resolves Ensembl IDs to symbols via BioMart cache (ensembl_gene_cache_biomart.rds)
#      and resolves gene biotypes via BioMart cache (biotype_cache_<species>.rds)
#      or optional local --gtf / --biotype_file (no live BioMart or org.db queries).
#   4. Calculates for each sample:
#        - % of detected genes belonging to each biotype
#        - % of total UMIs belonging to each biotype
#   5. Collapses per-sample data into per-platform summaries by taking the mean
#      (and SD) across replicates (zero-filling absent biotypes per replicate).
#   6. Produces 1 horizontal stacked bar chart per tissue type comparing
#      % of Detected Genes and % of Total UMIs across platforms.
#
# Usage:
#   Rscript biotypes.R --tissue_type all --species Mouse
#   Rscript biotypes.R --tissue_type "Brain,Liver,Kidney" --species Mouse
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
  out_dir         = "Plots_biotypes",
  tissue_type     = "all",
  species         = NULL,
  mixed_species   = "auto",
  platforms       = NULL,
  min_umis        = "1",
  min_spots       = "1",
  subdivide_spots = "auto",
  top_n           = NULL,
  top_pct         = NULL,
  gtf             = NULL,
  biotype_file    = NULL,
  offline         = "FALSE",
  gene_col        = "gene",
  umi_col         = "times_detected",
  spots_col       = "n_spots"
)

opt <- modifyList(defaults, parse_args(commandArgs(trailingOnly = TRUE)))
opt$offline <- toupper(as.character(opt$offline)) %in% c("TRUE", "T", "1", "YES")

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

# ---- Biotype Classification & Annotation Lookup -----------------------------
biotype_levels <- c(
  "Protein-coding",
  "lncRNA / ncRNA",
  "Pseudogene",
  "Small / misc ncRNA",
  "rRNA / Mt-rRNA",
  "Other",
  "Unannotated"
)

biotype_palette <- c(
  "Protein-coding"     = "#0072B2",
  "lncRNA / ncRNA"     = "#E69F00",
  "Pseudogene"         = "#CC79A7",
  "Small / misc ncRNA" = "#009E73",
  "rRNA / Mt-rRNA"     = "#D55E00",
  "Other"              = "#56B4E9",
  "Unannotated"        = "#B0B0B0"
)

biotype_text_col <- c(
  "Protein-coding"     = "white",
  "lncRNA / ncRNA"     = "grey15",
  "Pseudogene"         = "grey15",
  "Small / misc ncRNA" = "white",
  "rRNA / Mt-rRNA"     = "white",
  "Other"              = "grey15",
  "Unannotated"        = "grey15"
)

classify_biotype <- function(raw_bt) {
  bt <- tolower(str_trim(as.character(raw_bt)))
  out <- rep("Unannotated", length(bt))
  valid <- !is.na(bt) & !(bt %in% c("", "unknown", "na", "unannotated"))

  is_pseudo <- valid & grepl("pseudo", bt)
  is_rrna   <- valid & !is_pseudo & grepl("^(mt_)?rrna", bt)
  is_prot   <- valid & !is_pseudo & !is_rrna & (
    bt %in% c("protein_coding", "protein-coding", "coding") |
      grepl("^(ig|tr)_[cvdj]_gene$", bt) |
      grepl("^(ig|tr)_gene$", bt)
  )
  is_lnc    <- valid & !is_pseudo & !is_rrna & !is_prot & (
    bt %in% c("lncrna", "lincrna", "ncrna", "non_coding", "antisense",
              "antisense_rna", "sense_intronic", "sense_overlapping",
              "processed_transcript", "bidirectional_promoter_lncrna",
              "macro_lncrna", "3prime_overlapping_ncrna", "3prime_overlapping_nc_rna")
  )
  is_small  <- valid & !is_pseudo & !is_rrna & !is_prot & !is_lnc & (
    bt %in% c("mirna", "snrna", "snorna", "scarna", "scrna", "srna",
              "trna", "mt_trna", "misc_rna", "miscrna", "ribozyme",
              "vault_rna", "vaultrna", "y_rna", "pirna")
  )
  is_other  <- valid & !is_pseudo & !is_rrna & !is_prot & !is_lnc & !is_small

  out[is_prot]   <- "Protein-coding"
  out[is_lnc]    <- "lncRNA / ncRNA"
  out[is_pseudo] <- "Pseudogene"
  out[is_small]  <- "Small / misc ncRNA"
  out[is_rrna]   <- "rRNA / Mt-rRNA"
  out[is_other]  <- "Other"
  out
}

# ---- Ensembl Symbol Cache (cache-only; no live BioMart queries) ------------
ens_cache  <- new.env(parent = emptyenv())
cache_file <- "ensembl_gene_cache_biomart.rds"
cache_meta <- new.env(parent = emptyenv())
cache_meta$loaded  <- FALSE
cache_meta$entries <- 0L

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
    cache_meta$entries <- sum(keep)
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

# Environment holding per-species lookup environments: ens_map, sym_map, alias_map
biotype_db_env <- new.env(parent = emptyenv())

normalize_species_key <- function(sp) {
  s <- tolower(str_trim(as.character(sp)))
  if (length(s) == 0 || is.na(s) || !nzchar(s)) return("mouse")
  if (s %in% c("mouse", "mus musculus", "mm", "mmu")) return("mouse")
  if (s %in% c("human", "homo sapiens", "hs", "hsa")) return("human")
  if (grepl("mouse|mus", s)) return("mouse")
  if (grepl("human|homo", s)) return("human")
  "human"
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

load_gtf_biotypes <- function(gtf_path) {
  message("Loading gene biotypes from GTF/GFF: ", gtf_path)
  lines <- read_lines(gtf_path, progress = FALSE)
  lines <- lines[!startsWith(lines, "#")]
  # Keep gene features when present to minimize parsing overhead
  gene_lines <- lines[grepl("\tgene\t", lines)]
  if (length(gene_lines) == 0) gene_lines <- lines

  attr_col <- vapply(strsplit(gene_lines, "\t", fixed = TRUE),
                     function(x) if (length(x) >= 9) x[9] else "", character(1))
  extract_attr <- function(pattern) {
    m <- str_match(attr_col, pattern)
    m[, 2]
  }

  gid <- coalesce(extract_attr('gene_id\\s+"([^"]+)"'), extract_attr("gene_id=([^;]+)"))
  gid <- sub("\\..*$", "", str_trim(gid))
  gsym <- coalesce(
    extract_attr('gene_name\\s+"([^"]+)"'),
    extract_attr('gene_symbol\\s+"([^"]+)"'),
    extract_attr("Name=([^;]+)")
  )
  gbt <- coalesce(
    extract_attr('gene_biotype\\s+"([^"]+)"'),
    extract_attr('gene_type\\s+"([^"]+)"'),
    extract_attr("gene_biotype=([^;]+)"),
    extract_attr("gene_type=([^;]+)")
  )

  tibble(ensembl_id = gid, symbol = toupper(str_trim(gsym)), biotype = str_trim(gbt)) %>%
    filter(!is.na(biotype), nzchar(biotype))
}

build_species_biotype_lookup <- function(sp_key) {
  if (exists(sp_key, envir = biotype_db_env)) {
    return(biotype_db_env[[sp_key]])
  }

  cache_rds <- paste0("biotype_cache_", sp_key, ".rds")
  ens_map   <- new.env(hash = TRUE, parent = emptyenv())
  ens_src   <- new.env(hash = TRUE, parent = emptyenv())
  sym_map   <- new.env(hash = TRUE, parent = emptyenv())
  sym_src   <- new.env(hash = TRUE, parent = emptyenv())
  alias_map <- new.env(hash = TRUE, parent = emptyenv())
  alias_src <- new.env(hash = TRUE, parent = emptyenv())
  db_logs   <- list()
  loaded_rich <- FALSE

  record_db_log <- function(source_id, package_name, version_str, status, details = "") {
    db_logs[[length(db_logs) + 1]] <<- tibble(
      species      = sp_key,
      source       = source_id,
      package      = package_name,
      version      = version_str,
      status       = status,
      details      = details
    )
  }

  populate_maps <- function(df, source_id, is_alias = FALSE) {
    if (is.null(df) || nrow(df) == 0) return(invisible())
    if ("ensembl_id" %in% names(df)) {
      sub_e <- df %>%
        filter(!is.na(ensembl_id), nzchar(ensembl_id), !is.na(biotype), nzchar(biotype)) %>%
        distinct(ensembl_id, .keep_all = TRUE)
      if (nrow(sub_e) > 0) {
        new_e <- sub_e[!(sub_e$ensembl_id %in% names(ens_map)), , drop = FALSE]
        if (nrow(new_e) > 0) {
          list2env(setNames(as.list(new_e$biotype), new_e$ensembl_id), envir = ens_map)
          list2env(setNames(as.list(rep(source_id, nrow(new_e))), new_e$ensembl_id), envir = ens_src)
        }
      }
    }
    if ("symbol" %in% names(df)) {
      sub_s <- df %>%
        filter(!is.na(symbol), nzchar(symbol), !is.na(biotype), nzchar(biotype)) %>%
        distinct(symbol, .keep_all = TRUE)
      if (nrow(sub_s) > 0) {
        t_map <- if (is_alias) alias_map else sym_map
        t_src <- if (is_alias) alias_src else sym_src
        new_s <- sub_s[!(sub_s$symbol %in% names(t_map)), , drop = FALSE]
        if (nrow(new_s) > 0) {
          list2env(setNames(as.list(new_s$biotype), new_s$symbol), envir = t_map)
          list2env(setNames(as.list(rep(source_id, nrow(new_s))), new_s$symbol), envir = t_src)
        }
      }
    }
  }

  # 1. Optional user-supplied GTF or biotype CSV/TSV table
  if (!is.null(opt$gtf) && file.exists(opt$gtf)) {
    gtf_tbl <- load_gtf_biotypes(opt$gtf)
    populate_maps(gtf_tbl, "gtf")
    loaded_rich <- nrow(gtf_tbl) > 0
    record_db_log("gtf", basename(opt$gtf), "user_gtf", ifelse(loaded_rich, "loaded", "empty"),
                  paste0(nrow(gtf_tbl), " entries"))
  }
  if (!is.null(opt$biotype_file) && file.exists(opt$biotype_file)) {
    message("Loading custom biotype table: ", opt$biotype_file)
    bt_raw <- read_delim(opt$biotype_file, delim = NULL, show_col_types = FALSE, quote = "")
    names(bt_raw) <- tolower(str_trim(names(bt_raw)))
    c_ens <- intersect(c("ensembl_id", "ensembl_gene_id", "gene_id", "gene stable id"), names(bt_raw))[1]
    c_sym <- intersect(c("gene", "symbol", "gene_name", "external_gene_name", "mgi_symbol", "hgnc_symbol", "gene name"), names(bt_raw))[1]
    c_bt  <- intersect(c("gene_biotype", "biotype", "gene_type", "genetype", "gene type"), names(bt_raw))[1]
    if (!is.na(c_bt)) {
      cust <- tibble(
        ensembl_id = if (!is.na(c_ens)) sub("\\..*$", "", str_trim(as.character(bt_raw[[c_ens]]))) else NA_character_,
        symbol     = if (!is.na(c_sym)) toupper(str_trim(as.character(bt_raw[[c_sym]]))) else NA_character_,
        biotype    = str_trim(as.character(bt_raw[[c_bt]]))
      ) %>%
        filter(!is.na(biotype), nzchar(biotype))
      populate_maps(cust, "biotype_file")
      loaded_rich <- loaded_rich || nrow(cust) > 0
      record_db_log("biotype_file", basename(opt$biotype_file), "user_table", "loaded",
                    paste0(nrow(cust), " entries"))
    }
  }

  # 2. BioMart RDS cache (biotype_cache_<species>.rds; cache-only, no live queries)
  if (!loaded_rich && file.exists(cache_rds)) {
    cached <- tryCatch(readRDS(cache_rds), error = function(e) NULL)
    tbl <- NULL
    ver_str <- "cached"
    if (!is.null(cached) && is.data.frame(cached)) {
      tbl <- as_tibble(cached)
    } else if (!is.null(cached) && is.list(cached) && !is.null(cached$table)) {
      tbl <- as_tibble(cached$table)
      if (!is.null(cached$version)) ver_str <- as.character(cached$version)
    }
    if (!is.null(tbl) && nrow(tbl) > 0 && "biotype" %in% names(tbl)) {
      tbl <- tbl %>%
        transmute(
          ensembl_id = if ("ensembl_id" %in% names(tbl)) sub("\\..*$", "", toupper(str_trim(as.character(ensembl_id)))) else NA_character_,
          symbol     = if ("symbol" %in% names(tbl)) toupper(str_trim(as.character(symbol))) else NA_character_,
          biotype    = str_trim(as.character(biotype))
        ) %>%
        filter(!is.na(biotype), nzchar(biotype))
      message("Loaded BioMart biotype cache from ", basename(cache_rds), " (", nrow(tbl), " rows)")
      populate_maps(tbl, "biomart_cache")
      loaded_rich <- nrow(tbl) > 0
      record_db_log("biomart_cache", basename(cache_rds), ver_str, "loaded_from_cache",
                    paste0("rows=", nrow(tbl)))
    } else {
      record_db_log("biomart_cache", basename(cache_rds), "invalid", "load_error",
                    "Missing expected biotype table")
    }
  }

  if (!loaded_rich) {
    message("  WARNING: BioMart biotype cache '", cache_rds, "' not found in ", getwd(),
            " (and no --gtf / --biotype_file supplied); genes without inline biotypes will be unannotated.")
    record_db_log("biomart_cache", basename(cache_rds), "missing", "not_found",
                  paste("Expected in", getwd()))
  }

  obj <- list(
    ens_map = ens_map, ens_src = ens_src,
    sym_map = sym_map, sym_src = sym_src,
    alias_map = alias_map, alias_src = alias_src,
    db_logs = bind_rows(db_logs)
  )
  biotype_db_env[[sp_key]] <- obj
  obj
}

lookup_biotypes <- function(genes, ensembl_ids, sp_key) {
  db <- build_species_biotype_lookup(sp_key)
  n <- length(genes)
  out_bt  <- rep(NA_character_, n)
  out_src <- rep("unannotated", n)

  for (i in seq_len(n)) {
    eid <- toupper(ensembl_ids[i])
    g   <- toupper(genes[i])
    if (!is.na(eid) && nzchar(eid) && exists(eid, envir = db$ens_map)) {
      out_bt[i]  <- db$ens_map[[eid]]
      out_src[i] <- db$ens_src[[eid]]
    } else if (!is.na(g) && nzchar(g) && exists(g, envir = db$ens_map)) {
      out_bt[i]  <- db$ens_map[[g]]
      out_src[i] <- db$ens_src[[g]]
    } else if (!is.na(g) && nzchar(g) && exists(g, envir = db$sym_map)) {
      out_bt[i]  <- db$sym_map[[g]]
      out_src[i] <- db$sym_src[[g]]
    } else if (!is.na(g) && nzchar(g) && exists(g, envir = db$alias_map)) {
      out_bt[i]  <- db$alias_map[[g]]
      out_src[i] <- db$alias_src[[g]]
    }
  }
  list(biotype = out_bt, source = out_src)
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

# ---- Sample Gene & UMI Table Reader -----------------------------------------
read_sample_genes <- function(f, sp = NULL) {
  d <- read_csv(f, show_col_types = FALSE)

  gene_col <- if (opt$gene_col %in% names(d)) opt$gene_col else names(d)[1]

  umi_col <- if (opt$umi_col %in% names(d)) {
    opt$umi_col
  } else {
    cand <- names(d)[tolower(names(d)) %in% c("times_detected", "umis", "total_umis", "count", "counts", "umi")]
    if (length(cand) > 0) cand[1] else names(d)[2]
  }

  spots_col <- if (opt$spots_col %in% names(d)) {
    opt$spots_col
  } else {
    cand <- names(d)[tolower(names(d)) %in% c("n_spots", "spots", "spot_count", "nspots")]
    if (length(cand) > 0) cand[1] else NULL
  }

  biotype_col <- intersect(c("gene_biotype", "biotype", "gene_type", "genetype"), tolower(names(d)))
  bt_inline <- if (length(biotype_col) > 0) {
    as.character(d[[names(d)[match(biotype_col[1], tolower(names(d)))]]])
  } else {
    rep(NA_character_, nrow(d))
  }

  raw_genes <- as.character(d[[gene_col]])
  target_sp <- normalize_species_key(if (!is.null(opt$species)) opt$species else sp)

  # Handle mixed-species datasets (e.g. xenografts containing human and mouse RNA)
  is_mixed <- (!is.null(sp) && grepl("mixed", sp, ignore.case = TRUE)) ||
              (mean(grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE), na.rm = TRUE) > 0.05 &&
               mean(grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE), na.rm = TRUE) > 0.05)

  if (is_mixed) {
    if (!is.null(opt$mixed_species) && tolower(str_trim(opt$mixed_species)) != "auto") {
      target_sp <- normalize_species_key(opt$mixed_species)
    } else if (is.null(opt$species)) {
      target_sp <- "human"
    }

    if (target_sp == "human") {
      is_human_pfx <- grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE)
      is_mouse_pfx <- grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE)
      is_ens_human <- grepl("^ENSG\\d+", raw_genes, ignore.case = TRUE)
      is_ens_mouse <- grepl("^ENSMUSG\\d+", raw_genes, ignore.case = TRUE)
      keep_mask <- if (any(is_human_pfx)) is_human_pfx else if (any(is_ens_human)) is_ens_human else (!is_mouse_pfx & !is_ens_mouse)
      message("  Mixed-species sample ", basename(f), ": retained ", sum(keep_mask), " human genes.")
      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- sub("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", "", raw_genes[keep_mask], ignore.case = TRUE)
      bt_inline <- bt_inline[keep_mask]
    } else {
      is_mouse_pfx <- grepl("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", raw_genes, ignore.case = TRUE)
      is_human_pfx <- grepl("^(HG19|HG38|GRCH37|GRCH38|HUMAN|HS)_", raw_genes, ignore.case = TRUE)
      is_ens_mouse <- grepl("^ENSMUSG\\d+", raw_genes, ignore.case = TRUE)
      is_ens_human <- grepl("^ENSG\\d+", raw_genes, ignore.case = TRUE)
      keep_mask <- if (any(is_mouse_pfx)) is_mouse_pfx else if (any(is_ens_mouse)) is_ens_mouse else (!is_human_pfx & !is_ens_human)
      message("  Mixed-species sample ", basename(f), ": retained ", sum(keep_mask), " mouse genes.")
      d <- d[keep_mask, , drop = FALSE]
      raw_genes <- sub("^(MM10|MM39|GRCM38|GRCM39|MOUSE|MM)_", "", raw_genes[keep_mask], ignore.case = TRUE)
      bt_inline <- bt_inline[keep_mask]
    }
  }

  trim_raw <- str_trim(raw_genes)
  is_ens_raw <- grepl("^ENS(MUS)?G\\d+", trim_raw, ignore.case = TRUE)
  clean_raw <- ifelse(is_ens_raw, sub("\\..*$", "", trim_raw), trim_raw)
  ens_id_col <- ifelse(is_ens_raw, toupper(clean_raw), NA_character_)

  # Detect Ensembl species automatically if --species was not explicitly given
  if (is.null(opt$species) && any(!is.na(ens_id_col))) {
    if (mean(grepl("^ENSMUSG", ens_id_col[!is.na(ens_id_col)]), na.rm = TRUE) > 0.5) {
      target_sp <- "mouse"
    } else if (mean(grepl("^ENSG", ens_id_col[!is.na(ens_id_col)]), na.rm = TRUE) > 0.5) {
      target_sp <- "human"
    }
  }

  # Resolve Ensembl IDs to symbols via inline symbol column or ensembl_gene_cache_biomart.rds
  sym_cols <- c("gene_name", "gene_symbol", "symbol", "mgi_symbol", "external_gene_name")
  found_sym_col <- names(d)[tolower(names(d)) %in% sym_cols]
  has_inline_sym <- FALSE
  if (length(found_sym_col) > 0) {
    cand <- str_trim(as.character(d[[found_sym_col[1]]]))
    if (mean(!grepl("^ENS(MUS)?G\\d+", cand, ignore.case = TRUE), na.rm = TRUE) > 0.5) {
      gene_sym <- format_gene_symbols(ifelse(!is.na(cand) & nzchar(cand), cand, clean_raw), target_sp)
      has_inline_sym <- TRUE
    }
  }
  if (!has_inline_sym) {
    if (mean(is_ens_raw, na.rm = TRUE) > 0.3) {
      gene_sym <- format_gene_symbols(convert_ensembl_ids(clean_raw, label = basename(f)), target_sp)
    } else {
      gene_sym <- format_gene_symbols(clean_raw, target_sp)
    }
  }

  # Also capture Ensembl ID column if present separately
  ens_cols <- c("ensembl_id", "ensembl_gene_id", "gene_id")
  found_ens_col <- names(d)[tolower(names(d)) %in% ens_cols]
  if (all(is.na(ens_id_col)) && length(found_ens_col) > 0) {
    cand_e <- sub("\\..*$", "", str_trim(as.character(d[[found_ens_col[1]]])))
    ens_id_col <- ifelse(grepl("^ENS(MUS)?G\\d+", cand_e, ignore.case = TRUE), toupper(cand_e), NA_character_)
  }

  umis_val <- as.numeric(d[[umi_col]])
  spots_val <- if (!is.null(spots_col) && spots_col %in% names(d)) as.numeric(d[[spots_col]]) else rep(min_spots, nrow(d))

  df_filtered <- tibble(
    gene       = gene_sym,
    ensembl_id = ens_id_col,
    raw_bt_in  = str_trim(bt_inline),
    umis       = umis_val,
    spots      = spots_val
  ) %>%
    filter(!is.na(gene), gene != "", !is.na(umis), umis >= min_umis, !is.na(spots), spots >= min_spots) %>%
    group_by(gene) %>%
    summarise(
      ensembl_id = first(ensembl_id[!is.na(ensembl_id)], default = NA_character_),
      raw_bt_in  = first(raw_bt_in[!is.na(raw_bt_in) & nzchar(raw_bt_in)], default = NA_character_),
      umis       = sum(umis),
      spots      = max(spots),
      .groups    = "drop"
    ) %>%
    arrange(desc(umis), desc(spots))

  if (!is.null(opt$top_n)) {
    df_filtered <- slice_head(df_filtered, n = min(opt$top_n, nrow(df_filtered)))
  } else if (!is.null(opt$top_pct)) {
    pct_frac <- if (opt$top_pct > 1) opt$top_pct / 100 else opt$top_pct
    df_filtered <- slice_head(df_filtered, n = max(1, ceiling(nrow(df_filtered) * pct_frac)))
  }

  # Lookup biotypes and track exact source database per gene
  res_lk <- lookup_biotypes(df_filtered$gene, df_filtered$ensembl_id, target_sp)
  has_inline <- !is.na(df_filtered$raw_bt_in) & nzchar(df_filtered$raw_bt_in)
  raw_biotype <- ifelse(has_inline, df_filtered$raw_bt_in, res_lk$biotype)
  biotype_source <- ifelse(has_inline, "inline_column", res_lk$source)

  raw_biotype <- ifelse(is.na(raw_biotype) | !nzchar(raw_biotype), "unannotated", raw_biotype)

  df_filtered %>%
    mutate(
      raw_biotype    = raw_biotype,
      biotype_group  = factor(classify_biotype(raw_biotype), levels = biotype_levels),
      biotype_source = biotype_source,
      species_used   = target_sp
    ) %>%
    select(gene, ensembl_id, umis, spots, raw_biotype, biotype_group, biotype_source, species_used)
}

# =============================================================================
# PART 1: PER-TISSUE COMPUTATION & HORIZONTAL BAR CHARTS
# =============================================================================
all_sample_biotypes <- list()
all_platform_biotypes <- list()
all_sample_source_counts <- list()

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

  if (nrow(sel) < 1) {
    message("No matching samples for tissue ", tt, "; skipping.")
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
    mutate(platform = as.character(platform))

  # Compute per-sample biotype gene and UMI percentages
  sample_grouped_list       <- vector("list", nrow(sel))
  sample_raw_list           <- vector("list", nrow(sel))
  sample_source_counts_list <- vector("list", nrow(sel))

  for (i in seq_len(nrow(sel))) {
    g_tbl <- read_sample_genes(sel$file[i], sel$species[i])
    tot_genes <- nrow(g_tbl)
    tot_umis  <- sum(g_tbl$umis, na.rm = TRUE)

    if (tot_genes == 0 || tot_umis <= 0) {
      message("  Notice: Sample ", sel$sample_id[i], " has 0 detected genes; skipped.")
      next
    }

    # Grouped biotype percentages (complete over all 7 levels so absent biotypes = 0%)
    s_grp <- g_tbl %>%
      group_by(biotype_group) %>%
      summarise(
        n_genes = n(),
        umis    = sum(umis, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      complete(biotype_group = factor(biotype_levels, levels = biotype_levels),
               fill = list(n_genes = 0L, umis = 0)) %>%
      mutate(
        tissue_type = tt,
        sample_id   = sel$sample_id[i],
        platform    = sel$platform[i],
        total_genes = tot_genes,
        total_umis  = tot_umis,
        pct_genes   = (n_genes / tot_genes) * 100,
        pct_umis    = (umis / tot_umis) * 100
      ) %>%
      select(tissue_type, sample_id, platform, biotype_group,
             n_genes, total_genes, pct_genes, umis, total_umis, pct_umis)

    # Raw biotype breakdown
    s_raw <- g_tbl %>%
      group_by(raw_biotype) %>%
      summarise(
        n_genes = n(),
        umis    = sum(umis, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(
        tissue_type = tt,
        sample_id   = sel$sample_id[i],
        platform    = sel$platform[i],
        total_genes = tot_genes,
        total_umis  = tot_umis,
        pct_genes   = (n_genes / tot_genes) * 100,
        pct_umis    = (umis / tot_umis) * 100
      ) %>%
      select(tissue_type, sample_id, platform, raw_biotype,
             n_genes, total_genes, pct_genes, umis, total_umis, pct_umis)

    sample_grouped_list[[i]] <- s_grp
    sample_raw_list[[i]]     <- s_raw
    sample_source_counts_list[[i]] <- g_tbl %>%
      count(biotype_source, name = "n") %>%
      pivot_wider(names_from = biotype_source, values_from = n, values_fill = 0L) %>%
      mutate(
        tissue_type  = tt,
        sample_id    = sel$sample_id[i],
        platform     = sel$platform[i],
        species_used = first(g_tbl$species_used),
        total_genes  = tot_genes
      )
  }

  sample_grp_df <- bind_rows(compact(sample_grouped_list))
  sample_raw_df <- bind_rows(compact(sample_raw_list))
  sample_src_df <- bind_rows(compact(sample_source_counts_list))
  if (nrow(sample_grp_df) == 0) {
    message("No valid samples after filtering for tissue ", tt, "; skipping.")
    next
  }

  # Zero-fill raw biotypes across all raw biotypes seen in this tissue before taking replicate means
  all_raw_bt_tt <- sort(unique(sample_raw_df$raw_biotype))
  sample_raw_complete <- sample_raw_df %>%
    group_by(tissue_type, sample_id, platform, total_genes, total_umis) %>%
    complete(raw_biotype = all_raw_bt_tt, fill = list(n_genes = 0L, umis = 0, pct_genes = 0, pct_umis = 0)) %>%
    ungroup()

  # Collapse per-sample percentages into per-platform averages over replicates
  plat_grp_df <- sample_grp_df %>%
    group_by(tissue_type, platform, biotype_group) %>%
    summarise(
      n_samples      = n_distinct(sample_id),
      mean_n_genes   = mean(n_genes, na.rm = TRUE),
      mean_pct_genes = mean(pct_genes, na.rm = TRUE),
      sd_pct_genes   = sd(pct_genes, na.rm = TRUE),
      mean_umis      = mean(umis, na.rm = TRUE),
      mean_pct_umis  = mean(pct_umis, na.rm = TRUE),
      sd_pct_umis    = sd(pct_umis, na.rm = TRUE),
      .groups        = "drop"
    )

  plat_raw_df <- sample_raw_complete %>%
    group_by(tissue_type, platform, raw_biotype) %>%
    summarise(
      n_samples      = n_distinct(sample_id),
      mean_n_genes   = mean(n_genes, na.rm = TRUE),
      mean_pct_genes = mean(pct_genes, na.rm = TRUE),
      sd_pct_genes   = sd(pct_genes, na.rm = TRUE),
      mean_umis      = mean(umis, na.rm = TRUE),
      mean_pct_umis  = mean(pct_umis, na.rm = TRUE),
      sd_pct_umis    = sd(pct_umis, na.rm = TRUE),
      .groups        = "drop"
    )

  # Export per-tissue CSVs
  write_csv(sample_grp_df, file.path(opt$out_dir, "Per_Tissue", paste0("sample_biotypes_", safe, filter_tag, ".csv")))
  write_csv(plat_grp_df, file.path(opt$out_dir, "Per_Tissue", paste0("platform_biotypes_", safe, filter_tag, ".csv")))
  write_csv(sample_raw_df, file.path(opt$out_dir, "Per_Tissue", paste0("sample_biotypes_raw_", safe, filter_tag, ".csv")))
  write_csv(plat_raw_df, file.path(opt$out_dir, "Per_Tissue", paste0("platform_biotypes_raw_", safe, filter_tag, ".csv")))

  all_sample_biotypes[[tt]]      <- sample_grp_df
  all_platform_biotypes[[tt]]    <- plat_grp_df
  all_sample_source_counts[[tt]] <- sample_src_df

  # ---- Plot Horizontal Stacked Bar Charts (1 figure per tissue type) ----
  # Drop biotypes that are 0% across all platforms in this tissue for a cleaner legend
  present_bt <- plat_grp_df %>%
    group_by(biotype_group) %>%
    summarise(max_pct = max(c(mean_pct_genes, mean_pct_umis), na.rm = TRUE), .groups = "drop") %>%
    filter(max_pct > 0) %>%
    pull(biotype_group) %>%
    as.character()
  bt_keep <- biotype_levels[biotype_levels %in% present_bt]

  # Order platforms: user --platforms order (reversed for top-to-bottom), or descending Protein-coding UMI %
  plat_counts <- plat_grp_df %>% distinct(platform, n_samples)
  if (!is.null(opt$platforms)) {
    p_ord <- rev(intersect(P, plat_counts$platform))
  } else {
    p_ord <- plat_grp_df %>%
      filter(biotype_group == "Protein-coding") %>%
      arrange(mean_pct_umis, mean_pct_genes, platform) %>%
      pull(platform)
    p_ord <- c(setdiff(plat_counts$platform, p_ord), p_ord)
  }

  plat_labels <- setNames(
    paste0(plat_counts$platform, " (n=", plat_counts$n_samples, ")"),
    plat_counts$platform
  )

  plot_long <- plat_grp_df %>%
    filter(as.character(biotype_group) %in% bt_keep) %>%
    mutate(
      biotype_group = factor(as.character(biotype_group), levels = bt_keep),
      platform      = factor(platform, levels = p_ord)
    ) %>%
    pivot_longer(
      cols      = c(mean_pct_genes, mean_pct_umis),
      names_to  = "metric",
      values_to = "pct_mean"
    ) %>%
    mutate(
      metric_label = factor(
        if_else(metric == "mean_pct_genes", "% of Detected Genes", "% of Total UMIs"),
        levels = c("% of Detected Genes", "% of Total UMIs")
      ),
      lbl_txt = if_else(pct_mean >= 10, sprintf("%.1f%%", pct_mean), ""),
      lbl_col = unname(biotype_text_col[as.character(biotype_group)])
    )

  n_p_tt <- length(p_ord)
  sz_h <- max(4.5, 0.36 * n_p_tt + 2.5)
  max_x <- max(100, plot_long %>%
                 group_by(platform, metric_label) %>%
                 summarise(s = sum(pct_mean, na.rm = TRUE), .groups = "drop") %>%
                 pull(s) %>%
                 max(na.rm = TRUE))

  g <- ggplot(plot_long, aes(x = pct_mean, y = platform, fill = biotype_group, group = biotype_group)) +
    geom_col(width = 0.72, colour = "white", linewidth = 0.25,
             position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = lbl_txt, colour = lbl_col),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = 2.6, fontface = "bold", show.legend = FALSE) +
    scale_colour_identity() +
    scale_fill_manual(values = biotype_palette[bt_keep], name = "Gene Biotype") +
    scale_y_discrete(labels = plat_labels) +
    scale_x_continuous(limits = c(0, max_x * 1.01), breaks = seq(0, 100, 20),
                       expand = expansion(mult = c(0, 0.02))) +
    facet_wrap(~ metric_label, ncol = 2) +
    labs(
      title    = paste0("Gene Biotype Composition by Platform: ", tt),
      subtitle = paste0("Mean percentage across replicates per platform (", filter_desc,
                        "; min_umis=", min_umis, ", min_spots=", min_spots, ")."),
      x        = "Mean Percentage (%)",
      y        = "Platform"
    ) +
    theme_minimal(base_size = 10) +
    theme(
      axis.text.y        = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.text.x        = element_text(size = 8.5, face = "bold", colour = "grey15"),
      axis.title         = element_text(size = 9.5, face = "bold"),
      strip.background   = element_rect(fill = "grey92", colour = "grey60"),
      strip.text         = element_text(size = 9.5, face = "bold", colour = "grey15"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      legend.position    = "top",
      legend.title       = element_text(size = 8.5, face = "bold"),
      legend.text        = element_text(size = 8.0),
      plot.title         = element_text(size = 12.0, face = "bold"),
      plot.subtitle      = element_text(size = 8.0, colour = "grey30")
    )

  out_base <- file.path(opt$out_dir, paste0("biotypes_", safe, filter_tag))
  ggsave(paste0(out_base, ".png"), g, width = 12.5, height = sz_h, dpi = 300, bg = "white", limitsize = FALSE)
  ggsave(paste0(out_base, ".pdf"), g, width = 12.5, height = sz_h, limitsize = FALSE)
  message("Saved biotype horizontal bar plot: ", out_base, ".(png|pdf)")
}

# =============================================================================
# PART 2: MASTER COMBINED TABLES & ANNOTATION DATABASE LOG FILE
# =============================================================================
if (length(all_sample_biotypes) > 0) {
  master_samples   <- bind_rows(all_sample_biotypes)
  master_platforms <- bind_rows(all_platform_biotypes)
  write_csv(master_samples, file.path(opt$out_dir, paste0("sample_biotypes_all_tissues", filter_tag, ".csv")))
  write_csv(master_platforms, file.path(opt$out_dir, paste0("platform_biotypes_all_tissues", filter_tag, ".csv")))

  # Build per-sample annotation source counts table
  source_order <- c("inline_column", "gtf", "biotype_file", "biomart_cache", "biomart", "unannotated")
  src_master <- bind_rows(all_sample_source_counts)
  meta_cols <- c("tissue_type", "sample_id", "platform", "species_used", "total_genes")
  src_cols <- setdiff(names(src_master), meta_cols)
  ordered_src_cols <- c(intersect(source_order, src_cols), setdiff(src_cols, source_order))
  src_master <- src_master %>%
    select(all_of(meta_cols), all_of(ordered_src_cols)) %>%
    mutate(across(all_of(ordered_src_cols), ~ replace_na(.x, 0L)))

  src_csv_path <- file.path(opt$out_dir, paste0("biotype_annotation_counts_per_sample", filter_tag, ".csv"))
  write_csv(src_master, src_csv_path)

  # Collect BioMart cache file status and loaded source logs
  load_ensembl_cache()
  cf_vec <- c(cache_file, "biotype_cache_mouse.rds", "biotype_cache_human.rds")
  cache_files_df <- tibble(
    file_name = cf_vec,
    present   = file.exists(cf_vec)
  )

  all_db_logs <- map_dfr(ls(biotype_db_env), function(sp_k) {
    biotype_db_env[[sp_k]]$db_logs
  })

  # Overall totals across all samples
  total_all_genes <- sum(src_master$total_genes)
  totals_summary <- tibble(
    source  = ordered_src_cols,
    n_genes = vapply(ordered_src_cols, function(col) sum(src_master[[col]]), numeric(1)),
    pct_of_all_sample_genes = round((n_genes / total_all_genes) * 100, 2)
  )

  # Write separate human-readable annotation log file
  log_path <- file.path(opt$out_dir, paste0("biotype_annotation_log", filter_tag, ".log"))
  old_w <- getOption("width")
  log_lines <- tryCatch({
    options(width = 1000)
    c(
      "================================================================================",
      "Gene Biotype Cache Coverage & Per-Sample Annotation Log",
      "================================================================================",
      paste0("Timestamp:          ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
      paste0("R version:          ", R.version.string),
      paste0("Working directory:  ", getwd()),
      paste0("Gene filter:        ", filter_desc, " (min_umis=", min_umis, ", min_spots=", min_spots, ")"),
      paste0("Total samples:      ", nrow(src_master)),
      "",
      "--- 1. BioMart Cache Files ---",
      capture.output(print(as.data.frame(cache_files_df), row.names = FALSE, right = FALSE)),
      "",
      "--- 2. Annotation Sources Loaded Per Species ---",
      if (nrow(all_db_logs) > 0) {
        capture.output(print(as.data.frame(all_db_logs), row.names = FALSE, right = FALSE))
      } else {
        "(No external databases queried)"
      },
      "",
      "--- 3. Total Genes Filled In Across All Samples By Source ---",
      capture.output(print(as.data.frame(totals_summary), row.names = FALSE, right = FALSE)),
      "",
      "--- 4. Number of Genes Filled In By Each Database Per Sample ---",
      capture.output(print(as.data.frame(src_master), row.names = FALSE, right = FALSE)),
      "================================================================================"
    )
  }, finally = options(width = old_w))
  write_lines(log_lines, log_path)
  message("Saved annotation database version & coverage log: ", log_path)
} else {
  stop("No tissues produced valid biotype results.")
}

message("\n========================================================")
message("Gene Biotype Analysis Complete!")
message("Results saved in: ", opt$out_dir)
message("  * Per-tissue horizontal bar charts: biotypes_<tissue>", filter_tag, ".(png|pdf)")
message("  * Master sample & platform tables:  sample_biotypes_all_tissues", filter_tag, ".csv, platform_biotypes_all_tissues", filter_tag, ".csv")
message("  * Annotation DB log & source CSV:   biotype_annotation_log", filter_tag, ".log, biotype_annotation_counts_per_sample", filter_tag, ".csv")
message("  * Per-tissue raw & grouped tables:  Per_Tissue/")
message("========================================================\n")
