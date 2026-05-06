############################################################
# 12_GSE218184_processing_pilot_pseudobulk.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Format-specific processing pilot for GSE218184.
#
# Role:
#   Supportive independent pseudo-bulk layer for primitive/LSC-
#   enriched CML vs non-CML/control candidate samples.
#
# Critical limitations:
#   - No response analysis.
#   - No per-cell statistics.
#   - No definitive LSC validation claim.
#
# Why this script exists:
#   Prior feasibility audit found matrix/features/barcodes, but
#   CFVI coverage was 0%, likely because the feature parser selected
#   the Ensembl-ID column instead of the gene-symbol column.
#
# This script:
#   1) Extracts all RAW tar members.
#   2) Builds a robust 10x matrix/features/barcodes file map.
#   3) Selects the feature column by overlap with required genes.
#   4) Reads matrices and builds sample-level pseudo-bulk.
#   5) Computes CFVI/module gene coverage.
#   6) Scores core ferroptosis/redox modules.
#   7) Compares CML vs non-CML/control candidate samples.
#   8) Writes a Go/No-Go decision for manuscript use.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"
GSE <- "GSE218184"

RAW_TAR <- file.path(
  ROOT,
  "data_raw",
  "single_cell",
  GSE,
  "downloads",
  "manual",
  "GSE218184_RAW.tar"
)

EXTRACT_DIR <- file.path(
  ROOT,
  "data_raw",
  "single_cell",
  GSE,
  "extracted_all_raw"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE218184_processing_pilot"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "single_cell",
  "GSE218184_pilot"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "single_cell",
  "GSE218184_pilot"
)

GENE_REQUIREMENTS_CSV <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "scRNA_feasibility",
  "01_cfvi_module_gene_requirements.csv"
)

CFVI_MODEL_PATH <- file.path(
  ROOT,
  "data_processed",
  "bulk",
  "CFVI_v1_model_GSE279135.rds"
)

CORE_MODULES <- c(
  "FRG_Driver_core",
  "FRG_Suppressor_core",
  "Iron_Metabolism_core",
  "Antioxidant_GPX4_axis",
  "Lipid_Peroxidation_core",
  "GSH_NADPH_axis"
)

MIN_MODULE_GENES_FOR_SCORE <- 3
MAKE_PLOTS <- TRUE
SAVE_RDS_OBJECTS <- TRUE

############################################################
# 1. Helpers
############################################################

now_chr <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
}

make_line <- function(char = "-", n = 78) {
  paste(rep(char, n), collapse = "")
}

stop_clear <- function(msg) {
  stop(paste0("\n\n[FATAL] ", msg, "\n"), call. = FALSE)
}

collapse_vec <- function(x, n = 40) {
  if (is.null(x)) return("")
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return("")
  x <- unique(x)
  if (length(x) > n) {
    paste(c(head(x, n), paste0("...(+", length(x) - n, " more)")), collapse = "; ")
  } else {
    paste(x, collapse = "; ")
  }
}

rbind_fill <- function(lst) {
  lst <- lst[!vapply(lst, is.null, logical(1))]
  if (length(lst) == 0) return(data.frame())
  all_names <- unique(unlist(lapply(lst, names)))
  fixed <- lapply(lst, function(d) {
    for (nm in setdiff(all_names, names(d))) d[[nm]] <- NA
    d[, all_names, drop = FALSE]
  })
  do.call(rbind, fixed)
}

normalize_path_safe <- function(path) {
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

rel_path_safe <- function(path) {
  np <- normalize_path_safe(path)
  nr <- normalize_path_safe(ROOT)
  if (startsWith(tolower(np), tolower(nr))) {
    out <- substring(np, nchar(nr) + 1)
    out <- sub("^/", "", out)
    return(out)
  }
  np
}

safe_list_files <- function(dir_paths, recursive = TRUE, full.names = TRUE) {
  dir_paths <- dir_paths[dir.exists(dir_paths)]
  if (length(dir_paths) == 0) return(character(0))
  unique(unlist(lapply(dir_paths, function(d) {
    list.files(d, recursive = recursive, full.names = full.names, include.dirs = FALSE)
  })))
}

write_csv_safe <- function(df, filename) {
  out <- file.path(OUT_DIR, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", filename, " | rows: ", nrow(df))
  invisible(out)
}

fmt_bytes <- function(x) {
  if (length(x) == 0 || is.na(x)) return(NA_character_)
  units <- c("B", "KB", "MB", "GB", "TB")
  i <- 1
  x2 <- as.numeric(x)
  while (!is.na(x2) && x2 >= 1024 && i < length(units)) {
    x2 <- x2 / 1024
    i <- i + 1
  }
  paste0(round(x2, 2), " ", units[i])
}

strip_gz_ext <- function(x) {
  b <- basename(x)
  b <- sub("\\.gz$", "", b, ignore.case = TRUE)
  b
}

sample_stem_from_file <- function(x) {
  b <- strip_gz_ext(x)
  b <- sub("_matrix\\.mtx$", "", b, ignore.case = TRUE)
  b <- sub("_features\\.tsv$", "", b, ignore.case = TRUE)
  b <- sub("_barcodes\\.tsv$", "", b, ignore.case = TRUE)
  b <- sub("_genes\\.tsv$", "", b, ignore.case = TRUE)
  b <- sub("_cells\\.tsv$", "", b, ignore.case = TRUE)
  b <- sub("_metadata\\.tsv$", "", b, ignore.case = TRUE)
  b
}

infer_geo_accession <- function(x) {
  y <- basename(x)
  m <- regmatches(y, regexpr("GSM[0-9]+", y, ignore.case = TRUE, perl = TRUE))
  if (length(m) == 0 || is.na(m) || m == "") return(NA_character_)
  toupper(m)
}

infer_subject_id <- function(stem) {
  x <- stem
  x <- sub("^GSM[0-9]+_", "", x, ignore.case = TRUE)
  x
}

infer_group <- function(stem) {
  x <- toupper(stem)
  
  if (grepl("NONCML|PGT", x)) {
    return("NonCML_control_candidate")
  }
  
  if (grepl("CML", x)) {
    return("CML_candidate")
  }
  
  NA_character_
}

infer_group_short <- function(stem) {
  x <- infer_group(stem)
  
  if (identical(x, "CML_candidate")) return("CML")
  if (identical(x, "NonCML_control_candidate")) return("NonCML")
  
  NA_character_
}

safe_read_lines <- function(path) {
  con <- NULL
  out <- character(0)
  
  tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
    } else {
      con <- file(path, "rt")
    }
    
    out <- readLines(con, warn = FALSE)
  }, error = function(e) {
    out <<- character(0)
  }, finally = {
    if (!is.null(con)) close(con)
  })
  
  out
}

safe_read_table_no_header <- function(path, nrows = -1) {
  con <- NULL
  
  out <- tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
    } else {
      con <- file(path, "rt")
    }
    
    utils::read.table(
      con,
      sep = "\t",
      header = FALSE,
      quote = "",
      comment.char = "",
      stringsAsFactors = FALSE,
      fill = TRUE,
      nrows = nrows
    )
  }, error = function(e) {
    NULL
  }, finally = {
    if (!is.null(con)) close(con)
  })
  
  if (is.null(out)) return(data.frame())
  colnames(out) <- paste0("V", seq_len(ncol(out)))
  out
}

read_mtx_gz_safe <- function(path) {
  con <- NULL
  
  m <- tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
      Matrix::readMM(con)
    } else {
      Matrix::readMM(path)
    }
  }, error = function(e) {
    attr(NULL, "error_message") <- conditionMessage(e)
    NULL
  }, finally = {
    if (!is.null(con)) close(con)
  })
  
  m
}

standardize_gene <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', "", x, fixed = TRUE)
  toupper(x)
}

get_field <- function(obj, candidates) {
  if (is.null(obj)) return(NULL)
  nms <- names(obj)
  if (is.null(nms)) return(NULL)
  idx <- match(candidates, nms, nomatch = 0)
  idx <- idx[idx > 0]
  if (length(idx) == 0) return(NULL)
  obj[[idx[1]]]
}

make_named_numeric <- function(x, fallback_names = NULL) {
  if (is.null(x)) return(NULL)
  
  if (is.data.frame(x)) {
    gene_col <- intersect(c("gene", "Gene", "symbol", "Symbol", "genes", "Genes"), colnames(x))
    loading_col <- intersect(
      c("loading", "Loading", "loadings", "PC1", "PC1_loading", "loadings_pc1", "loadings_PC1"),
      colnames(x)
    )
    
    if (length(loading_col) > 0) {
      v <- suppressWarnings(as.numeric(x[[loading_col[1]]]))
      if (length(gene_col) > 0) names(v) <- standardize_gene(x[[gene_col[1]]])
      return(v)
    }
  }
  
  if (is.matrix(x)) {
    v <- suppressWarnings(as.numeric(x[, 1]))
    if (!is.null(rownames(x))) names(v) <- standardize_gene(rownames(x))
    return(v)
  }
  
  v <- suppressWarnings(as.numeric(unlist(x)))
  
  if (!is.null(names(unlist(x)))) {
    names(v) <- standardize_gene(names(unlist(x)))
  } else if (!is.null(fallback_names) && length(fallback_names) == length(v)) {
    names(v) <- standardize_gene(fallback_names)
  }
  
  v
}

scale_rows_clean <- function(mat) {
  mat <- as.matrix(mat)
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- apply(mat, 1, stats::sd, na.rm = TRUE)
  keep <- !is.na(sdv) & sdv > 0
  
  z <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  z[keep, ] <- sweep(mat[keep, , drop = FALSE], 1, mu[keep], "-")
  z[keep, ] <- sweep(z[keep, , drop = FALSE], 1, sdv[keep], "/")
  
  attr(z, "variable_gene_keep") <- keep
  z
}

safe_wilcox_two_group <- function(value, group, group_a = "NonCML", group_b = "CML") {
  keep <- !is.na(value) & !is.na(group) & group %in% c(group_a, group_b)
  value <- as.numeric(value[keep])
  group <- as.character(group[keep])
  
  if (length(unique(group)) < 2) return(NA_real_)
  
  a <- value[group == group_a]
  b <- value[group == group_b]
  
  if (length(a) < 1 || length(b) < 1) return(NA_real_)
  
  tryCatch(
    stats::wilcox.test(b, a, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

cohen_d_unpaired <- function(x_cml, x_ctrl) {
  x_cml <- x_cml[!is.na(x_cml)]
  x_ctrl <- x_ctrl[!is.na(x_ctrl)]
  
  if (length(x_cml) < 2 || length(x_ctrl) < 2) return(NA_real_)
  
  s1 <- stats::sd(x_cml)
  s0 <- stats::sd(x_ctrl)
  
  if (is.na(s1) || is.na(s0)) return(NA_real_)
  
  sp <- sqrt(((length(x_cml) - 1) * s1^2 + (length(x_ctrl) - 1) * s0^2) / (length(x_cml) + length(x_ctrl) - 2))
  
  if (is.na(sp) || sp == 0) return(NA_real_)
  
  (mean(x_cml) - mean(x_ctrl)) / sp
}

save_dual_plot <- function(plot_obj, stem, width = 8, height = 5) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  
  png_path <- file.path(FIG_OUT_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_OUT_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = 320)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height)
  
  log_msg("[WRITE] plot: ", rel_path_safe(png_path))
  log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  
  invisible(TRUE)
}

############################################################
# 2. Preconditions
############################################################

if (!dir.exists(ROOT)) stop_clear("Project root does not exist.")
if (!file.exists(RAW_TAR)) stop_clear(paste0("Missing RAW tar:\n", RAW_TAR))
if (!file.exists(GENE_REQUIREMENTS_CSV)) stop_clear(paste0("Missing gene requirements:\n", GENE_REQUIREMENTS_CSV))
if (!file.exists(CFVI_MODEL_PATH)) stop_clear(paste0("Missing CFVI model:\n", CFVI_MODEL_PATH))

if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop_clear("Package Matrix is required but not available.")
}

dir.create(EXTRACT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_GSE218184_processing_pilot_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

############################################################
# 3. Start
############################################################

log_msg(make_line("="))
log_msg("GSE218184 PROCESSING PILOT: SUPPORTIVE PSEUDO-BULK")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("RAW_TAR: ", RAW_TAR)
log_msg("EXTRACT_DIR: ", EXTRACT_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Extract all raw members
############################################################

log_msg("[STEP 1] Extracting/listing RAW tar members...")

raw_members <- tryCatch(
  utils::untar(RAW_TAR, list = TRUE),
  error = function(e) {
    stop_clear(paste0("Could not list RAW tar: ", conditionMessage(e)))
  }
)

raw_manifest <- data.frame(
  member = raw_members,
  file_name = basename(raw_members),
  stringsAsFactors = FALSE
)

raw_manifest$file_type <- ifelse(
  grepl("_matrix\\.mtx\\.gz$", raw_manifest$file_name, ignore.case = TRUE),
  "matrix",
  ifelse(
    grepl("_features\\.tsv\\.gz$", raw_manifest$file_name, ignore.case = TRUE),
    "features",
    ifelse(
      grepl("_barcodes\\.tsv\\.gz$", raw_manifest$file_name, ignore.case = TRUE),
      "barcodes",
      "other"
    )
  )
)

write_csv_safe(raw_manifest, "00_raw_tar_manifest.csv")

existing_files <- safe_list_files(EXTRACT_DIR, recursive = TRUE, full.names = TRUE)

if (length(existing_files) < length(raw_members)) {
  log_msg("[EXTRACT] Extracting RAW tar to: ", EXTRACT_DIR)
  utils::untar(RAW_TAR, exdir = EXTRACT_DIR)
} else {
  log_msg("[SKIP] Extraction directory already has files: ", length(existing_files))
}

extracted_files <- safe_list_files(EXTRACT_DIR, recursive = TRUE, full.names = TRUE)

log_msg("[INFO] Extracted/local files: ", length(extracted_files))

############################################################
# 5. Build file map
############################################################

log_msg("[STEP 2] Building sample file map...")

matrix_files <- extracted_files[grepl("_matrix\\.mtx\\.gz$", basename(extracted_files), ignore.case = TRUE)]
feature_files <- extracted_files[grepl("_features\\.tsv\\.gz$", basename(extracted_files), ignore.case = TRUE)]
barcode_files <- extracted_files[grepl("_barcodes\\.tsv\\.gz$", basename(extracted_files), ignore.case = TRUE)]

stems <- sort(unique(c(
  vapply(matrix_files, sample_stem_from_file, character(1)),
  vapply(feature_files, sample_stem_from_file, character(1)),
  vapply(barcode_files, sample_stem_from_file, character(1))
)))

file_map_rows <- list()

for (stem in stems) {
  mtx <- matrix_files[vapply(matrix_files, sample_stem_from_file, character(1)) == stem]
  feat <- feature_files[vapply(feature_files, sample_stem_from_file, character(1)) == stem]
  bc <- barcode_files[vapply(barcode_files, sample_stem_from_file, character(1)) == stem]
  
  file_map_rows[[length(file_map_rows) + 1]] <- data.frame(
    sample_stem = stem,
    geo_accession = infer_geo_accession(stem),
    subject_id = infer_subject_id(stem),
    disease_group = infer_group(stem),
    disease_group_short = infer_group_short(stem),
    matrix_path = ifelse(length(mtx) > 0, mtx[1], NA_character_),
    features_path = ifelse(length(feat) > 0, feat[1], NA_character_),
    barcodes_path = ifelse(length(bc) > 0, bc[1], NA_character_),
    n_matrix_files = length(mtx),
    n_feature_files = length(feat),
    n_barcode_files = length(bc),
    stringsAsFactors = FALSE
  )
}

file_map <- rbind_fill(file_map_rows)

file_map_out <- file_map
for (cc in c("matrix_path", "features_path", "barcodes_path")) {
  file_map_out[[cc]] <- vapply(file_map_out[[cc]], function(x) {
    ifelse(is.na(x) || x == "", NA_character_, rel_path_safe(x))
  }, character(1))
}

write_csv_safe(file_map_out, "01_file_map.csv")

log_msg("[INFO] sample rows: ", nrow(file_map))
log_msg("[INFO] matrix files mapped: ", sum(!is.na(file_map$matrix_path)))
log_msg("[INFO] feature files mapped: ", sum(!is.na(file_map$features_path)))
log_msg("[INFO] barcode files mapped: ", sum(!is.na(file_map$barcodes_path)))
log_msg("[INFO] groups: ", collapse_vec(unique(file_map$disease_group_short), n = 20))

if (nrow(file_map) == 0) stop_clear("No valid sample file map could be built.")

############################################################
# 6. Load gene requirements and CFVI model
############################################################

log_msg("[STEP 3] Loading gene requirements and CFVI model...")

gene_req_all <- utils::read.csv(GENE_REQUIREMENTS_CSV, stringsAsFactors = FALSE, check.names = FALSE)
gene_req_all$module <- as.character(gene_req_all$module)
gene_req_all$gene <- standardize_gene(gene_req_all$gene)

gene_req_core <- unique(gene_req_all[
  gene_req_all$module %in% c("CFVI_v1_75", CORE_MODULES) &
    !is.na(gene_req_all$gene) &
    gene_req_all$gene != "",
  c("module", "gene")
])

required_genes_all <- unique(gene_req_core$gene)

cfvi_model <- readRDS(CFVI_MODEL_PATH)

cfvi_genes <- get_field(cfvi_model, c("genes", "input_genes", "cfvi_genes", "gene_symbols"))
cfvi_genes <- standardize_gene(unique(as.character(unlist(cfvi_genes))))
cfvi_genes <- cfvi_genes[!is.na(cfvi_genes) & cfvi_genes != ""]

load_raw <- get_field(cfvi_model, c("loadings_pc1", "loadings_PC1", "pc1_loadings", "PC1_loadings", "loadings"))
cfvi_loadings <- make_named_numeric(load_raw, fallback_names = cfvi_genes)
cfvi_loadings <- cfvi_loadings[!is.na(cfvi_loadings)]

if ((is.null(names(cfvi_loadings)) || all(names(cfvi_loadings) == "")) &&
    length(cfvi_loadings) == length(cfvi_genes)) {
  names(cfvi_loadings) <- cfvi_genes
}

log_msg("[INFO] core scoring genes required: ", length(required_genes_all))
log_msg("[INFO] CFVI model genes: ", length(cfvi_genes))
log_msg("[INFO] CFVI loadings: ", length(cfvi_loadings))

############################################################
# 7. Feature-column selection and gene coverage
############################################################

log_msg("[STEP 4] Selecting gene-symbol columns from feature files...")

feature_column_rows <- list()
feature_gene_list <- list()

for (i in seq_len(nrow(file_map))) {
  stem <- file_map$sample_stem[i]
  fp <- file_map$features_path[i]
  
  dat <- safe_read_table_no_header(fp)
  
  if (nrow(dat) == 0) {
    feature_column_rows[[length(feature_column_rows) + 1]] <- data.frame(
      sample_stem = stem,
      feature_read_status = "FAILED",
      n_rows = 0,
      n_cols = 0,
      selected_col = NA_integer_,
      selected_col_overlap_required_genes = NA_integer_,
      selected_col_overlap_CFVI = NA_integer_,
      selected_col_preview = "",
      stringsAsFactors = FALSE
    )
    next
  }
  
  col_scores <- lapply(seq_len(ncol(dat)), function(j) {
    vals <- standardize_gene(dat[[j]])
    vals <- vals[!is.na(vals) & vals != ""]
    
    data.frame(
      col = j,
      n_unique_values = length(unique(vals)),
      overlap_required_genes = length(intersect(unique(vals), required_genes_all)),
      overlap_CFVI = length(intersect(unique(vals), cfvi_genes)),
      preview = collapse_vec(head(unique(vals), 10), n = 10),
      stringsAsFactors = FALSE
    )
  })
  
  col_scores <- do.call(rbind, col_scores)
  col_scores$total_overlap <- col_scores$overlap_required_genes + col_scores$overlap_CFVI
  
  selected_col <- col_scores$col[which.max(col_scores$total_overlap)]
  
  # If all overlaps are zero, fall back to 2nd column for 10x features.tsv.
  if (max(col_scores$total_overlap, na.rm = TRUE) == 0 && ncol(dat) >= 2) {
    selected_col <- 2
  }
  
  genes <- standardize_gene(dat[[selected_col]])
  genes <- genes[!is.na(genes) & genes != ""]
  
  feature_gene_list[[stem]] <- genes
  
  selected_row <- col_scores[col_scores$col == selected_col, , drop = FALSE]
  
  feature_column_rows[[length(feature_column_rows) + 1]] <- data.frame(
    sample_stem = stem,
    feature_read_status = "READ_OK",
    n_rows = nrow(dat),
    n_cols = ncol(dat),
    selected_col = selected_col,
    selected_col_overlap_required_genes = selected_row$overlap_required_genes[1],
    selected_col_overlap_CFVI = selected_row$overlap_CFVI[1],
    selected_col_preview = selected_row$preview[1],
    all_column_overlap_summary = paste(
      paste0(
        "V", col_scores$col,
        ":req=", col_scores$overlap_required_genes,
        ",cfvi=", col_scores$overlap_CFVI
      ),
      collapse = "; "
    ),
    stringsAsFactors = FALSE
  )
}

feature_column_df <- rbind_fill(feature_column_rows)
write_csv_safe(feature_column_df, "02_feature_column_selection.csv")

coverage_rows <- list()

for (stem in names(feature_gene_list)) {
  genes <- unique(feature_gene_list[[stem]])
  
  for (mod in unique(gene_req_core$module)) {
    req <- unique(gene_req_core$gene[gene_req_core$module == mod])
    overlap <- intersect(req, genes)
    
    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      sample_stem = stem,
      module = mod,
      n_required = length(req),
      n_detected = length(overlap),
      pct_detected = ifelse(length(req) > 0, round(100 * length(overlap) / length(req), 2), NA_real_),
      detected_genes_preview = collapse_vec(overlap, n = 40),
      missing_genes_preview = collapse_vec(setdiff(req, genes), n = 40),
      stringsAsFactors = FALSE
    )
  }
}

coverage_df <- rbind_fill(coverage_rows)
write_csv_safe(coverage_df, "03_gene_coverage_by_sample.csv")

cfvi_cov <- coverage_df[coverage_df$module == "CFVI_v1_75", , drop = FALSE]

best_cfvi_cov <- if (nrow(cfvi_cov) > 0) max(cfvi_cov$pct_detected, na.rm = TRUE) else NA_real_
median_cfvi_cov <- if (nrow(cfvi_cov) > 0) median(cfvi_cov$pct_detected, na.rm = TRUE) else NA_real_

log_msg("[INFO] Best CFVI coverage after robust feature-column selection: ", ifelse(is.na(best_cfvi_cov), "NA", paste0(best_cfvi_cov, "%")))

############################################################
# 8. Read matrices and build pseudo-bulk
############################################################

log_msg("[STEP 5] Reading matrices and building pseudo-bulk...")

pseudobulk_list <- list()
validation_rows <- list()
qc_rows <- list()

for (i in seq_len(nrow(file_map))) {
  stem <- file_map$sample_stem[i]
  log_msg("[READ] ", stem, " | group=", file_map$disease_group_short[i])
  
  genes <- feature_gene_list[[stem]]
  barcodes <- safe_read_lines(file_map$barcodes_path[i])
  
  m <- read_mtx_gz_safe(file_map$matrix_path[i])
  
  if (is.null(m)) {
    validation_rows[[length(validation_rows) + 1]] <- data.frame(
      sample_stem = stem,
      read_status = "MATRIX_READ_FAILED",
      stringsAsFactors = FALSE
    )
    next
  }
  
  m <- methods::as(m, "dgCMatrix")
  
  raw_nrow <- nrow(m)
  raw_ncol <- ncol(m)
  
  orientation <- "UNRESOLVED"
  
  if (nrow(m) == length(genes) && ncol(m) == length(barcodes)) {
    orientation <- "features_x_cells"
    rownames(m) <- genes
    colnames(m) <- barcodes
  } else if (nrow(m) == length(barcodes) && ncol(m) == length(genes)) {
    orientation <- "cells_x_features_transposed"
    m <- Matrix::t(m)
    rownames(m) <- genes
    colnames(m) <- barcodes
  } else {
    orientation <- "DIMENSION_MISMATCH"
    rownames(m) <- paste0("feature_", seq_len(nrow(m)))
    colnames(m) <- paste0("cell_", seq_len(ncol(m)))
  }
  
  counts_per_cell <- as.numeric(Matrix::colSums(m))
  features_per_cell <- as.numeric(Matrix::colSums(m != 0))
  
  qc_rows[[length(qc_rows) + 1]] <- data.frame(
    sample_stem = stem,
    geo_accession = file_map$geo_accession[i],
    subject_id = file_map$subject_id[i],
    disease_group = file_map$disease_group[i],
    disease_group_short = file_map$disease_group_short[i],
    n_cells = ncol(m),
    n_features = nrow(m),
    total_counts = sum(counts_per_cell, na.rm = TRUE),
    median_counts_per_cell = stats::median(counts_per_cell, na.rm = TRUE),
    median_features_per_cell = stats::median(features_per_cell, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  
  validation_rows[[length(validation_rows) + 1]] <- data.frame(
    sample_stem = stem,
    geo_accession = file_map$geo_accession[i],
    subject_id = file_map$subject_id[i],
    disease_group = file_map$disease_group[i],
    disease_group_short = file_map$disease_group_short[i],
    read_status = "READ_OK",
    raw_matrix_nrow = raw_nrow,
    raw_matrix_ncol = raw_ncol,
    n_genes_feature_file = length(genes),
    n_barcodes_file = length(barcodes),
    final_n_genes = nrow(m),
    final_n_cells = ncol(m),
    orientation = orientation,
    genes_match_matrix = length(genes) == nrow(m),
    barcodes_match_matrix = length(barcodes) == ncol(m),
    stringsAsFactors = FALSE
  )
  
  pb <- as.numeric(Matrix::rowSums(m))
  
  pb_df <- data.frame(
    gene = rownames(m),
    count = pb,
    stringsAsFactors = FALSE
  )
  
  pb_df <- stats::aggregate(count ~ gene, data = pb_df, FUN = sum)
  
  pseudobulk_list[[stem]] <- pb_df
  
  rm(m)
  gc(verbose = FALSE)
}

validation_df <- rbind_fill(validation_rows)
qc_df <- rbind_fill(qc_rows)

write_csv_safe(validation_df, "04_sample_read_validation.csv")
write_csv_safe(qc_df, "05_sample_qc_summary.csv")

read_ok <- validation_df$sample_stem[validation_df$read_status == "READ_OK"]

log_msg("[INFO] Samples read OK: ", length(read_ok), "/", nrow(file_map))

if (length(read_ok) == 0) {
  stop_clear("No matrices read successfully.")
}

############################################################
# 9. Pseudo-bulk matrix
############################################################

log_msg("[STEP 6] Building pseudo-bulk count/logCPM matrices...")

all_genes <- sort(unique(unlist(lapply(pseudobulk_list, function(x) x$gene))))
sample_names <- names(pseudobulk_list)

pb_counts <- matrix(
  0,
  nrow = length(all_genes),
  ncol = length(sample_names),
  dimnames = list(all_genes, sample_names)
)

for (s in sample_names) {
  df <- pseudobulk_list[[s]]
  idx <- match(df$gene, all_genes)
  pb_counts[idx, s] <- df$count
}

lib_sizes <- colSums(pb_counts, na.rm = TRUE)
pb_cpm <- t(t(pb_counts) / lib_sizes * 1e6)
pb_logcpm <- log2(pb_cpm + 1)

sample_info <- file_map[, c(
  "sample_stem",
  "geo_accession",
  "subject_id",
  "disease_group",
  "disease_group_short"
)]

sample_info <- sample_info[match(colnames(pb_counts), sample_info$sample_stem), ]

matrix_summary <- data.frame(
  object = c("pseudobulk_counts", "pseudobulk_logCPM"),
  n_genes = c(nrow(pb_counts), nrow(pb_logcpm)),
  n_samples = c(ncol(pb_counts), ncol(pb_logcpm)),
  min_library_size = c(min(lib_sizes), NA_real_),
  median_library_size = c(stats::median(lib_sizes), NA_real_),
  max_library_size = c(max(lib_sizes), NA_real_),
  stringsAsFactors = FALSE
)

write_csv_safe(sample_info, "06_sample_info.csv")
write_csv_safe(matrix_summary, "07_pseudobulk_matrix_summary.csv")

if (SAVE_RDS_OBJECTS) {
  saveRDS(pb_counts, file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_counts.rds"))
  saveRDS(pb_logcpm, file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_logCPM.rds"))
  saveRDS(sample_info, file.path(DATA_OUT_DIR, "GSE218184_sample_info.rds"))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_counts.rds")))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_logCPM.rds")))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE218184_sample_info.rds")))
}

############################################################
# 10. Processed coverage and scores
############################################################

log_msg("[STEP 7] Computing processed gene coverage and module scores...")

processed_genes <- rownames(pb_logcpm)

processed_cov_rows <- list()

for (mod in unique(gene_req_core$module)) {
  req <- unique(gene_req_core$gene[gene_req_core$module == mod])
  overlap <- intersect(req, processed_genes)
  
  processed_cov_rows[[length(processed_cov_rows) + 1]] <- data.frame(
    module = mod,
    n_required = length(req),
    n_detected = length(overlap),
    pct_detected = ifelse(length(req) > 0, round(100 * length(overlap) / length(req), 2), NA_real_),
    detected_genes_preview = collapse_vec(overlap, n = 40),
    missing_genes_preview = collapse_vec(setdiff(req, processed_genes), n = 40),
    stringsAsFactors = FALSE
  )
}

processed_cov <- rbind_fill(processed_cov_rows)
write_csv_safe(processed_cov, "08_processed_gene_coverage_summary.csv")

cfvi_processed_cov <- processed_cov[processed_cov$module == "CFVI_v1_75", , drop = FALSE]
cfvi_processed_pct <- if (nrow(cfvi_processed_cov) > 0) cfvi_processed_cov$pct_detected[1] else NA_real_

z_mat <- scale_rows_clean(pb_logcpm)
variable_keep <- attr(z_mat, "variable_gene_keep")

score_df <- sample_info
score_df$total_pseudobulk_counts <- lib_sizes[score_df$sample_stem]
score_df$n_cells <- qc_df$n_cells[match(score_df$sample_stem, qc_df$sample_stem)]
score_df$median_counts_per_cell <- qc_df$median_counts_per_cell[match(score_df$sample_stem, qc_df$sample_stem)]
score_df$median_features_per_cell <- qc_df$median_features_per_cell[match(score_df$sample_stem, qc_df$sample_stem)]

score_usage_rows <- list()

for (mod in unique(gene_req_core$module)) {
  req <- unique(gene_req_core$gene[gene_req_core$module == mod])
  ov <- intersect(req, rownames(z_mat)[variable_keep])
  
  score_col <- paste0("score_", mod)
  
  if (length(ov) >= MIN_MODULE_GENES_FOR_SCORE) {
    score_df[[score_col]] <- colMeans(z_mat[ov, , drop = FALSE], na.rm = TRUE)
  } else {
    score_df[[score_col]] <- NA_real_
  }
  
  score_usage_rows[[length(score_usage_rows) + 1]] <- data.frame(
    module = mod,
    score_column = score_col,
    n_required = length(req),
    n_used_variable = length(ov),
    pct_used_variable = ifelse(length(req) > 0, round(100 * length(ov) / length(req), 2), NA_real_),
    score_computed = length(ov) >= MIN_MODULE_GENES_FOR_SCORE,
    genes_used_preview = collapse_vec(ov, n = 40),
    stringsAsFactors = FALSE
  )
}

load_genes <- intersect(names(cfvi_loadings), rownames(z_mat)[variable_keep])
load_genes <- load_genes[!is.na(load_genes) & load_genes != ""]

if (length(load_genes) >= 10) {
  w <- cfvi_loadings[load_genes]
  w <- w / sqrt(sum(w^2, na.rm = TRUE))
  weighted_z <- sweep(z_mat[load_genes, , drop = FALSE], 1, w, "*")
  score_df$score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean <- colSums(weighted_z, na.rm = TRUE)
} else {
  score_df$score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean <- NA_real_
}

score_usage <- rbind_fill(score_usage_rows)

cfvi_like_summary <- data.frame(
  score = "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean",
  n_CFVI_loading_genes_used = length(load_genes),
  n_CFVI_model_genes = length(cfvi_genes),
  pct_CFVI_loading_genes_used = ifelse(length(cfvi_genes) > 0, round(100 * length(load_genes) / length(cfvi_genes), 2), NA_real_),
  interpretation = "Supportive GSE218184 scRNA pseudo-bulk CFVI-like score; not directly comparable to bulk CFVI_v1_z.",
  stringsAsFactors = FALSE
)

write_csv_safe(score_usage, "09_score_gene_usage.csv")
write_csv_safe(cfvi_like_summary, "10_CFVI_like_summary.csv")
write_csv_safe(score_df, "11_pseudobulk_scores_by_sample.csv")

if (SAVE_RDS_OBJECTS) {
  saveRDS(score_df, file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_scores.rds"))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE218184_pseudobulk_scores.rds")))
}

############################################################
# 11. CML vs non-CML candidate comparisons
############################################################

log_msg("[STEP 8] Running supportive CML vs non-CML pseudo-bulk comparisons...")

score_cols <- grep("^score_", colnames(score_df), value = TRUE)

group_summary_rows <- list()
comparison_rows <- list()

for (sc in score_cols) {
  for (g in c("NonCML", "CML")) {
    x <- score_df[[sc]][score_df$disease_group_short == g]
    
    group_summary_rows[[length(group_summary_rows) + 1]] <- data.frame(
      score = sc,
      disease_group_short = g,
      n = sum(!is.na(x)),
      mean = ifelse(sum(!is.na(x)) > 0, mean(x, na.rm = TRUE), NA_real_),
      median = ifelse(sum(!is.na(x)) > 0, stats::median(x, na.rm = TRUE), NA_real_),
      sd = ifelse(sum(!is.na(x)) > 1, stats::sd(x, na.rm = TRUE), NA_real_),
      stringsAsFactors = FALSE
    )
  }
  
  x_cml <- score_df[[sc]][score_df$disease_group_short == "CML"]
  x_ctrl <- score_df[[sc]][score_df$disease_group_short == "NonCML"]
  
  comparison_rows[[length(comparison_rows) + 1]] <- data.frame(
    score = sc,
    n_CML = sum(!is.na(x_cml)),
    n_NonCML = sum(!is.na(x_ctrl)),
    mean_CML = mean(x_cml, na.rm = TRUE),
    mean_NonCML = mean(x_ctrl, na.rm = TRUE),
    median_CML = stats::median(x_cml, na.rm = TRUE),
    median_NonCML = stats::median(x_ctrl, na.rm = TRUE),
    mean_delta_CML_minus_NonCML = mean(x_cml, na.rm = TRUE) - mean(x_ctrl, na.rm = TRUE),
    median_delta_CML_minus_NonCML = stats::median(x_cml, na.rm = TRUE) - stats::median(x_ctrl, na.rm = TRUE),
    wilcoxon_p_CML_vs_NonCML = safe_wilcox_two_group(score_df[[sc]], score_df$disease_group_short, "NonCML", "CML"),
    cohen_d_CML_minus_NonCML = cohen_d_unpaired(x_cml, x_ctrl),
    direction = ifelse(
      stats::median(x_cml, na.rm = TRUE) > stats::median(x_ctrl, na.rm = TRUE),
      "higher_in_CML",
      ifelse(
        stats::median(x_cml, na.rm = TRUE) < stats::median(x_ctrl, na.rm = TRUE),
        "lower_in_CML",
        "no_median_difference"
      )
    ),
    interpretation_guardrail = "Supportive pseudo-bulk comparison only; no response claim and no definitive LSC validation.",
    stringsAsFactors = FALSE
  )
}

group_summary <- rbind_fill(group_summary_rows)
comparison_df <- rbind_fill(comparison_rows)

comparison_df$wilcoxon_fdr <- stats::p.adjust(comparison_df$wilcoxon_p_CML_vs_NonCML, method = "BH")

write_csv_safe(group_summary, "12_score_group_summary.csv")
write_csv_safe(comparison_df, "13_CML_vs_NonCML_score_comparisons.csv")

############################################################
# 12. Plots
############################################################

log_msg("[STEP 9] Making pilot plots...")

if (MAKE_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_scores <- c(
    "score_CFVI_v1_75",
    "score_Iron_Metabolism_core",
    "score_Antioxidant_GPX4_axis",
    "score_GSH_NADPH_axis",
    "score_Lipid_Peroxidation_core"
  )
  plot_scores <- plot_scores[plot_scores %in% colnames(score_df)]
  
  plot_long <- rbind_fill(lapply(plot_scores, function(sc) {
    data.frame(
      sample_stem = score_df$sample_stem,
      disease_group_short = score_df$disease_group_short,
      subject_id = score_df$subject_id,
      score = sc,
      value = as.numeric(score_df[[sc]]),
      stringsAsFactors = FALSE
    )
  }))
  
  plot_long$disease_group_short <- factor(plot_long$disease_group_short, levels = c("NonCML", "CML"))
  
  if (nrow(plot_long) > 0) {
    p1 <- ggplot2::ggplot(
      plot_long,
      ggplot2::aes(x = disease_group_short, y = value)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(size = 2, position = ggplot2::position_jitter(width = 0.08, height = 0)) +
      ggplot2::facet_wrap(~ score, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "GSE218184 supportive pseudo-bulk ferroptosis/redox scores",
        subtitle = "CML vs non-CML/control candidate samples; supportive only",
        x = NULL,
        y = "Pseudo-bulk score"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p1, "GSE218184_supportive_scores_CML_vs_NonCML", width = 10, height = 6)
  }
  
  qc_long <- rbind(
    data.frame(
      sample_stem = qc_df$sample_stem,
      disease_group_short = qc_df$disease_group_short,
      metric = "n_cells",
      value = qc_df$n_cells
    ),
    data.frame(
      sample_stem = qc_df$sample_stem,
      disease_group_short = qc_df$disease_group_short,
      metric = "median_counts_per_cell",
      value = qc_df$median_counts_per_cell
    ),
    data.frame(
      sample_stem = qc_df$sample_stem,
      disease_group_short = qc_df$disease_group_short,
      metric = "median_features_per_cell",
      value = qc_df$median_features_per_cell
    )
  )
  
  qc_long$disease_group_short <- factor(qc_long$disease_group_short, levels = c("NonCML", "CML"))
  
  p2 <- ggplot2::ggplot(
    qc_long,
    ggplot2::aes(x = disease_group_short, y = value)
  ) +
    ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::geom_point(size = 2, position = ggplot2::position_jitter(width = 0.08, height = 0)) +
    ggplot2::facet_wrap(~ metric, scales = "free_y") +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(
      title = "GSE218184 supportive pseudo-bulk QC",
      subtitle = "Sample-level summaries",
      x = NULL,
      y = "Value"
    ) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
  
  save_dual_plot(p2, "GSE218184_supportive_QC", width = 9, height = 5)
}

############################################################
# 13. Decision synthesis
############################################################

log_msg("[STEP 10] Writing decision synthesis...")

n_samples <- nrow(score_df)
n_read_ok <- sum(validation_df$read_status == "READ_OK", na.rm = TRUE)
n_cml <- sum(score_df$disease_group_short == "CML", na.rm = TRUE)
n_noncml <- sum(score_df$disease_group_short == "NonCML", na.rm = TRUE)

has_good_coverage <- !is.na(cfvi_processed_pct) && cfvi_processed_pct >= 60
has_processing_go <- n_read_ok == nrow(file_map) &&
  n_samples == 10 &&
  n_cml >= 3 &&
  n_noncml >= 3 &&
  has_good_coverage

n_nominal_score_hits <- sum(!is.na(comparison_df$wilcoxon_p_CML_vs_NonCML) & comparison_df$wilcoxon_p_CML_vs_NonCML <= 0.1)
n_directional_hits <- sum(abs(comparison_df$cohen_d_CML_minus_NonCML) >= 0.8, na.rm = TRUE)

if (has_processing_go && (n_nominal_score_hits > 0 || n_directional_hits > 0)) {
  recommendation <- "GO_SUPPORTIVE_PRIMITIVE_BIOLOGY_LAYER"
  reason <- paste(
    "GSE218184 is technically processable with good gene coverage and two disease groups.",
    "Use as supportive pseudo-bulk CML vs non-CML/control candidate evidence only."
  )
} else if (has_processing_go) {
  recommendation <- "GO_TECHNICAL_BUT_WEAK_BIOLOGICAL_SIGNAL"
  reason <- paste(
    "GSE218184 is technically processable, but no convincing ferroptosis/redox signal was detected.",
    "Use only if needed in supplement, not as a main figure."
  )
} else {
  recommendation <- "STOP_DO_NOT_USE_GSE218184"
  reason <- paste(
    "Processing or coverage requirements were not met.",
    "Do not include GSE218184 in the manuscript."
  )
}

summary_df <- data.frame(
  item = c(
    "samples_in_file_map",
    "samples_read_ok",
    "pseudo_bulk_samples",
    "CML_candidate_samples",
    "NonCML_control_candidate_samples",
    "processed_genes",
    "CFVI_v1_75_processed_coverage_pct",
    "CFVI_like_loading_genes_used",
    "nominal_score_hits_p_le_0.1",
    "large_effect_directional_hits_abs_d_ge_0.8",
    "intended_role",
    "recommendation"
  ),
  value = c(
    nrow(file_map),
    n_read_ok,
    n_samples,
    n_cml,
    n_noncml,
    nrow(pb_counts),
    ifelse(is.na(cfvi_processed_pct), "NA", as.character(cfvi_processed_pct)),
    length(load_genes),
    n_nominal_score_hits,
    n_directional_hits,
    "Supportive primitive/CML-vs-nonCML pseudo-bulk layer only; no response claim.",
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "14_processing_pilot_summary.csv")

report_lines <- c(
  "GSE218184 PROCESSING PILOT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Processing status",
  paste0("   - samples in file map: ", nrow(file_map)),
  paste0("   - samples read OK: ", n_read_ok, "/", nrow(file_map)),
  paste0("   - pseudo-bulk samples: ", n_samples),
  paste0("   - CML candidate samples: ", n_cml),
  paste0("   - non-CML/control candidate samples: ", n_noncml),
  "",
  "2) Gene coverage",
  paste0("   - processed genes: ", nrow(pb_counts)),
  paste0("   - CFVI_v1_75 processed coverage: ", ifelse(is.na(cfvi_processed_pct), "NA", paste0(cfvi_processed_pct, "%"))),
  paste0("   - CFVI-like loading genes used: ", length(load_genes)),
  "",
  "3) Signal",
  paste0("   - nominal score hits p <= 0.1: ", n_nominal_score_hits),
  paste0("   - large-effect directional hits abs(d) >= 0.8: ", n_directional_hits),
  "",
  "4) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "5) Hard interpretation",
  "   - This dataset cannot support response claims.",
  "   - This dataset should not be used as definitive LSC validation.",
  "   - If used, it is an independent supportive pseudo-bulk layer for CML vs non-CML/control candidate primitive-enriched samples.",
  "",
  "6) Files to send back",
  "   - Full console output",
  "   - 14_processing_pilot_summary.csv",
  "   - 15_next_step_GSE218184_processing_decision.txt",
  "   - 02_feature_column_selection.csv",
  "   - 03_gene_coverage_by_sample.csv",
  "   - 04_sample_read_validation.csv",
  "   - 08_processed_gene_coverage_summary.csv",
  "   - 11_pseudobulk_scores_by_sample.csv",
  "   - 13_CML_vs_NonCML_score_comparisons.csv",
  "   - PNG previews from results/single_cell/GSE218184_pilot/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "15_next_step_GSE218184_processing_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 15_next_step_GSE218184_processing_decision.txt")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 98_session_info.txt")

############################################################
# 14. Final console
############################################################

log_msg(make_line("-"))
log_msg("GSE218184 PROCESSING PILOT COMPLETE")
log_msg("Samples read OK: ", n_read_ok, "/", nrow(file_map))
log_msg("Pseudo-bulk samples: ", n_samples)
log_msg("CML samples: ", n_cml)
log_msg("NonCML/control samples: ", n_noncml)
log_msg("Processed genes: ", nrow(pb_counts))
log_msg("CFVI coverage: ", ifelse(is.na(cfvi_processed_pct), "NA", paste0(cfvi_processed_pct, "%")))
log_msg("CFVI-like loading genes used: ", length(load_genes))
log_msg("Nominal score hits p<=0.1: ", n_nominal_score_hits)
log_msg("Large-effect directional hits abs(d)>=0.8: ", n_directional_hits)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "14_processing_pilot_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "15_next_step_GSE218184_processing_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "02_feature_column_selection.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "03_gene_coverage_by_sample.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "04_sample_read_validation.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "08_processed_gene_coverage_summary.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "11_pseudobulk_scores_by_sample.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "13_CML_vs_NonCML_score_comparisons.csv"), "\n", sep = "")
cat("9) PNG previews from: ", FIG_OUT_DIR, "\n\n", sep = "")