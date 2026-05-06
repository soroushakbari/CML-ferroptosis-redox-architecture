############################################################
# 07_GSE236233_processing_pilot_pseudobulk.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Format-specific processing pilot for GSE236233.
#
# Input:
#   data_raw/single_cell/GSE236233/extracted_all_manual_content_probe/
#
# This script:
#   1) Reads 17 manually extracted GSM samples.
#   2) Detects counts.mtx / genes.txt / cells.txt / metadata.txt.
#   3) Validates dimensions and orientation.
#   4) Computes per-cell QC summaries.
#   5) Builds sample/fraction-level pseudo-bulk count matrix.
#   6) Computes logCPM pseudo-bulk expression.
#   7) Computes ferroptosis/redox module scores.
#   8) Computes CFVI-like pseudo-bulk score using CFVI_v1 PC1 loadings,
#      but labels it explicitly as scRNA pseudo-bulk CFVI-like, not direct CFVI_v1.
#   9) Performs paired patient-level 38n vs 34p comparisons where both fractions exist.
#  10) Summarizes transferred cell-state labels from metadata.
#
# This script does NOT:
#   - run Seurat
#   - run UMAP
#   - perform per-cell differential testing
#   - claim response prediction
#
# Statistical unit:
#   sample / patient / fraction pseudo-bulk
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"
GSE <- "GSE236233"

EXTRACT_DIR <- file.path(
  ROOT,
  "data_raw",
  "single_cell",
  GSE,
  "extracted_all_manual_content_probe"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_processing_pilot"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "single_cell",
  "GSE236233_pilot"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "single_cell",
  "GSE236233_pilot"
)

CFVI_MODEL_PATH <- file.path(
  ROOT,
  "data_processed",
  "bulk",
  "CFVI_v1_model_GSE279135.rds"
)

GENE_REQUIREMENTS_CSV <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "scRNA_feasibility",
  "01_cfvi_module_gene_requirements.csv"
)

MANUAL_CONTENT_SUMMARY <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_manual_content_probe",
  "13_manual_content_probe_summary.csv"
)

MIN_MODULE_GENES_FOR_SCORE <- 3
SAVE_RDS_OBJECTS <- TRUE
MAKE_PILOT_PLOTS <- TRUE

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

extract_gsm_from_path <- function(x) {
  y <- normalize_path_safe(x)
  m <- regmatches(y, regexpr("GSM[0-9]+", y, ignore.case = TRUE, perl = TRUE))
  if (length(m) == 0 || is.na(m) || m == "") return(NA_character_)
  toupper(m)
}

extract_sample_tag <- function(x) {
  b <- basename(x)
  b <- sub("_counts\\.mtx$", "", b, ignore.case = TRUE)
  b <- sub("_genes\\.txt$", "", b, ignore.case = TRUE)
  b <- sub("_cells\\.txt$", "", b, ignore.case = TRUE)
  b <- sub("_metadata\\.txt$", "", b, ignore.case = TRUE)
  b
}

extract_patient <- function(x) {
  y <- basename(x)
  m <- regmatches(y, regexpr("CML[0-9]+", y, ignore.case = TRUE, perl = TRUE))
  if (length(m) == 0 || is.na(m) || m == "") return(NA_character_)
  toupper(m)
}

extract_fraction <- function(x) {
  y <- tolower(basename(x))
  if (grepl("34p", y)) return("Lin_CD34pos")
  if (grepl("38n", y)) return("Lin_CD34pos_CD38neg")
  if (grepl("38p", y)) return("CD38pos_candidate")
  NA_character_
}

fraction_order_value <- function(x) {
  ifelse(x == "Lin_CD34pos", 1,
         ifelse(x == "Lin_CD34pos_CD38neg", 2, 99))
}

safe_read_vector <- function(path) {
  x <- tryCatch(readLines(path, warn = FALSE), error = function(e) character(0))
  x <- x[!is.na(x) & x != ""]
  x
}

read_metadata_file <- function(path) {
  dat <- tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) data.frame()
  )
  dat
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
      if (length(gene_col) > 0) names(v) <- as.character(x[[gene_col[1]]])
      return(v)
    }
  }
  
  if (is.matrix(x)) {
    v <- suppressWarnings(as.numeric(x[, 1]))
    if (!is.null(rownames(x))) names(v) <- rownames(x)
    return(v)
  }
  
  v <- suppressWarnings(as.numeric(unlist(x)))
  if (!is.null(names(unlist(x)))) {
    names(v) <- names(unlist(x))
  } else if (!is.null(fallback_names) && length(fallback_names) == length(v)) {
    names(v) <- fallback_names
  }
  v
}

scale_rows <- function(mat) {
  mat <- as.matrix(mat)
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- apply(mat, 1, stats::sd, na.rm = TRUE)
  sdv[is.na(sdv) | sdv == 0] <- NA_real_
  z <- sweep(mat, 1, mu, "-")
  z <- sweep(z, 1, sdv, "/")
  z
}

safe_wilcox_paired <- function(x, y) {
  out <- tryCatch(
    stats::wilcox.test(x, y, paired = TRUE, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
  out
}

safe_t_paired <- function(x, y) {
  out <- tryCatch(
    stats::t.test(x, y, paired = TRUE)$p.value,
    error = function(e) NA_real_
  )
  out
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
if (!dir.exists(EXTRACT_DIR)) stop_clear(paste0("Extracted GSE236233 directory does not exist:\n", EXTRACT_DIR))
if (!file.exists(CFVI_MODEL_PATH)) stop_clear(paste0("Missing CFVI model:\n", CFVI_MODEL_PATH))
if (!file.exists(GENE_REQUIREMENTS_CSV)) stop_clear(paste0("Missing gene requirements CSV:\n", GENE_REQUIREMENTS_CSV))

if (!requireNamespace("Matrix", quietly = TRUE)) {
  stop_clear("Package Matrix is required but not available. Install Matrix before running this script.")
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_processing_pilot_console_log.txt")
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
log_msg("GSE236233 PROCESSING PILOT: PSEUDO-BULK")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("Input extracted directory: ", EXTRACT_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg("Processed data output: ", DATA_OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Build file map
############################################################

log_msg("[STEP 1] Building format-specific file map...")

all_files <- safe_list_files(EXTRACT_DIR, recursive = TRUE, full.names = TRUE)

counts_files <- all_files[grepl("_counts\\.mtx$", basename(all_files), ignore.case = TRUE)]
genes_files <- all_files[grepl("_genes\\.txt$", basename(all_files), ignore.case = TRUE)]
cells_files <- all_files[grepl("_cells\\.txt$", basename(all_files), ignore.case = TRUE)]
metadata_files <- all_files[grepl("_metadata\\.txt$", basename(all_files), ignore.case = TRUE)]

sample_tags <- sort(unique(c(
  vapply(counts_files, extract_sample_tag, character(1)),
  vapply(genes_files, extract_sample_tag, character(1)),
  vapply(cells_files, extract_sample_tag, character(1)),
  vapply(metadata_files, extract_sample_tag, character(1))
)))

file_map_rows <- list()

for (tag in sample_tags) {
  cts <- counts_files[vapply(counts_files, extract_sample_tag, character(1)) == tag]
  gen <- genes_files[vapply(genes_files, extract_sample_tag, character(1)) == tag]
  cel <- cells_files[vapply(cells_files, extract_sample_tag, character(1)) == tag]
  met <- metadata_files[vapply(metadata_files, extract_sample_tag, character(1)) == tag]
  
  representative <- c(cts, gen, cel, met)[1]
  
  file_map_rows[[length(file_map_rows) + 1]] <- data.frame(
    sample_tag = tag,
    gsm = extract_gsm_from_path(representative),
    patient_id = extract_patient(tag),
    fraction = extract_fraction(tag),
    fraction_order = fraction_order_value(extract_fraction(tag)),
    counts_mtx_path = ifelse(length(cts) > 0, cts[1], NA_character_),
    genes_txt_path = ifelse(length(gen) > 0, gen[1], NA_character_),
    cells_txt_path = ifelse(length(cel) > 0, cel[1], NA_character_),
    metadata_txt_path = ifelse(length(met) > 0, met[1], NA_character_),
    n_counts_files = length(cts),
    n_genes_files = length(gen),
    n_cells_files = length(cel),
    n_metadata_files = length(met),
    stringsAsFactors = FALSE
  )
}

file_map <- rbind_fill(file_map_rows)

file_map <- file_map[order(file_map$patient_id, file_map$fraction_order, file_map$sample_tag), ]

file_map_out <- file_map
path_cols <- c("counts_mtx_path", "genes_txt_path", "cells_txt_path", "metadata_txt_path")
for (cc in path_cols) {
  file_map_out[[cc]] <- vapply(file_map_out[[cc]], function(x) {
    ifelse(is.na(x) || x == "", NA_character_, rel_path_safe(x))
  }, character(1))
}

write_csv_safe(file_map_out, "01_format_specific_file_map.csv")

log_msg("[INFO] Samples detected: ", nrow(file_map))
log_msg("[INFO] Counts files: ", sum(!is.na(file_map$counts_mtx_path)))
log_msg("[INFO] Genes files: ", sum(!is.na(file_map$genes_txt_path)))
log_msg("[INFO] Cells files: ", sum(!is.na(file_map$cells_txt_path)))
log_msg("[INFO] Metadata files: ", sum(!is.na(file_map$metadata_txt_path)))

if (nrow(file_map) == 0) stop_clear("No sample files detected.")
if (sum(!is.na(file_map$counts_mtx_path)) == 0) stop_clear("No counts.mtx files detected.")

############################################################
# 5. Read CFVI and gene requirements
############################################################

log_msg("[STEP 2] Loading CFVI model and module gene requirements...")

gene_req <- utils::read.csv(GENE_REQUIREMENTS_CSV, stringsAsFactors = FALSE, check.names = FALSE)
gene_req$module <- as.character(gene_req$module)
gene_req$gene <- as.character(gene_req$gene)
gene_req <- unique(gene_req[!is.na(gene_req$gene) & gene_req$gene != "", ])

cfvi_model <- readRDS(CFVI_MODEL_PATH)

cfvi_genes <- get_field(cfvi_model, c("genes", "input_genes", "cfvi_genes", "gene_symbols"))
cfvi_genes <- unique(as.character(unlist(cfvi_genes)))
cfvi_genes <- cfvi_genes[!is.na(cfvi_genes) & cfvi_genes != ""]

load_raw <- get_field(cfvi_model, c("loadings_pc1", "loadings_PC1", "pc1_loadings", "PC1_loadings", "loadings"))
cfvi_loadings <- make_named_numeric(load_raw, fallback_names = cfvi_genes)
cfvi_loadings <- cfvi_loadings[!is.na(cfvi_loadings)]

if (is.null(names(cfvi_loadings)) || all(names(cfvi_loadings) == "")) {
  if (length(cfvi_loadings) == length(cfvi_genes)) {
    names(cfvi_loadings) <- cfvi_genes
  }
}

log_msg("[INFO] CFVI model genes: ", length(cfvi_genes))
log_msg("[INFO] CFVI loadings available: ", length(cfvi_loadings))
log_msg("[INFO] Gene requirement rows: ", nrow(gene_req))

############################################################
# 6. Process each sample
############################################################

log_msg("[STEP 3] Reading matrices one sample at a time and building pseudo-bulk...")

pseudobulk_list <- list()
validation_rows <- list()
cell_qc_rows <- list()
cell_state_rows <- list()
metadata_column_rows <- list()

for (i in seq_len(nrow(file_map))) {
  tag <- file_map$sample_tag[i]
  gsm <- file_map$gsm[i]
  patient_id <- file_map$patient_id[i]
  fraction <- file_map$fraction[i]
  
  log_msg("[READ] ", tag, " | ", patient_id, " | ", fraction)
  
  counts_path <- file_map$counts_mtx_path[i]
  genes_path <- file_map$genes_txt_path[i]
  cells_path <- file_map$cells_txt_path[i]
  meta_path <- file_map$metadata_txt_path[i]
  
  genes <- safe_read_vector(genes_path)
  cells <- safe_read_vector(cells_path)
  meta <- read_metadata_file(meta_path)
  
  m <- tryCatch(
    Matrix::readMM(counts_path),
    error = function(e) {
      log_msg("[ERROR] Matrix read failed for ", tag, ": ", conditionMessage(e))
      NULL
    }
  )
  
  if (is.null(m)) {
    validation_rows[[length(validation_rows) + 1]] <- data.frame(
      sample_tag = tag,
      gsm = gsm,
      patient_id = patient_id,
      fraction = fraction,
      read_status = "MATRIX_READ_FAILED",
      stringsAsFactors = FALSE
    )
    next
  }
  
  m <- methods::as(m, "dgCMatrix")
  
  raw_nrow <- nrow(m)
  raw_ncol <- ncol(m)
  
  orientation <- "UNRESOLVED"
  
  if (nrow(m) == length(cells) && ncol(m) == length(genes)) {
    orientation <- "cells_x_genes_transposed_to_genes_x_cells"
    m <- Matrix::t(m)
    rownames(m) <- genes
    colnames(m) <- cells
  } else if (nrow(m) == length(genes) && ncol(m) == length(cells)) {
    orientation <- "genes_x_cells"
    rownames(m) <- genes
    colnames(m) <- cells
  } else {
    orientation <- "DIMENSION_MISMATCH"
    rownames(m) <- paste0("feature_", seq_len(nrow(m)))
    colnames(m) <- paste0("cell_", seq_len(ncol(m)))
  }
  
  n_count_per_cell <- as.numeric(Matrix::colSums(m))
  n_feature_per_cell <- as.numeric(Matrix::colSums(m != 0))
  
  cell_qc_rows[[length(cell_qc_rows) + 1]] <- data.frame(
    sample_tag = tag,
    gsm = gsm,
    patient_id = patient_id,
    fraction = fraction,
    n_cells = ncol(m),
    n_genes = nrow(m),
    total_counts = sum(n_count_per_cell, na.rm = TRUE),
    median_counts_per_cell = stats::median(n_count_per_cell, na.rm = TRUE),
    mean_counts_per_cell = mean(n_count_per_cell, na.rm = TRUE),
    median_features_per_cell = stats::median(n_feature_per_cell, na.rm = TRUE),
    mean_features_per_cell = mean(n_feature_per_cell, na.rm = TRUE),
    min_counts_per_cell = min(n_count_per_cell, na.rm = TRUE),
    max_counts_per_cell = max(n_count_per_cell, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  
  validation_rows[[length(validation_rows) + 1]] <- data.frame(
    sample_tag = tag,
    gsm = gsm,
    patient_id = patient_id,
    fraction = fraction,
    read_status = "READ_OK",
    raw_matrix_nrow = raw_nrow,
    raw_matrix_ncol = raw_ncol,
    n_genes_file = length(genes),
    n_cells_file = length(cells),
    n_metadata_rows = nrow(meta),
    n_metadata_cols = ncol(meta),
    final_matrix_n_genes = nrow(m),
    final_matrix_n_cells = ncol(m),
    orientation = orientation,
    cells_match_matrix = length(cells) == ncol(m),
    genes_match_matrix = length(genes) == nrow(m),
    metadata_rows_match_cells = nrow(meta) == ncol(m),
    metadata_columns = collapse_vec(colnames(meta), n = 80),
    stringsAsFactors = FALSE
  )
  
  if (nrow(meta) > 0) {
    metadata_column_rows[[length(metadata_column_rows) + 1]] <- data.frame(
      sample_tag = tag,
      gsm = gsm,
      patient_id = patient_id,
      fraction = fraction,
      n_metadata_rows = nrow(meta),
      n_metadata_cols = ncol(meta),
      metadata_columns = collapse_vec(colnames(meta), n = 100),
      stringsAsFactors = FALSE
    )
    
    if ("transferred_labels" %in% colnames(meta)) {
      tb <- as.data.frame(table(meta$transferred_labels), stringsAsFactors = FALSE)
      colnames(tb) <- c("transferred_label", "n_cells")
      tb$sample_tag <- tag
      tb$gsm <- gsm
      tb$patient_id <- patient_id
      tb$fraction <- fraction
      tb$proportion <- tb$n_cells / sum(tb$n_cells)
      cell_state_rows[[length(cell_state_rows) + 1]] <- tb[, c(
        "sample_tag", "gsm", "patient_id", "fraction",
        "transferred_label", "n_cells", "proportion"
      )]
    }
    
    if ("is_34prim_bapos" %in% colnames(meta)) {
      tb2 <- as.data.frame(table(meta$is_34prim_bapos), stringsAsFactors = FALSE)
      colnames(tb2) <- c("transferred_label", "n_cells")
      tb2$transferred_label <- paste0("is_34prim_bapos_", tb2$transferred_label)
      tb2$sample_tag <- tag
      tb2$gsm <- gsm
      tb2$patient_id <- patient_id
      tb2$fraction <- fraction
      tb2$proportion <- tb2$n_cells / sum(tb2$n_cells)
      cell_state_rows[[length(cell_state_rows) + 1]] <- tb2[, c(
        "sample_tag", "gsm", "patient_id", "fraction",
        "transferred_label", "n_cells", "proportion"
      )]
    }
  }
  
  pb <- as.numeric(Matrix::rowSums(m))
  pb_df <- data.frame(
    gene = rownames(m),
    count = pb,
    stringsAsFactors = FALSE
  )
  
  pb_df <- stats::aggregate(count ~ gene, data = pb_df, FUN = sum)
  
  pseudobulk_list[[tag]] <- pb_df
  
  rm(m)
  gc(verbose = FALSE)
}

validation_df <- rbind_fill(validation_rows)
cell_qc_df <- rbind_fill(cell_qc_rows)
cell_state_counts <- rbind_fill(cell_state_rows)
metadata_columns_df <- rbind_fill(metadata_column_rows)

if (nrow(cell_state_counts) == 0) {
  cell_state_counts <- data.frame(
    sample_tag = character(0),
    gsm = character(0),
    patient_id = character(0),
    fraction = character(0),
    transferred_label = character(0),
    n_cells = integer(0),
    proportion = numeric(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(validation_df, "02_sample_read_validation.csv")
write_csv_safe(cell_qc_df, "03_cell_qc_summary_by_sample.csv")
write_csv_safe(metadata_columns_df, "04_metadata_column_summary_by_sample.csv")
write_csv_safe(cell_state_counts, "05_cell_state_counts_by_sample.csv")

read_ok_samples <- validation_df$sample_tag[validation_df$read_status == "READ_OK"]

log_msg("[INFO] Samples read OK: ", length(read_ok_samples), "/", nrow(file_map))

if (length(read_ok_samples) == 0) {
  stop_clear("No matrices were read successfully.")
}

############################################################
# 7. Build pseudo-bulk matrix
############################################################

log_msg("[STEP 4] Building pseudo-bulk count and logCPM matrices...")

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

sample_info <- unique(file_map[, c("sample_tag", "gsm", "patient_id", "fraction", "fraction_order")])
sample_info <- sample_info[match(colnames(pb_counts), sample_info$sample_tag), ]

pb_dim <- data.frame(
  object = c("pseudobulk_counts", "pseudobulk_logCPM"),
  n_genes = c(nrow(pb_counts), nrow(pb_logcpm)),
  n_samples = c(ncol(pb_counts), ncol(pb_logcpm)),
  total_counts = c(sum(pb_counts), NA_real_),
  min_library_size = c(min(lib_sizes), NA_real_),
  median_library_size = c(stats::median(lib_sizes), NA_real_),
  max_library_size = c(max(lib_sizes), NA_real_),
  stringsAsFactors = FALSE
)

write_csv_safe(pb_dim, "06_pseudobulk_matrix_summary.csv")

if (SAVE_RDS_OBJECTS) {
  saveRDS(pb_counts, file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_counts.rds"))
  saveRDS(pb_logcpm, file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_logCPM.rds"))
  saveRDS(sample_info, file.path(DATA_OUT_DIR, "GSE236233_sample_info.rds"))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_counts.rds")))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_logCPM.rds")))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE236233_sample_info.rds")))
}

############################################################
# 8. Gene coverage after processing
############################################################

log_msg("[STEP 5] Computing processed gene coverage...")

processed_genes <- rownames(pb_logcpm)

coverage_rows <- list()

for (mod in unique(gene_req$module)) {
  req <- unique(gene_req$gene[gene_req$module == mod])
  req <- req[!is.na(req) & req != ""]
  overlap <- intersect(req, processed_genes)
  
  coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
    module = mod,
    n_required = length(req),
    n_detected = length(overlap),
    pct_detected = ifelse(length(req) > 0, round(100 * length(overlap) / length(req), 2), NA_real_),
    detected_genes_preview = collapse_vec(overlap, n = 40),
    missing_genes_preview = collapse_vec(setdiff(req, processed_genes), n = 40),
    stringsAsFactors = FALSE
  )
}

processed_coverage <- rbind_fill(coverage_rows)
write_csv_safe(processed_coverage, "07_processed_gene_coverage_summary.csv")

cfvi_cov <- processed_coverage[processed_coverage$module == "CFVI_v1_75", , drop = FALSE]
cfvi_cov_pct <- if (nrow(cfvi_cov) > 0) cfvi_cov$pct_detected[1] else NA_real_

log_msg("[INFO] Processed CFVI_v1_75 coverage: ", ifelse(is.na(cfvi_cov_pct), "NA", paste0(cfvi_cov_pct, "%")))

############################################################
# 9. Module and CFVI-like pseudo-bulk scoring
############################################################

log_msg("[STEP 6] Computing module scores and scRNA pseudo-bulk CFVI-like score...")

z_mat <- scale_rows(pb_logcpm)

score_df <- sample_info
score_df$total_pseudobulk_counts <- lib_sizes[score_df$sample_tag]
score_df$n_cells <- cell_qc_df$n_cells[match(score_df$sample_tag, cell_qc_df$sample_tag)]
score_df$median_counts_per_cell <- cell_qc_df$median_counts_per_cell[match(score_df$sample_tag, cell_qc_df$sample_tag)]
score_df$median_features_per_cell <- cell_qc_df$median_features_per_cell[match(score_df$sample_tag, cell_qc_df$sample_tag)]

module_score_rows <- list()

for (mod in unique(gene_req$module)) {
  mod_genes <- unique(gene_req$gene[gene_req$module == mod])
  mod_genes <- mod_genes[!is.na(mod_genes) & mod_genes != ""]
  ov <- intersect(mod_genes, rownames(z_mat))
  
  score_col <- paste0("score_", mod)
  
  if (length(ov) >= MIN_MODULE_GENES_FOR_SCORE) {
    score_df[[score_col]] <- colMeans(z_mat[ov, , drop = FALSE], na.rm = TRUE)
  } else {
    score_df[[score_col]] <- NA_real_
  }
  
  module_score_rows[[length(module_score_rows) + 1]] <- data.frame(
    module = mod,
    score_column = score_col,
    n_genes_used = length(ov),
    n_genes_required = length(mod_genes),
    pct_genes_used = ifelse(length(mod_genes) > 0, round(100 * length(ov) / length(mod_genes), 2), NA_real_),
    score_computed = length(ov) >= MIN_MODULE_GENES_FOR_SCORE,
    genes_used_preview = collapse_vec(ov, n = 40),
    stringsAsFactors = FALSE
  )
}

module_score_summary <- rbind_fill(module_score_rows)

# CFVI-like score using bulk PC1 loading direction, but cohort-wise scRNA pseudo-bulk z-scores.
load_genes <- intersect(names(cfvi_loadings), rownames(z_mat))
load_genes <- load_genes[!is.na(load_genes) & load_genes != ""]

if (length(load_genes) >= 10) {
  w <- cfvi_loadings[load_genes]
  w <- w / sqrt(sum(w^2, na.rm = TRUE))
  score_df$score_scRNA_pseudobulk_CFVI_like_weighted_PC1 <- as.numeric(crossprod(w, z_mat[load_genes, , drop = FALSE]))
} else {
  score_df$score_scRNA_pseudobulk_CFVI_like_weighted_PC1 <- NA_real_
}

cfvi_like_summary <- data.frame(
  score = "score_scRNA_pseudobulk_CFVI_like_weighted_PC1",
  n_CFVI_loading_genes_used = length(load_genes),
  n_CFVI_model_genes = length(unique(cfvi_genes)),
  pct_CFVI_loading_genes_used = ifelse(length(unique(cfvi_genes)) > 0, round(100 * length(load_genes) / length(unique(cfvi_genes)), 2), NA_real_),
  interpretation = "Cohort-wise scRNA pseudo-bulk CFVI-like score using bulk CFVI_v1 PC1 loading direction; not directly comparable to bulk CFVI_v1_z.",
  genes_used_preview = collapse_vec(load_genes, n = 50),
  stringsAsFactors = FALSE
)

write_csv_safe(module_score_summary, "08_module_score_gene_usage.csv")
write_csv_safe(cfvi_like_summary, "09_CFVI_like_score_summary.csv")
write_csv_safe(score_df, "10_pseudobulk_module_scores_by_sample.csv")

if (SAVE_RDS_OBJECTS) {
  saveRDS(score_df, file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_scores.rds"))
  saveRDS(module_score_summary, file.path(DATA_OUT_DIR, "GSE236233_module_score_gene_usage.rds"))
  log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE236233_pseudobulk_scores.rds")))
}

############################################################
# 10. Paired patient-level fraction comparisons
############################################################

log_msg("[STEP 7] Running paired patient-level fraction comparisons...")

score_cols <- grep("^score_", colnames(score_df), value = TRUE)

paired_rows <- list()

patients <- sort(unique(score_df$patient_id))
patients <- patients[!is.na(patients) & patients != ""]

for (score_col in score_cols) {
  wide_rows <- list()
  
  for (p in patients) {
    sub <- score_df[score_df$patient_id == p, , drop = FALSE]
    
    a <- sub[sub$fraction == "Lin_CD34pos", score_col]
    b <- sub[sub$fraction == "Lin_CD34pos_CD38neg", score_col]
    
    if (length(a) >= 1 && length(b) >= 1) {
      wide_rows[[length(wide_rows) + 1]] <- data.frame(
        patient_id = p,
        CD34pos = a[1],
        CD34pos_CD38neg = b[1],
        delta_38n_minus_34p = b[1] - a[1],
        stringsAsFactors = FALSE
      )
    }
  }
  
  wide <- rbind_fill(wide_rows)
  
  if (nrow(wide) >= 2) {
    p_wilcox <- safe_wilcox_paired(wide$CD34pos_CD38neg, wide$CD34pos)
    p_t <- safe_t_paired(wide$CD34pos_CD38neg, wide$CD34pos)
    mean_delta <- mean(wide$delta_38n_minus_34p, na.rm = TRUE)
    median_delta <- stats::median(wide$delta_38n_minus_34p, na.rm = TRUE)
  } else {
    p_wilcox <- NA_real_
    p_t <- NA_real_
    mean_delta <- NA_real_
    median_delta <- NA_real_
  }
  
  paired_rows[[length(paired_rows) + 1]] <- data.frame(
    score = score_col,
    n_paired_patients = nrow(wide),
    patients_included = collapse_vec(wide$patient_id, n = 50),
    mean_CD34pos = ifelse(nrow(wide) > 0, mean(wide$CD34pos, na.rm = TRUE), NA_real_),
    mean_CD34pos_CD38neg = ifelse(nrow(wide) > 0, mean(wide$CD34pos_CD38neg, na.rm = TRUE), NA_real_),
    mean_delta_38n_minus_34p = mean_delta,
    median_delta_38n_minus_34p = median_delta,
    wilcoxon_p_paired = p_wilcox,
    paired_t_p = p_t,
    direction = ifelse(
      is.na(median_delta),
      NA_character_,
      ifelse(median_delta > 0, "higher_in_CD34pos_CD38neg",
             ifelse(median_delta < 0, "lower_in_CD34pos_CD38neg", "no_median_difference"))
    ),
    stringsAsFactors = FALSE
  )
}

paired_comparisons <- rbind_fill(paired_rows)

paired_comparisons$wilcoxon_fdr <- stats::p.adjust(paired_comparisons$wilcoxon_p_paired, method = "BH")

write_csv_safe(paired_comparisons, "11_paired_patient_fraction_comparisons.csv")

############################################################
# 11. Optional pilot plots
############################################################

log_msg("[STEP 8] Making lightweight pilot plots if ggplot2 is available...")

if (MAKE_PILOT_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_df <- score_df
  plot_df$fraction <- factor(plot_df$fraction, levels = c("Lin_CD34pos", "Lin_CD34pos_CD38neg"))
  
  selected_score_cols <- c(
    "score_scRNA_pseudobulk_CFVI_like_weighted_PC1",
    "score_Iron_Metabolism_core",
    "score_FRG_Driver_core",
    "score_GSH_NADPH_axis",
    "score_Antioxidant_GPX4_axis",
    "score_Lipid_Peroxidation_core"
  )
  selected_score_cols <- selected_score_cols[selected_score_cols %in% colnames(plot_df)]
  
  long_plot <- rbind_fill(lapply(selected_score_cols, function(sc) {
    data.frame(
      sample_tag = plot_df$sample_tag,
      patient_id = plot_df$patient_id,
      fraction = plot_df$fraction,
      score = sc,
      value = plot_df[[sc]],
      stringsAsFactors = FALSE
    )
  }))
  
  if (nrow(long_plot) > 0) {
    p1 <- ggplot2::ggplot(long_plot, ggplot2::aes(x = fraction, y = value, group = patient_id)) +
      ggplot2::geom_line(alpha = 0.45) +
      ggplot2::geom_point(size = 2) +
      ggplot2::facet_wrap(~ score, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "GSE236233 pseudo-bulk ferroptosis/redox scores",
        subtitle = "Paired patient-level comparison; no per-cell statistics",
        x = NULL,
        y = "Score"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p1, "GSE236233_pilot_paired_scores", width = 10, height = 6)
  }
  
  if (nrow(cell_qc_df) > 0) {
    qc_long <- rbind(
      data.frame(
        sample_tag = cell_qc_df$sample_tag,
        patient_id = cell_qc_df$patient_id,
        fraction = cell_qc_df$fraction,
        metric = "n_cells",
        value = cell_qc_df$n_cells
      ),
      data.frame(
        sample_tag = cell_qc_df$sample_tag,
        patient_id = cell_qc_df$patient_id,
        fraction = cell_qc_df$fraction,
        metric = "median_counts_per_cell",
        value = cell_qc_df$median_counts_per_cell
      ),
      data.frame(
        sample_tag = cell_qc_df$sample_tag,
        patient_id = cell_qc_df$patient_id,
        fraction = cell_qc_df$fraction,
        metric = "median_features_per_cell",
        value = cell_qc_df$median_features_per_cell
      )
    )
    
    qc_long$fraction <- factor(qc_long$fraction, levels = c("Lin_CD34pos", "Lin_CD34pos_CD38neg"))
    
    p2 <- ggplot2::ggplot(qc_long, ggplot2::aes(x = fraction, y = value)) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(size = 2, alpha = 0.8) +
      ggplot2::facet_wrap(~ metric, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "GSE236233 pseudo-bulk pilot QC",
        subtitle = "Sample-level summaries",
        x = NULL,
        y = "Value"
      ) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
    
    save_dual_plot(p2, "GSE236233_pilot_QC", width = 9, height = 5)
  }
} else {
  log_msg("[INFO] ggplot2 unavailable or plotting disabled; skipping pilot plots.")
}

############################################################
# 12. Decision synthesis
############################################################

log_msg("[STEP 9] Writing decision synthesis...")

n_samples <- nrow(score_df)
n_patients <- length(unique(score_df$patient_id))
n_fractions <- length(unique(score_df$fraction))
n_read_ok <- nrow(validation_df[validation_df$read_status == "READ_OK", , drop = FALSE])
n_paired_patients <- max(paired_comparisons$n_paired_patients, na.rm = TRUE)

metadata_has_transferred_labels <- "transferred_labels" %in% unlist(strsplit(paste(validation_df$metadata_columns, collapse = ","), ","))
metadata_has_primitive_flag <- "is_34prim_bapos" %in% unlist(strsplit(paste(validation_df$metadata_columns, collapse = ","), ","))

response_classes_detected <- 0

has_processing_go <- n_read_ok == nrow(file_map) &&
  n_samples >= 10 &&
  n_patients >= 5 &&
  n_fractions >= 2 &&
  !is.na(cfvi_cov_pct) &&
  cfvi_cov_pct >= 60 &&
  n_paired_patients >= 5

if (has_processing_go && response_classes_detected == 0) {
  recommendation <- "GO_FOR_CELL_STATE_FRACTION_PSEUDOBULK_NO_RESPONSE_CLAIM"
  reason <- paste(
    "All matrices were readable, gene coverage is strong, and paired patient/fraction pseudo-bulk analysis is possible.",
    "However, no response labels were recovered, so response-stratified single-cell claims are forbidden."
  )
} else if (has_processing_go && response_classes_detected >= 2) {
  recommendation <- "GO_FOR_RESPONSE_AND_FRACTION_PSEUDOBULK"
  reason <- paste(
    "Processing is technically valid and response classes are available.",
    "Proceed only with patient-level pseudo-bulk response testing."
  )
} else {
  recommendation <- "HOLD_PROCESSING_INTERPRETATION_REVIEW_OUTPUTS"
  reason <- paste(
    "Processing completed partially or QC thresholds were not fully met.",
    "Review validation, QC, coverage, and paired comparison outputs before proceeding."
  )
}

summary_df <- data.frame(
  item = c(
    "samples_detected",
    "samples_read_ok",
    "patients_detected",
    "fractions_detected",
    "paired_patients_for_34p_vs_38n",
    "processed_genes",
    "pseudo_bulk_samples",
    "CFVI_v1_75_coverage_pct",
    "CFVI_like_loading_genes_used",
    "metadata_has_transferred_labels",
    "metadata_has_is_34prim_bapos",
    "response_classes_detected",
    "recommendation"
  ),
  value = c(
    nrow(file_map),
    n_read_ok,
    n_patients,
    n_fractions,
    n_paired_patients,
    nrow(pb_counts),
    ncol(pb_counts),
    ifelse(is.na(cfvi_cov_pct), "NA", as.character(cfvi_cov_pct)),
    length(load_genes),
    metadata_has_transferred_labels,
    metadata_has_primitive_flag,
    response_classes_detected,
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "12_processing_pilot_summary.csv")

report_lines <- c(
  "GSE236233 PROCESSING PILOT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Processing status",
  paste0("   - samples detected: ", nrow(file_map)),
  paste0("   - samples read OK: ", n_read_ok, "/", nrow(file_map)),
  paste0("   - patients detected: ", n_patients),
  paste0("   - fractions detected: ", n_fractions),
  paste0("   - paired patients for 34p vs 38n: ", n_paired_patients),
  "",
  "2) Pseudo-bulk matrix",
  paste0("   - processed genes: ", nrow(pb_counts)),
  paste0("   - pseudo-bulk samples: ", ncol(pb_counts)),
  paste0("   - CFVI_v1_75 gene coverage: ", ifelse(is.na(cfvi_cov_pct), "NA", paste0(cfvi_cov_pct, "%"))),
  paste0("   - CFVI-like loading genes used: ", length(load_genes)),
  "",
  "3) Metadata",
  paste0("   - transferred_labels detected: ", metadata_has_transferred_labels),
  paste0("   - is_34prim_bapos detected: ", metadata_has_primitive_flag),
  paste0("   - response classes detected: ", response_classes_detected),
  "",
  "4) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "5) Hard interpretation",
  "   - This can support a single-cell-derived pseudo-bulk fraction/cell-state architecture layer.",
  "   - It cannot support response-stratified single-cell claims unless external response labels are recovered and mapped to patients.",
  "   - All statistical comparisons must remain patient/sample/fraction-level, not per-cell.",
  "   - CFVI-like score here is not identical to bulk CFVI_v1_z; label it as scRNA pseudo-bulk CFVI-like.",
  "",
  "6) Files to send back",
  "   - Full console output",
  "   - 12_processing_pilot_summary.csv",
  "   - 13_next_step_processing_pilot_decision.txt",
  "   - 02_sample_read_validation.csv",
  "   - 03_cell_qc_summary_by_sample.csv",
  "   - 05_cell_state_counts_by_sample.csv",
  "   - 07_processed_gene_coverage_summary.csv",
  "   - 10_pseudobulk_module_scores_by_sample.csv",
  "   - 11_paired_patient_fraction_comparisons.csv",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "13_next_step_processing_pilot_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 13_next_step_processing_pilot_decision.txt")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 98_session_info.txt")

############################################################
# 13. Final console
############################################################

log_msg(make_line("-"))
log_msg("PROCESSING PILOT COMPLETE")
log_msg("Samples detected: ", nrow(file_map))
log_msg("Samples read OK: ", n_read_ok, "/", nrow(file_map))
log_msg("Patients detected: ", n_patients)
log_msg("Fractions detected: ", n_fractions)
log_msg("Paired patients for 34p vs 38n: ", n_paired_patients)
log_msg("Processed genes: ", nrow(pb_counts))
log_msg("Pseudo-bulk samples: ", ncol(pb_counts))
log_msg("CFVI_v1_75 coverage: ", ifelse(is.na(cfvi_cov_pct), "NA", paste0(cfvi_cov_pct, "%")))
log_msg("CFVI-like loading genes used: ", length(load_genes))
log_msg("Response classes detected: ", response_classes_detected)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files:\n")
cat("1) ", file.path(OUT_DIR, "12_processing_pilot_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "13_next_step_processing_pilot_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "02_sample_read_validation.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "03_cell_qc_summary_by_sample.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "05_cell_state_counts_by_sample.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "07_processed_gene_coverage_summary.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "10_pseudobulk_module_scores_by_sample.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "11_paired_patient_fraction_comparisons.csv"), "\n\n", sep = "")