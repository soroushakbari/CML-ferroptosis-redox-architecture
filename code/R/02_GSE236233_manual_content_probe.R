############################################################
# 06_GSE236233_manual_content_probe.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Content-based inspection of manually downloaded GSE236233
#   GSM tar.gz archives.
#
# Why this script exists:
#   Previous filename-based audit found:
#     - 17/17 archives present
#     - 9 CML patients inferred
#     - 2 fractions inferred: 34p and 38n
#     - response labels absent
#     - matrix/features/barcodes not detected by filename
#
# But GEO metadata says each tar contains counts in mtx format,
# ADT counts, and per-cell metadata. Therefore, this script
# extracts all small archive contents and classifies files by
# content, not by filename alone.
#
# This script does NOT run Seurat, UMAP, scoring, or statistics.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths and settings
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"
GSE <- "GSE236233"

MANUAL_DIR <- file.path(
  ROOT,
  "data_raw",
  "single_cell",
  GSE,
  "downloads",
  "manual_custom_archive"
)

EXTRACT_ALL_DIR <- file.path(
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
  "GSE236233_manual_content_probe"
)

SC_FEAS_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "scRNA_feasibility",
  GSE
)

SAMPLE_METADATA_CSV <- file.path(
  SC_FEAS_DIR,
  "03_sample_metadata_raw_from_GEOquery.csv"
)

GENE_REQUIREMENTS_CSV <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "scRNA_feasibility",
  "01_cfvi_module_gene_requirements.csv"
)

EXPECTED_ARCHIVES <- c(
  "GSM7520162_CML1_34p.tar.gz",
  "GSM7520163_CML2_34p2.tar.gz",
  "GSM7520164_CML2_38n2.tar.gz",
  "GSM7520165_CML3_34p.tar.gz",
  "GSM7520166_CML3_38n.tar.gz",
  "GSM7520167_CML4_34p.tar.gz",
  "GSM7520168_CML4_38n.tar.gz",
  "GSM7520169_CML5_34p.tar.gz",
  "GSM7520170_CML5_38n.tar.gz",
  "GSM7520171_CML6_34p.tar.gz",
  "GSM7520172_CML6_38n.tar.gz",
  "GSM7520173_CML7_34p.tar.gz",
  "GSM7520174_CML7_38n.tar.gz",
  "GSM7520175_CML8_34p.tar.gz",
  "GSM7520176_CML8_38n.tar.gz",
  "GSM7520177_CML9_34p.tar.gz",
  "GSM7520178_CML9_38n.tar.gz"
)

EXTRACT_ALL_MEMBERS <- TRUE
SKIP_EXISTING_EXTRACTION <- TRUE
READ_MAX_LINES_FOR_CLASSIFICATION <- 2000
READ_MAX_FEATURE_ROWS <- 1000000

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

inventory_from_paths <- function(paths) {
  paths <- unique(paths)
  paths <- paths[file.exists(paths)]
  
  if (length(paths) == 0) {
    return(data.frame(
      rel_path = character(0),
      file_name = character(0),
      extension = character(0),
      size_bytes = numeric(0),
      size_human = character(0),
      modified_time = character(0),
      stringsAsFactors = FALSE
    ))
  }
  
  fi <- file.info(paths)
  
  data.frame(
    rel_path = vapply(paths, rel_path_safe, character(1)),
    file_name = basename(paths),
    extension = tolower(tools::file_ext(paths)),
    size_bytes = as.numeric(fi$size),
    size_human = vapply(as.numeric(fi$size), fmt_bytes, character(1)),
    modified_time = as.character(fi$mtime),
    stringsAsFactors = FALSE
  )
}

extract_gsm <- function(x) {
  y <- basename(x)
  m <- regmatches(y, regexpr("GSM[0-9]+", y, ignore.case = TRUE, perl = TRUE))
  if (length(m) == 0 || is.na(m) || m == "") return(NA_character_)
  toupper(m)
}

extract_patient <- function(x) {
  y <- basename(x)
  m <- regmatches(y, regexpr("CML[0-9]+", y, ignore.case = TRUE, perl = TRUE))
  if (length(m) == 0 || is.na(m) || m == "") return(NA_character_)
  toupper(m)
}

extract_fraction <- function(x) {
  y <- tolower(basename(x))
  if (grepl("34p", y)) return("34p_candidate_CD34_positive")
  if (grepl("38n", y)) return("38n_candidate_CD38_negative")
  if (grepl("38p", y)) return("38p_candidate_CD38_positive")
  NA_character_
}

extract_tag <- function(x) {
  y <- basename(x)
  y <- sub("^GSM[0-9]+_", "", y)
  y <- sub("\\.tar\\.gz$", "", y, ignore.case = TRUE)
  y <- sub("\\.gz$", "", y, ignore.case = TRUE)
  y
}

safe_untar_list <- function(path) {
  tryCatch(
    utils::untar(path, list = TRUE),
    error = function(e) {
      attr(character(0), "error_message") <- conditionMessage(e)
      structure(character(0), error_message = conditionMessage(e))
    }
  )
}

extract_all_members_one_archive <- function(archive_path, exdir) {
  if (!file.exists(archive_path)) {
    return(data.frame(
      archive_file = basename(archive_path),
      extraction_status = "FILE_MISSING",
      extracted_files = 0,
      error_message = "archive file missing",
      stringsAsFactors = FALSE
    ))
  }
  
  if (SKIP_EXISTING_EXTRACTION && dir.exists(exdir) && length(list.files(exdir, recursive = TRUE, full.names = TRUE)) > 0) {
    return(data.frame(
      archive_file = basename(archive_path),
      extraction_status = "SKIPPED_EXISTS",
      extracted_files = length(list.files(exdir, recursive = TRUE, full.names = TRUE)),
      error_message = "",
      stringsAsFactors = FALSE
    ))
  }
  
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  
  before <- list.files(exdir, recursive = TRUE, full.names = TRUE)
  
  ok <- tryCatch({
    utils::untar(archive_path, exdir = exdir)
    TRUE
  }, error = function(e) {
    attr(FALSE, "error_message") <- conditionMessage(e)
    FALSE
  })
  
  after <- list.files(exdir, recursive = TRUE, full.names = TRUE)
  
  data.frame(
    archive_file = basename(archive_path),
    extraction_status = ifelse(isTRUE(ok), "EXTRACT_OK", "EXTRACT_FAILED"),
    extracted_files = length(after),
    new_files = length(setdiff(after, before)),
    error_message = ifelse(isTRUE(ok), "", attr(ok, "error_message")),
    stringsAsFactors = FALSE
  )
}

safe_read_lines <- function(path, n = READ_MAX_LINES_FOR_CLASSIFICATION) {
  con <- NULL
  out <- character(0)
  
  tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
    } else {
      con <- file(path, "rt")
    }
    out <- readLines(con, n = n, warn = FALSE)
  }, error = function(e) {
    out <<- character(0)
  }, finally = {
    if (!is.null(con)) close(con)
  })
  
  out
}

detect_separator <- function(line) {
  if (length(line) == 0 || is.na(line) || line == "") return("\t")
  if (grepl("\t", line, fixed = TRUE)) return("\t")
  if (grepl(",", line, fixed = TRUE)) return(",")
  if (grepl(";", line, fixed = TRUE)) return(";")
  if (grepl(" ", line, fixed = TRUE)) return(" ")
  "\t"
}

split_line <- function(line) {
  sep <- detect_separator(line)
  if (sep == " ") {
    strsplit(line, "\\s+")[[1]]
  } else {
    strsplit(line, sep, fixed = TRUE)[[1]]
  }
}

count_lines_fast <- function(path) {
  con <- NULL
  n <- NA_integer_
  
  tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
    } else {
      con <- file(path, "rt")
    }
    
    counter <- 0L
    repeat {
      x <- readLines(con, n = 100000, warn = FALSE)
      if (length(x) == 0) break
      counter <- counter + length(x)
    }
    n <- counter
  }, error = function(e) {
    n <<- NA_integer_
  }, finally = {
    if (!is.null(con)) close(con)
  })
  
  n
}

parse_matrix_market_dims <- function(lines) {
  if (length(lines) == 0) {
    return(data.frame(
      matrix_market = FALSE,
      n_rows = NA_integer_,
      n_cols = NA_integer_,
      n_nonzero = NA_integer_,
      stringsAsFactors = FALSE
    ))
  }
  
  first_non_empty <- lines[which(trimws(lines) != "")[1]]
  is_mm <- grepl("^%%MatrixMarket", first_non_empty, ignore.case = TRUE)
  
  if (!is_mm) {
    return(data.frame(
      matrix_market = FALSE,
      n_rows = NA_integer_,
      n_cols = NA_integer_,
      n_nonzero = NA_integer_,
      stringsAsFactors = FALSE
    ))
  }
  
  non_comment <- lines[!grepl("^%", trimws(lines)) & trimws(lines) != ""]
  if (length(non_comment) == 0) {
    return(data.frame(
      matrix_market = TRUE,
      n_rows = NA_integer_,
      n_cols = NA_integer_,
      n_nonzero = NA_integer_,
      stringsAsFactors = FALSE
    ))
  }
  
  parts <- strsplit(trimws(non_comment[1]), "\\s+")[[1]]
  nums <- suppressWarnings(as.integer(parts[1:3]))
  
  data.frame(
    matrix_market = TRUE,
    n_rows = nums[1],
    n_cols = nums[2],
    n_nonzero = nums[3],
    stringsAsFactors = FALSE
  )
}

looks_like_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(FALSE)
  
  mean(grepl("^[A-Z0-9][A-Z0-9\\.-]{1,20}$", x)) > 0.25
}

looks_like_ensembl <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(FALSE)
  
  mean(grepl("^ENSG[0-9]+", x)) > 0.25
}

looks_like_barcode <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(FALSE)
  
  mean(grepl("^[ACGTN]{8,}(-[0-9]+)?$", x)) > 0.25
}

looks_like_numeric_sparse_triplet <- function(lines) {
  if (length(lines) < 10) return(FALSE)
  sample <- lines[!grepl("^%", trimws(lines)) & trimws(lines) != ""]
  sample <- head(sample, 100)
  if (length(sample) < 10) return(FALSE)
  
  ok <- vapply(sample, function(z) {
    parts <- strsplit(trimws(z), "\\s+")[[1]]
    if (length(parts) < 3) return(FALSE)
    all(!is.na(suppressWarnings(as.numeric(parts[1:3]))))
  }, logical(1))
  
  mean(ok) > 0.8
}

classify_by_content <- function(path) {
  lines <- safe_read_lines(path, n = READ_MAX_LINES_FOR_CLASSIFICATION)
  base <- basename(path)
  low_name <- tolower(base)
  
  first_line <- if (length(lines) > 0) lines[1] else ""
  first_non_empty <- if (length(lines) > 0 && any(trimws(lines) != "")) {
    lines[which(trimws(lines) != "")[1]]
  } else {
    ""
  }
  
  mm <- parse_matrix_market_dims(lines)
  
  sample_lines <- lines[trimws(lines) != ""]
  sample_lines <- head(sample_lines, 200)
  
  n_cols_est <- NA_integer_
  first_cols <- character(0)
  
  if (length(sample_lines) > 0) {
    first_cols <- split_line(sample_lines[1])
    n_cols_est <- length(first_cols)
  }
  
  col1 <- character(0)
  col2 <- character(0)
  col3 <- character(0)
  
  if (length(sample_lines) > 0) {
    parsed <- strsplit(sample_lines, detect_separator(sample_lines[1]), fixed = TRUE)
    parsed <- lapply(parsed, function(z) {
      if (length(z) == 1 && detect_separator(sample_lines[1]) == " ") {
        return(strsplit(z, "\\s+")[[1]])
      }
      z
    })
    
    col1 <- vapply(parsed, function(z) ifelse(length(z) >= 1, z[1], ""), character(1))
    col2 <- vapply(parsed, function(z) ifelse(length(z) >= 2, z[2], ""), character(1))
    col3 <- vapply(parsed, function(z) ifelse(length(z) >= 3, z[3], ""), character(1))
  }
  
  name_suggests_matrix <- grepl("matrix|count|rna|gene|adt", low_name) && grepl("\\.mtx|\\.mtx\\.gz|count", low_name)
  name_suggests_metadata <- grepl("metadata|meta|umap|cell|cluster|annot|barcode", low_name)
  name_suggests_feature <- grepl("feature|gene|genes", low_name)
  name_suggests_barcode <- grepl("barcode", low_name)
  name_suggests_adt <- grepl("adt|antibody|protein", low_name)
  
  content_has_umap <- any(grepl("umap|tsne|cluster|leiden|celltype|cell_type|barcode|sample|patient", sample_lines, ignore.case = TRUE))
  content_has_adt <- any(grepl("antibody|adt|protein|cd34|cd38|cd45|cd90|cd117|cd123|cd33|cd19", sample_lines, ignore.case = TRUE))
  content_gene_like <- looks_like_gene_symbol(col2) || looks_like_ensembl(col1) || looks_like_gene_symbol(col1)
  content_barcode_like <- looks_like_barcode(col1)
  content_triplet_like <- looks_like_numeric_sparse_triplet(lines)
  
  predicted_class <- "unknown"
  
  if (mm$matrix_market || content_triplet_like || name_suggests_matrix) {
    predicted_class <- "matrix_or_count_file"
  }
  
  if (!mm$matrix_market && content_barcode_like && !content_gene_like && n_cols_est <= 2) {
    predicted_class <- "barcode_file"
  }
  
  if (!mm$matrix_market && content_gene_like && n_cols_est <= 5) {
    predicted_class <- "feature_or_gene_file"
  }
  
  if (content_has_umap || name_suggests_metadata || n_cols_est >= 6) {
    predicted_class <- "cell_metadata_file"
  }
  
  if (content_has_adt || name_suggests_adt) {
    if (predicted_class == "matrix_or_count_file") {
      predicted_class <- "adt_matrix_or_count_file"
    } else if (predicted_class == "feature_or_gene_file") {
      predicted_class <- "adt_feature_or_antibody_file"
    }
  }
  
  data.frame(
    rel_path = rel_path_safe(path),
    file_name = basename(path),
    gsm = extract_gsm(path),
    patient_id_from_filename = extract_patient(path),
    fraction_from_filename = extract_fraction(path),
    filename_tag = extract_tag(path),
    first_line_preview = substr(first_line, 1, 300),
    first_non_empty_preview = substr(first_non_empty, 1, 300),
    n_cols_est_first_line = n_cols_est,
    matrix_market = mm$matrix_market,
    matrix_n_rows = mm$n_rows,
    matrix_n_cols = mm$n_cols,
    matrix_n_nonzero = mm$n_nonzero,
    content_triplet_like = content_triplet_like,
    content_gene_like = content_gene_like,
    content_barcode_like = content_barcode_like,
    content_has_umap_or_cluster_metadata = content_has_umap,
    content_has_adt_or_antibody_text = content_has_adt,
    name_suggests_matrix = name_suggests_matrix,
    name_suggests_metadata = name_suggests_metadata,
    name_suggests_feature = name_suggests_feature,
    name_suggests_barcode = name_suggests_barcode,
    name_suggests_adt = name_suggests_adt,
    predicted_class = predicted_class,
    stringsAsFactors = FALSE
  )
}

read_table_preview <- function(path, nrows = READ_MAX_FEATURE_ROWS) {
  lines <- safe_read_lines(path, n = 5)
  if (length(lines) == 0) return(data.frame())
  
  sep <- detect_separator(lines[1])
  con <- NULL
  
  dat <- tryCatch({
    if (grepl("\\.gz$", path, ignore.case = TRUE)) {
      con <- gzfile(path, "rt")
    } else {
      con <- file(path, "rt")
    }
    
    utils::read.table(
      con,
      sep = ifelse(sep == " ", "", sep),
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
  
  if (is.null(dat)) return(data.frame())
  colnames(dat) <- paste0("V", seq_len(ncol(dat)))
  dat
}

extract_genes_from_candidate_feature_file <- function(path) {
  dat <- read_table_preview(path)
  if (nrow(dat) == 0) return(character(0))
  
  candidates <- list()
  
  for (j in seq_len(ncol(dat))) {
    v <- as.character(dat[[j]])
    v <- v[!is.na(v) & v != ""]
    if (length(v) == 0) next
    
    score_symbol <- mean(grepl("^[A-Z0-9][A-Z0-9\\.-]{1,20}$", v))
    score_ensembl <- mean(grepl("^ENSG[0-9]+", v))
    
    candidates[[length(candidates) + 1]] <- data.frame(
      col = j,
      score_symbol = score_symbol,
      score_ensembl = score_ensembl,
      stringsAsFactors = FALSE
    )
  }
  
  if (length(candidates) == 0) return(character(0))
  cand <- do.call(rbind, candidates)
  
  cand$total_score <- cand$score_symbol + cand$score_ensembl
  best_col <- cand$col[which.max(cand$total_score)]
  
  genes <- as.character(dat[[best_col]])
  genes <- genes[!is.na(genes) & genes != ""]
  genes <- genes[grepl("^[A-Za-z0-9][A-Za-z0-9\\.-]{1,30}$", genes)]
  unique(genes)
}

infer_response_from_text <- function(x) {
  y <- tolower(paste(as.character(x), collapse = " | "))
  
  if (grepl("non.responder|nonresponder|non-response|non response|failure|failed|suboptimal|warning", y)) {
    return("Non_responder_or_suboptimal")
  }
  
  if (grepl("responder|optimal|major molecular|mmr|complete cytogenetic|ccyr|deep molecular", y)) {
    return("Responder_or_optimal")
  }
  
  if (grepl("bcr|abl|is%|international scale|molecular response|response", y)) {
    return("Response_related_text_present")
  }
  
  NA_character_
}

############################################################
# 2. Preconditions
############################################################

if (!dir.exists(ROOT)) stop_clear("Project root does not exist.")
if (!dir.exists(MANUAL_DIR)) stop_clear(paste0("Manual archive directory not found:\n", MANUAL_DIR))
if (!file.exists(SAMPLE_METADATA_CSV)) stop_clear(paste0("Missing GEO sample metadata:\n", SAMPLE_METADATA_CSV))
if (!file.exists(GENE_REQUIREMENTS_CSV)) stop_clear(paste0("Missing gene requirements:\n", GENE_REQUIREMENTS_CSV))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(EXTRACT_ALL_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_manual_content_probe_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_safe <- function(df, filename) {
  out <- file.path(OUT_DIR, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", filename, " | rows: ", nrow(df))
  invisible(out)
}

############################################################
# 3. Start
############################################################

log_msg(make_line("="))
log_msg("GSE236233 MANUAL CONTENT-BASED PROBE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("Manual archive directory: ", MANUAL_DIR)
log_msg("Extraction directory: ", EXTRACT_ALL_DIR)
log_msg("Output directory: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Archive inventory and extraction
############################################################

log_msg("[STEP 1] Listing manual archives...")

manual_files <- list.files(
  MANUAL_DIR,
  pattern = "\\.tar\\.gz$",
  full.names = TRUE,
  ignore.case = TRUE
)

manual_inv <- inventory_from_paths(manual_files)

if (nrow(manual_inv) > 0) {
  manual_inv$gsm <- vapply(manual_inv$file_name, extract_gsm, character(1))
  manual_inv$patient_id <- vapply(manual_inv$file_name, extract_patient, character(1))
  manual_inv$fraction <- vapply(manual_inv$file_name, extract_fraction, character(1))
  manual_inv$expected <- manual_inv$file_name %in% EXPECTED_ARCHIVES
}

expected_presence <- data.frame(
  expected_file = EXPECTED_ARCHIVES,
  present = EXPECTED_ARCHIVES %in% basename(manual_files),
  stringsAsFactors = FALSE
)

write_csv_safe(manual_inv, "01_manual_archive_inventory.csv")
write_csv_safe(expected_presence, "02_expected_archive_presence.csv")

if (length(manual_files) == 0) stop_clear("No .tar.gz files found in manual archive folder.")

log_msg("[INFO] Manual archives found: ", length(manual_files))
log_msg("[INFO] Expected archives present: ", sum(expected_presence$present), "/", nrow(expected_presence))

log_msg("[STEP 2] Listing archive members and extracting all members...")

member_rows <- list()
extract_rows <- list()

for (arch in manual_files) {
  gsm <- extract_gsm(arch)
  exdir <- file.path(EXTRACT_ALL_DIR, gsm)
  dir.create(exdir, recursive = TRUE, showWarnings = FALSE)
  
  log_msg("[ARCHIVE] ", basename(arch))
  
  members <- safe_untar_list(arch)
  err <- attr(members, "error_message")
  
  if (length(members) > 0) {
    member_rows[[length(member_rows) + 1]] <- data.frame(
      archive_file = basename(arch),
      archive_rel = rel_path_safe(arch),
      gsm = gsm,
      patient_id = extract_patient(arch),
      fraction = extract_fraction(arch),
      member = members,
      member_file_name = basename(members),
      stringsAsFactors = FALSE
    )
  } else {
    member_rows[[length(member_rows) + 1]] <- data.frame(
      archive_file = basename(arch),
      archive_rel = rel_path_safe(arch),
      gsm = gsm,
      patient_id = extract_patient(arch),
      fraction = extract_fraction(arch),
      member = "",
      member_file_name = "",
      list_error = ifelse(is.null(err), "", err),
      stringsAsFactors = FALSE
    )
  }
  
  if (EXTRACT_ALL_MEMBERS) {
    log_msg("[EXTRACT ALL] ", basename(arch))
    extract_rows[[length(extract_rows) + 1]] <- extract_all_members_one_archive(arch, exdir)
  }
}

member_manifest <- rbind_fill(member_rows)
extraction_log <- rbind_fill(extract_rows)

write_csv_safe(member_manifest, "03_archive_member_manifest.csv")
write_csv_safe(extraction_log, "04_extraction_log.csv")

############################################################
# 5. Extracted file inventory and content classification
############################################################

log_msg("[STEP 3] Inventory and content-based classification of extracted files...")

extracted_files <- safe_list_files(EXTRACT_ALL_DIR, recursive = TRUE, full.names = TRUE)

file_inv <- inventory_from_paths(extracted_files)

if (nrow(file_inv) > 0) {
  file_inv$gsm <- vapply(file_inv$rel_path, extract_gsm, character(1))
  file_inv$patient_id <- vapply(file_inv$rel_path, extract_patient, character(1))
  file_inv$fraction <- vapply(file_inv$rel_path, extract_fraction, character(1))
}

write_csv_safe(file_inv, "05_extracted_file_inventory.csv")

content_class_rows <- list()

for (ff in extracted_files) {
  log_msg("[CLASSIFY] ", rel_path_safe(ff))
  content_class_rows[[length(content_class_rows) + 1]] <- classify_by_content(ff)
}

content_class <- rbind_fill(content_class_rows)

if (nrow(content_class) == 0) {
  content_class <- data.frame(
    rel_path = character(0),
    file_name = character(0),
    gsm = character(0),
    predicted_class = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(content_class, "06_content_based_file_classification.csv")

class_summary <- as.data.frame(table(content_class$predicted_class), stringsAsFactors = FALSE)
colnames(class_summary) <- c("predicted_class", "n_files")
write_csv_safe(class_summary, "07_content_class_summary.csv")

############################################################
# 6. Build per-GSM read plan
############################################################

log_msg("[STEP 4] Building per-GSM read plan...")

get_first_file <- function(df, cls_pattern, gsm) {
  sub <- df[df$gsm == gsm & grepl(cls_pattern, df$predicted_class, ignore.case = TRUE), , drop = FALSE]
  if (nrow(sub) == 0) return(NA_character_)
  sub <- sub[order(sub$size_bytes, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
  sub$rel_path[1]
}

# Add size into content_class
if ("rel_path" %in% colnames(content_class) && nrow(content_class) > 0) {
  content_class <- merge(
    content_class,
    file_inv[, c("rel_path", "size_bytes", "size_human"), drop = FALSE],
    by = "rel_path",
    all.x = TRUE,
    sort = FALSE
  )
}

gsms <- sort(unique(manual_inv$gsm))
gsms <- gsms[!is.na(gsms) & gsms != ""]

read_plan_rows <- list()

for (gsm in gsms) {
  arch_row <- manual_inv[manual_inv$gsm == gsm, , drop = FALSE]
  
  sub <- content_class[content_class$gsm == gsm, , drop = FALSE]
  
  matrix_files <- sub$rel_path[grepl("matrix_or_count_file|adt_matrix_or_count_file", sub$predicted_class)]
  metadata_files <- sub$rel_path[sub$predicted_class == "cell_metadata_file"]
  feature_files <- sub$rel_path[sub$predicted_class %in% c("feature_or_gene_file", "adt_feature_or_antibody_file")]
  barcode_files <- sub$rel_path[sub$predicted_class == "barcode_file"]
  
  rna_matrix <- if (length(matrix_files) > 0) {
    non_adt <- matrix_files[!grepl("adt", matrix_files, ignore.case = TRUE)]
    if (length(non_adt) > 0) non_adt[1] else matrix_files[1]
  } else NA_character_
  
  adt_matrix <- if (length(matrix_files) > 0) {
    adt <- matrix_files[grepl("adt", matrix_files, ignore.case = TRUE)]
    if (length(adt) > 0) adt[1] else NA_character_
  } else NA_character_
  
  read_plan_rows[[length(read_plan_rows) + 1]] <- data.frame(
    gsm = gsm,
    archive_file = ifelse(nrow(arch_row) > 0, arch_row$file_name[1], NA_character_),
    patient_id = ifelse(nrow(arch_row) > 0, arch_row$patient_id[1], NA_character_),
    fraction = ifelse(nrow(arch_row) > 0, arch_row$fraction[1], NA_character_),
    n_extracted_files = nrow(sub),
    n_matrix_or_count_files = length(matrix_files),
    n_metadata_files = length(metadata_files),
    n_feature_or_gene_files = length(feature_files),
    n_barcode_files = length(barcode_files),
    rna_matrix_candidate = rna_matrix,
    adt_matrix_candidate = adt_matrix,
    metadata_candidate = ifelse(length(metadata_files) > 0, metadata_files[1], NA_character_),
    feature_candidate = ifelse(length(feature_files) > 0, feature_files[1], NA_character_),
    barcode_candidate = ifelse(length(barcode_files) > 0, barcode_files[1], NA_character_),
    all_files_preview = collapse_vec(sub$rel_path, n = 20),
    stringsAsFactors = FALSE
  )
}

read_plan <- rbind_fill(read_plan_rows)
write_csv_safe(read_plan, "08_per_GSM_read_plan_candidate.csv")

############################################################
# 7. Feature/gene coverage from feature-like files
############################################################

log_msg("[STEP 5] Gene coverage audit from content-detected feature files...")

gene_req <- utils::read.csv(GENE_REQUIREMENTS_CSV, stringsAsFactors = FALSE, check.names = FALSE)
gene_req$gene <- as.character(gene_req$gene)
gene_req$module <- as.character(gene_req$module)

feature_candidate_paths <- content_class$rel_path[
  content_class$predicted_class %in% c("feature_or_gene_file", "adt_feature_or_antibody_file")
]

feature_candidate_abs <- file.path(ROOT, feature_candidate_paths)
feature_candidate_abs <- feature_candidate_abs[file.exists(feature_candidate_abs)]

feature_rows <- list()
coverage_rows <- list()

for (ff in feature_candidate_abs) {
  log_msg("[FEATURE COVERAGE] ", rel_path_safe(ff))
  
  genes <- extract_genes_from_candidate_feature_file(ff)
  
  feature_rows[[length(feature_rows) + 1]] <- data.frame(
    feature_file = rel_path_safe(ff),
    gsm = extract_gsm(ff),
    n_gene_symbols_detected = length(genes),
    example_genes = collapse_vec(head(genes, 30), n = 30),
    stringsAsFactors = FALSE
  )
  
  for (mod in unique(gene_req$module)) {
    req <- unique(gene_req$gene[gene_req$module == mod])
    req <- req[!is.na(req) & req != ""]
    overlap <- intersect(req, genes)
    
    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      feature_file = rel_path_safe(ff),
      gsm = extract_gsm(ff),
      module = mod,
      n_required = length(req),
      n_detected = length(overlap),
      pct_detected = ifelse(length(req) > 0, round(100 * length(overlap) / length(req), 2), NA_real_),
      detected_genes_preview = collapse_vec(overlap, n = 30),
      missing_genes_preview = collapse_vec(setdiff(req, genes), n = 30),
      stringsAsFactors = FALSE
    )
  }
}

feature_gene_summary <- rbind_fill(feature_rows)
gene_coverage_summary <- rbind_fill(coverage_rows)

if (nrow(feature_gene_summary) == 0) {
  feature_gene_summary <- data.frame(
    feature_file = character(0),
    gsm = character(0),
    n_gene_symbols_detected = integer(0),
    example_genes = character(0),
    stringsAsFactors = FALSE
  )
}

if (nrow(gene_coverage_summary) == 0) {
  gene_coverage_summary <- data.frame(
    feature_file = character(0),
    gsm = character(0),
    module = character(0),
    n_required = integer(0),
    n_detected = integer(0),
    pct_detected = numeric(0),
    detected_genes_preview = character(0),
    missing_genes_preview = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(feature_gene_summary, "09_feature_gene_symbol_summary.csv")
write_csv_safe(gene_coverage_summary, "10_gene_coverage_summary.csv")

cfvi_cov <- gene_coverage_summary[gene_coverage_summary$module == "CFVI_v1_75", , drop = FALSE]

best_cfvi_coverage <- if (nrow(cfvi_cov) > 0) {
  max(cfvi_cov$pct_detected, na.rm = TRUE)
} else {
  NA_real_
}

median_cfvi_coverage <- if (nrow(cfvi_cov) > 0) {
  median(cfvi_cov$pct_detected, na.rm = TRUE)
} else {
  NA_real_
}

############################################################
# 8. GEO sample metadata and response check
############################################################

log_msg("[STEP 6] Checking GEO metadata response availability...")

sample_meta <- utils::read.csv(SAMPLE_METADATA_CSV, stringsAsFactors = FALSE, check.names = FALSE)

geo_rows <- list()

for (i in seq_len(nrow(sample_meta))) {
  row_text <- paste(as.character(unlist(sample_meta[i, , drop = FALSE])), collapse = " | ")
  
  geo_accession <- if ("geo_accession" %in% colnames(sample_meta)) as.character(sample_meta$geo_accession[i]) else NA_character_
  
  geo_rows[[length(geo_rows) + 1]] <- data.frame(
    row_index = i,
    gsm = geo_accession,
    title = if ("title" %in% colnames(sample_meta)) as.character(sample_meta$title[i]) else NA_character_,
    source_name_ch1 = if ("source_name_ch1" %in% colnames(sample_meta)) as.character(sample_meta$source_name_ch1[i]) else NA_character_,
    inferred_patient_id = extract_patient(row_text),
    inferred_fraction = extract_fraction(row_text),
    inferred_response = infer_response_from_text(row_text),
    all_text_preview = substr(row_text, 1, 1500),
    stringsAsFactors = FALSE
  )
}

geo_curated <- rbind_fill(geo_rows)

sample_map <- merge(
  read_plan,
  geo_curated,
  by = "gsm",
  all.x = TRUE,
  sort = FALSE
)

sample_map$patient_id_final <- ifelse(
  !is.na(sample_map$patient_id) & sample_map$patient_id != "",
  sample_map$patient_id,
  sample_map$inferred_patient_id
)

sample_map$fraction_final <- ifelse(
  !is.na(sample_map$fraction) & sample_map$fraction != "",
  sample_map$fraction,
  sample_map$inferred_fraction
)

sample_map$response_final <- sample_map$inferred_response

write_csv_safe(geo_curated, "11_GEO_sample_metadata_response_check.csv")
write_csv_safe(sample_map, "12_sample_map_with_read_plan_and_response_check.csv")

############################################################
# 9. Decision synthesis
############################################################

log_msg("[STEP 7] Writing decision synthesis...")

n_archives <- length(manual_files)
n_expected_present <- sum(expected_presence$present)
n_extracted_files <- nrow(file_inv)

n_matrix_files <- sum(content_class$predicted_class %in% c("matrix_or_count_file", "adt_matrix_or_count_file"), na.rm = TRUE)
n_metadata_files <- sum(content_class$predicted_class == "cell_metadata_file", na.rm = TRUE)
n_feature_files <- sum(content_class$predicted_class %in% c("feature_or_gene_file", "adt_feature_or_antibody_file"), na.rm = TRUE)
n_barcode_files <- sum(content_class$predicted_class == "barcode_file", na.rm = TRUE)

n_gsm_with_matrix <- sum(read_plan$n_matrix_or_count_files > 0, na.rm = TRUE)
n_gsm_with_metadata <- sum(read_plan$n_metadata_files > 0, na.rm = TRUE)
n_gsm_with_features <- sum(read_plan$n_feature_or_gene_files > 0, na.rm = TRUE)
n_gsm_with_barcodes <- sum(read_plan$n_barcode_files > 0, na.rm = TRUE)

n_patients <- length(unique(sample_map$patient_id_final[!is.na(sample_map$patient_id_final) & sample_map$patient_id_final != ""]))
n_fractions <- length(unique(sample_map$fraction_final[!is.na(sample_map$fraction_final) & sample_map$fraction_final != ""]))
response_values <- unique(sample_map$response_final[!is.na(sample_map$response_final) & sample_map$response_final != ""])
n_response_values <- length(response_values)

has_all_expected <- n_expected_present == length(EXPECTED_ARCHIVES)
has_matrix_all_or_most <- n_gsm_with_matrix >= 15
has_metadata_all_or_most <- n_gsm_with_metadata >= 15
has_feature_all_or_most <- n_gsm_with_features >= 15 || !is.na(best_cfvi_coverage)
has_barcode_all_or_most <- n_gsm_with_barcodes >= 15
has_good_gene_coverage <- !is.na(best_cfvi_coverage) && best_cfvi_coverage >= 60
has_partial_gene_coverage <- !is.na(best_cfvi_coverage) && best_cfvi_coverage >= 35
has_patient_map <- n_patients >= 2
has_fraction_map <- n_fractions >= 2
has_response_map <- n_response_values >= 2

if (has_all_expected && has_matrix_all_or_most && has_metadata_all_or_most &&
    has_patient_map && has_fraction_map && has_response_map && has_good_gene_coverage) {
  recommendation <- "GO_PROCESSING_WITH_RESPONSE_PSEUDOBULK"
  reason <- paste(
    "Content-based inspection recovered matrix/metadata structure, patient/fraction/response mapping, and good gene coverage.",
    "Proceed to format-specific processing pilot."
  )
} else if (has_all_expected && has_matrix_all_or_most && has_metadata_all_or_most &&
           has_patient_map && has_fraction_map && !has_response_map &&
           (has_good_gene_coverage || has_partial_gene_coverage || has_feature_all_or_most)) {
  recommendation <- "GO_PROCESSING_CELL_STATE_ONLY_NO_RESPONSE_CLAIM"
  reason <- paste(
    "Dataset appears technically usable for cell-state/fraction-level single-cell architecture,",
    "but response labels are absent. Response-stratified claims are forbidden unless external response metadata is recovered."
  )
} else if (has_all_expected && has_matrix_all_or_most && has_metadata_all_or_most &&
           has_patient_map && has_fraction_map && !has_response_map) {
  recommendation <- "CONDITIONAL_GO_NEED_FEATURE_GENE_MAPPING"
  reason <- paste(
    "Matrix/metadata and patient/fraction map are present, but gene feature mapping or coverage is not yet confirmed.",
    "Next step should inspect exact matrix-feature pairing."
  )
} else if (has_all_expected && n_matrix_files > 0 && n_metadata_files > 0 && has_patient_map) {
  recommendation <- "CONDITIONAL_FORMAT_MANUAL_REVIEW"
  reason <- paste(
    "Some matrix/metadata structure exists but not consistently across all GSMs.",
    "Manual review of 06_content_based_file_classification.csv and 08_per_GSM_read_plan_candidate.csv is required."
  )
} else {
  recommendation <- "STOP_GSE236233_NOT_PROCESSABLE_FROM_CURRENT_FILES"
  reason <- paste(
    "Content-based inspection still failed to recover a reliable matrix/metadata/gene structure.",
    "Do not proceed to scRNA processing."
  )
}

summary_df <- data.frame(
  item = c(
    "manual_archives_found",
    "expected_archives_present",
    "expected_archives_total",
    "extracted_files_total",
    "content_class_matrix_or_count_files",
    "content_class_cell_metadata_files",
    "content_class_feature_or_gene_files",
    "content_class_barcode_files",
    "GSMs_with_matrix_or_count_files",
    "GSMs_with_metadata_files",
    "GSMs_with_feature_or_gene_files",
    "GSMs_with_barcode_files",
    "best_CFVI_v1_75_coverage_pct",
    "median_CFVI_v1_75_coverage_pct",
    "patients_detected",
    "patient_ids",
    "fractions_detected",
    "fraction_labels",
    "response_classes_detected",
    "response_labels",
    "recommendation"
  ),
  value = c(
    n_archives,
    n_expected_present,
    length(EXPECTED_ARCHIVES),
    n_extracted_files,
    n_matrix_files,
    n_metadata_files,
    n_feature_files,
    n_barcode_files,
    n_gsm_with_matrix,
    n_gsm_with_metadata,
    n_gsm_with_features,
    n_gsm_with_barcodes,
    ifelse(is.na(best_cfvi_coverage), "NA", as.character(best_cfvi_coverage)),
    ifelse(is.na(median_cfvi_coverage), "NA", as.character(median_cfvi_coverage)),
    n_patients,
    collapse_vec(unique(sample_map$patient_id_final), n = 60),
    n_fractions,
    collapse_vec(unique(sample_map$fraction_final), n = 60),
    n_response_values,
    collapse_vec(response_values, n = 60),
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "13_manual_content_probe_summary.csv")

report_lines <- c(
  "GSE236233 MANUAL CONTENT-BASED PROBE REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  paste0("Manual archive directory: ", MANUAL_DIR),
  paste0("Extraction directory: ", EXTRACT_ALL_DIR),
  "",
  "1) Archive and extraction",
  paste0("   - manual archives found: ", n_archives),
  paste0("   - expected archives present: ", n_expected_present, "/", length(EXPECTED_ARCHIVES)),
  paste0("   - extracted files total: ", n_extracted_files),
  "",
  "2) Content-based file classification",
  paste0("   - matrix/count files: ", n_matrix_files),
  paste0("   - cell metadata files: ", n_metadata_files),
  paste0("   - feature/gene files: ", n_feature_files),
  paste0("   - barcode files: ", n_barcode_files),
  paste0("   - GSMs with matrix/count files: ", n_gsm_with_matrix, "/", n_archives),
  paste0("   - GSMs with metadata files: ", n_gsm_with_metadata, "/", n_archives),
  paste0("   - GSMs with feature/gene files: ", n_gsm_with_features, "/", n_archives),
  paste0("   - GSMs with barcode files: ", n_gsm_with_barcodes, "/", n_archives),
  "",
  "3) Gene coverage",
  paste0("   - best CFVI_v1_75 coverage: ", ifelse(is.na(best_cfvi_coverage), "NA", paste0(best_cfvi_coverage, "%"))),
  paste0("   - median CFVI_v1_75 coverage: ", ifelse(is.na(median_cfvi_coverage), "NA", paste0(median_cfvi_coverage, "%"))),
  "",
  "4) Metadata and statistical unit",
  paste0("   - patients detected: ", n_patients),
  paste0("   - patient IDs: ", collapse_vec(unique(sample_map$patient_id_final), n = 60)),
  paste0("   - fractions detected: ", n_fractions),
  paste0("   - fraction labels: ", collapse_vec(unique(sample_map$fraction_final), n = 60)),
  paste0("   - response classes detected: ", n_response_values),
  paste0("   - response labels: ", collapse_vec(response_values, n = 60)),
  "",
  "5) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "6) Hard interpretation",
  "   - If response classes remain zero, GSE236233 cannot support response-stratified single-cell statistics.",
  "   - If matrix and metadata are recoverable, it can still rescue the primitive/cell-state architecture of the manuscript.",
  "   - The next valid analysis unit is sample/patient/fraction pseudo-bulk, not individual cells.",
  "   - Do not run UMAP/story figures until read plan and gene coverage are confirmed.",
  "",
  "7) Files to send back",
  "   - Full console output",
  "   - 13_manual_content_probe_summary.csv",
  "   - 14_next_step_manual_content_probe_decision.txt",
  "   - 06_content_based_file_classification.csv",
  "   - 07_content_class_summary.csv",
  "   - 08_per_GSM_read_plan_candidate.csv",
  "   - 09_feature_gene_symbol_summary.csv",
  "   - 10_gene_coverage_summary.csv",
  "   - 12_sample_map_with_read_plan_and_response_check.csv",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "14_next_step_manual_content_probe_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 14_next_step_manual_content_probe_decision.txt")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 98_session_info.txt")

############################################################
# 10. Final console summary
############################################################

log_msg(make_line("-"))
log_msg("MANUAL CONTENT-BASED PROBE COMPLETE")
log_msg("Manual archives found: ", n_archives)
log_msg("Expected archives present: ", n_expected_present, "/", length(EXPECTED_ARCHIVES))
log_msg("Extracted files total: ", n_extracted_files)
log_msg("Matrix/count files: ", n_matrix_files)
log_msg("Cell metadata files: ", n_metadata_files)
log_msg("Feature/gene files: ", n_feature_files)
log_msg("Barcode files: ", n_barcode_files)
log_msg("GSMs with matrix/count files: ", n_gsm_with_matrix, "/", n_archives)
log_msg("GSMs with metadata files: ", n_gsm_with_metadata, "/", n_archives)
log_msg("Best CFVI coverage: ", ifelse(is.na(best_cfvi_coverage), "NA", paste0(best_cfvi_coverage, "%")))
log_msg("Patients detected: ", n_patients)
log_msg("Fractions detected: ", n_fractions)
log_msg("Response classes detected: ", n_response_values)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files:\n")
cat("1) ", file.path(OUT_DIR, "13_manual_content_probe_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "14_next_step_manual_content_probe_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "06_content_based_file_classification.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "07_content_class_summary.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "08_per_GSM_read_plan_candidate.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "09_feature_gene_symbol_summary.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "10_gene_coverage_summary.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "12_sample_map_with_read_plan_and_response_check.csv"), "\n\n", sep = "")