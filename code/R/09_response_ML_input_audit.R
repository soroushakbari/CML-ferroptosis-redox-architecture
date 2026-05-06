############################################################
# 14_response_ML_robustness_input_audit.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Audit readiness for response ML robustness analyses:
#   - GSE14671
#   - GSE2535
#
# This script does NOT train final models.
# It checks:
#   1) Response cohort RDS objects are readable.
#   2) Expression matrix / sample metadata can be extracted.
#   3) Response label candidate columns exist.
#   4) CFVI/module genes are covered.
#   5) Existing score/ML outputs are discoverable.
#   6) A clean feature matrix can be assembled for next script.
#
# Next script, if this passes:
#   15_response_ML_permutation_bootstrap.R
#
# Guardrails:
#   - no clinical prediction claim
#   - no validated biomarker language
#   - ML is exploratory robustness / feature-prioritization only
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_input_audit"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "ML_robustness"
)

GSE14671_SE <- file.path(ROOT, "data_processed", "bulk", "GSE14671_SE.rds")
GSE2535_SE  <- file.path(ROOT, "data_processed", "bulk", "GSE2535_SE.rds")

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

CORE_MODULES <- c(
  "FRG_Driver_core",
  "FRG_Suppressor_core",
  "Iron_Metabolism_core",
  "Antioxidant_GPX4_axis",
  "Lipid_Peroxidation_core",
  "GSH_NADPH_axis"
)

RESPONSE_COHORTS <- data.frame(
  cohort = c("GSE14671", "GSE2535"),
  rds_path = c(GSE14671_SE, GSE2535_SE),
  intended_role = c(
    "Primary baseline response cohort",
    "Independent baseline response cohort"
  ),
  stringsAsFactors = FALSE
)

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

standardize_gene <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', "", x, fixed = TRUE)
  toupper(x)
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
  
  z <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = ncol(mat),
    dimnames = dimnames(mat)
  )
  
  z[keep, ] <- sweep(mat[keep, , drop = FALSE], 1, mu[keep], "-")
  z[keep, ] <- sweep(z[keep, , drop = FALSE], 1, sdv[keep], "/")
  
  attr(z, "variable_gene_keep") <- keep
  z
}

safe_read_rds <- function(path) {
  tryCatch(
    readRDS(path),
    error = function(e) {
      attr(NULL, "error_message") <- conditionMessage(e)
      NULL
    }
  )
}

extract_matrix_and_metadata <- function(obj) {
  expr <- NULL
  meta <- NULL
  assay_name <- NA_character_
  extraction_status <- "FAILED"
  
  if (is.null(obj)) {
    return(list(
      expr = NULL,
      meta = NULL,
      assay_name = NA_character_,
      extraction_status = "NULL_OBJECT"
    ))
  }
  
  if (inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      return(list(
        expr = NULL,
        meta = NULL,
        assay_name = NA_character_,
        extraction_status = "SummarizedExperiment_PACKAGE_UNAVAILABLE"
      ))
    }
    
    assay_names <- SummarizedExperiment::assayNames(obj)
    
    if (length(assay_names) > 0) {
      preferred <- assay_names[
        grepl("log|expr|norm|cpm|tpm|vst|rlog", assay_names, ignore.case = TRUE)
      ]
      
      assay_name <- ifelse(length(preferred) > 0, preferred[1], assay_names[1])
      
      expr <- SummarizedExperiment::assay(obj, assay_name)
    } else {
      expr <- SummarizedExperiment::assay(obj)
      assay_name <- "assay_1"
    }
    
    meta <- as.data.frame(SummarizedExperiment::colData(obj))
    extraction_status <- "SummarizedExperiment_OK"
  } else if (inherits(obj, "ExpressionSet")) {
    if (!requireNamespace("Biobase", quietly = TRUE)) {
      return(list(
        expr = NULL,
        meta = NULL,
        assay_name = NA_character_,
        extraction_status = "ExpressionSet_PACKAGE_UNAVAILABLE"
      ))
    }
    
    expr <- Biobase::exprs(obj)
    meta <- as.data.frame(Biobase::pData(obj))
    assay_name <- "exprs"
    extraction_status <- "ExpressionSet_OK"
  } else if (is.list(obj)) {
    nms <- names(obj)
    
    expr_candidates <- c(
      "expr", "exprs", "expression", "assay", "assays",
      "matrix", "mat", "counts", "logCPM", "logcpm"
    )
    
    meta_candidates <- c(
      "colData", "metadata", "pheno", "pData", "sample_info",
      "samples", "clinical"
    )
    
    expr_obj <- get_field(obj, expr_candidates)
    meta_obj <- get_field(obj, meta_candidates)
    
    if (is.list(expr_obj) && !is.matrix(expr_obj) && !is.data.frame(expr_obj)) {
      possible <- expr_obj[
        vapply(expr_obj, function(x) is.matrix(x) || is.data.frame(x), logical(1))
      ]
      if (length(possible) > 0) expr_obj <- possible[[1]]
    }
    
    if (is.matrix(expr_obj) || is.data.frame(expr_obj)) {
      expr <- as.matrix(expr_obj)
    }
    
    if (is.data.frame(meta_obj)) {
      meta <- meta_obj
    }
    
    assay_name <- "list_extracted"
    extraction_status <- ifelse(!is.null(expr), "LIST_OK", "LIST_NO_MATRIX")
  } else if (is.matrix(obj) || is.data.frame(obj)) {
    expr <- as.matrix(obj)
    meta <- data.frame(sample_id = colnames(expr), stringsAsFactors = FALSE)
    assay_name <- "matrix_object"
    extraction_status <- "MATRIX_OBJECT_OK"
  }
  
  if (!is.null(expr)) {
    expr <- as.matrix(expr)
    storage.mode(expr) <- "numeric"
  }
  
  if (!is.null(expr) && is.null(colnames(expr))) {
    colnames(expr) <- paste0("sample_", seq_len(ncol(expr)))
  }
  
  if (!is.null(expr) && is.null(rownames(expr))) {
    rownames(expr) <- paste0("gene_", seq_len(nrow(expr)))
  }
  
  if (!is.null(meta)) {
    meta <- as.data.frame(meta)
    if (nrow(meta) == ncol(expr)) {
      rownames(meta) <- colnames(expr)
    }
  }
  
  list(
    expr = expr,
    meta = meta,
    assay_name = assay_name,
    extraction_status = extraction_status
  )
}

detect_response_columns <- function(meta) {
  if (is.null(meta) || ncol(meta) == 0) {
    return(data.frame())
  }
  
  cn <- colnames(meta)
  
  response_patterns <- c(
    "response",
    "responder",
    "non.?responder",
    "mcy",
    "ccyr",
    "cytogenetic",
    "molecular",
    "outcome",
    "failure",
    "optimal",
    "warning",
    "imatinib",
    "label",
    "class",
    "group",
    "status"
  )
  
  rows <- list()
  
  for (col in cn) {
    vals <- as.character(meta[[col]])
    vals_nonmiss <- vals[!is.na(vals) & vals != ""]
    uniq <- unique(vals_nonmiss)
    
    name_hit <- any(grepl(paste(response_patterns, collapse = "|"), col, ignore.case = TRUE))
    value_hit <- any(grepl(paste(response_patterns, collapse = "|"), uniq, ignore.case = TRUE))
    
    if (name_hit || value_hit) {
      rows[[length(rows) + 1]] <- data.frame(
        column = col,
        name_hit = name_hit,
        value_hit = value_hit,
        n_unique_nonmissing = length(uniq),
        n_nonmissing = length(vals_nonmiss),
        unique_values_preview = collapse_vec(uniq, n = 30),
        stringsAsFactors = FALSE
      )
    }
  }
  
  rbind_fill(rows)
}

detect_score_columns <- function(meta) {
  if (is.null(meta) || ncol(meta) == 0) {
    return(data.frame())
  }
  
  cn <- colnames(meta)
  
  score_patterns <- c(
    "score",
    "cfvi",
    "ferro",
    "redox",
    "frg",
    "iron",
    "gpx4",
    "lipid",
    "gsh",
    "nadph",
    "oxidative",
    "ros",
    "fatty",
    "unfolded",
    "myc",
    "hallmark",
    "module",
    "ssgsea",
    "gsva"
  )
  
  hit <- grepl(paste(score_patterns, collapse = "|"), cn, ignore.case = TRUE)
  
  if (!any(hit)) {
    return(data.frame())
  }
  
  rows <- lapply(cn[hit], function(col) {
    x <- meta[[col]]
    
    data.frame(
      column = col,
      class = paste(class(x), collapse = ";"),
      numeric_like = suppressWarnings(mean(!is.na(as.numeric(as.character(x)))) > 0.8),
      n_nonmissing = sum(!is.na(x) & as.character(x) != ""),
      unique_values_preview = collapse_vec(unique(as.character(x)), n = 20),
      stringsAsFactors = FALSE
    )
  })
  
  rbind_fill(rows)
}

compute_features_from_expression <- function(expr, gene_req_core, cfvi_loadings, cfvi_genes) {
  if (is.null(expr) || nrow(expr) == 0 || ncol(expr) == 0) {
    return(list(
      feature_df = data.frame(),
      coverage_df = data.frame(),
      score_usage_df = data.frame()
    ))
  }
  
  rownames(expr) <- standardize_gene(rownames(expr))
  rownames(expr) <- make.unique(rownames(expr))
  
  z <- scale_rows_clean(expr)
  variable_keep <- attr(z, "variable_gene_keep")
  
  feature_df <- data.frame(
    sample_id = colnames(expr),
    stringsAsFactors = FALSE
  )
  
  coverage_rows <- list()
  usage_rows <- list()
  
  for (mod in unique(gene_req_core$module)) {
    req <- unique(gene_req_core$gene[gene_req_core$module == mod])
    detected <- intersect(req, rownames(expr))
    variable <- intersect(req, rownames(z)[variable_keep])
    
    score_col <- paste0("computed_", mod)
    
    if (length(variable) >= 3) {
      feature_df[[score_col]] <- colMeans(z[variable, , drop = FALSE], na.rm = TRUE)
    } else {
      feature_df[[score_col]] <- NA_real_
    }
    
    coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
      module = mod,
      n_required = length(req),
      n_detected = length(detected),
      pct_detected = ifelse(length(req) > 0, round(100 * length(detected) / length(req), 2), NA_real_),
      n_variable_used = length(variable),
      pct_variable_used = ifelse(length(req) > 0, round(100 * length(variable) / length(req), 2), NA_real_),
      detected_preview = collapse_vec(detected, n = 40),
      missing_preview = collapse_vec(setdiff(req, rownames(expr)), n = 40),
      stringsAsFactors = FALSE
    )
    
    usage_rows[[length(usage_rows) + 1]] <- data.frame(
      score_column = score_col,
      module = mod,
      score_computed = length(variable) >= 3,
      n_genes_used = length(variable),
      genes_used_preview = collapse_vec(variable, n = 40),
      stringsAsFactors = FALSE
    )
  }
  
  load_genes <- intersect(names(cfvi_loadings), rownames(z)[variable_keep])
  load_genes <- load_genes[!is.na(load_genes) & load_genes != ""]
  
  if (length(load_genes) >= 10) {
    w <- cfvi_loadings[load_genes]
    w <- w / sqrt(sum(w^2, na.rm = TRUE))
    weighted_z <- sweep(z[load_genes, , drop = FALSE], 1, w, "*")
    feature_df$computed_CFVI_weighted_PC1_like <- colSums(weighted_z, na.rm = TRUE)
  } else {
    feature_df$computed_CFVI_weighted_PC1_like <- NA_real_
  }
  
  usage_rows[[length(usage_rows) + 1]] <- data.frame(
    score_column = "computed_CFVI_weighted_PC1_like",
    module = "CFVI_weighted_PC1_like",
    score_computed = length(load_genes) >= 10,
    n_genes_used = length(load_genes),
    genes_used_preview = collapse_vec(load_genes, n = 40),
    stringsAsFactors = FALSE
  )
  
  list(
    feature_df = feature_df,
    coverage_df = rbind_fill(coverage_rows),
    score_usage_df = rbind_fill(usage_rows)
  )
}

############################################################
# 2. Preconditions
############################################################

if (!dir.exists(ROOT)) stop_clear("Project root does not exist.")

required_files <- c(GSE14671_SE, GSE2535_SE, CFVI_MODEL_PATH, GENE_REQUIREMENTS_CSV)
missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop_clear(paste0(
    "Missing required files:\n",
    paste(missing_files, collapse = "\n")
  ))
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_response_ML_input_audit_console_log.txt")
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
log_msg("RESPONSE ML ROBUSTNESS INPUT AUDIT")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Load gene requirements and CFVI model
############################################################

log_msg("[STEP 1] Loading gene requirements and CFVI model...")

gene_req_all <- utils::read.csv(GENE_REQUIREMENTS_CSV, stringsAsFactors = FALSE, check.names = FALSE)
gene_req_all$module <- as.character(gene_req_all$module)
gene_req_all$gene <- standardize_gene(gene_req_all$gene)

gene_req_core <- unique(gene_req_all[
  gene_req_all$module %in% c("CFVI_v1_75", CORE_MODULES) &
    !is.na(gene_req_all$gene) &
    gene_req_all$gene != "",
  c("module", "gene")
])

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

log_msg("[INFO] Core gene requirement rows: ", nrow(gene_req_core))
log_msg("[INFO] CFVI genes: ", length(cfvi_genes))
log_msg("[INFO] CFVI loadings: ", length(cfvi_loadings))

############################################################
# 5. Inspect response cohorts
############################################################

log_msg("[STEP 2] Inspecting response cohort objects...")

object_rows <- list()
metadata_col_rows <- list()
response_col_rows <- list()
score_col_rows <- list()
coverage_rows_all <- list()
usage_rows_all <- list()
feature_rows_all <- list()

for (i in seq_len(nrow(RESPONSE_COHORTS))) {
  cohort <- RESPONSE_COHORTS$cohort[i]
  rds_path <- RESPONSE_COHORTS$rds_path[i]
  
  log_msg("[COHORT] ", cohort)
  
  obj <- safe_read_rds(rds_path)
  
  if (is.null(obj)) {
    object_rows[[length(object_rows) + 1]] <- data.frame(
      cohort = cohort,
      rds_path = rds_path,
      file_exists = file.exists(rds_path),
      read_status = "READ_FAILED",
      object_class = NA_character_,
      extraction_status = NA_character_,
      assay_name = NA_character_,
      n_genes = NA_integer_,
      n_samples = NA_integer_,
      n_metadata_columns = NA_integer_,
      stringsAsFactors = FALSE
    )
    next
  }
  
  extracted <- extract_matrix_and_metadata(obj)
  expr <- extracted$expr
  meta <- extracted$meta
  
  object_rows[[length(object_rows) + 1]] <- data.frame(
    cohort = cohort,
    rds_path = rds_path,
    file_exists = file.exists(rds_path),
    read_status = "READ_OK",
    object_class = paste(class(obj), collapse = ";"),
    extraction_status = extracted$extraction_status,
    assay_name = extracted$assay_name,
    n_genes = ifelse(is.null(expr), NA_integer_, nrow(expr)),
    n_samples = ifelse(is.null(expr), NA_integer_, ncol(expr)),
    n_metadata_columns = ifelse(is.null(meta), NA_integer_, ncol(meta)),
    gene_id_preview = ifelse(is.null(expr), "", collapse_vec(head(rownames(expr), 20), n = 20)),
    sample_id_preview = ifelse(is.null(expr), "", collapse_vec(head(colnames(expr), 20), n = 20)),
    stringsAsFactors = FALSE
  )
  
  if (!is.null(meta) && ncol(meta) > 0) {
    meta_cols <- data.frame(
      cohort = cohort,
      column = colnames(meta),
      class = vapply(meta, function(x) paste(class(x), collapse = ";"), character(1)),
      n_nonmissing = vapply(meta, function(x) sum(!is.na(x) & as.character(x) != ""), integer(1)),
      n_unique_nonmissing = vapply(meta, function(x) length(unique(as.character(x[!is.na(x) & as.character(x) != ""]))), integer(1)),
      unique_values_preview = vapply(meta, function(x) collapse_vec(unique(as.character(x)), n = 12), character(1)),
      stringsAsFactors = FALSE
    )
    
    metadata_col_rows[[length(metadata_col_rows) + 1]] <- meta_cols
    
    resp_cols <- detect_response_columns(meta)
    if (nrow(resp_cols) > 0) {
      resp_cols$cohort <- cohort
      response_col_rows[[length(response_col_rows) + 1]] <- resp_cols[, c(
        "cohort",
        "column",
        "name_hit",
        "value_hit",
        "n_unique_nonmissing",
        "n_nonmissing",
        "unique_values_preview"
      )]
    }
    
    score_cols <- detect_score_columns(meta)
    if (nrow(score_cols) > 0) {
      score_cols$cohort <- cohort
      score_col_rows[[length(score_col_rows) + 1]] <- score_cols[, c(
        "cohort",
        "column",
        "class",
        "numeric_like",
        "n_nonmissing",
        "unique_values_preview"
      )]
    }
  }
  
  if (!is.null(expr) && nrow(expr) > 0 && ncol(expr) > 0) {
    computed <- compute_features_from_expression(
      expr = expr,
      gene_req_core = gene_req_core,
      cfvi_loadings = cfvi_loadings,
      cfvi_genes = cfvi_genes
    )
    
    cov <- computed$coverage_df
    cov$cohort <- cohort
    coverage_rows_all[[length(coverage_rows_all) + 1]] <- cov[, c(
      "cohort",
      "module",
      "n_required",
      "n_detected",
      "pct_detected",
      "n_variable_used",
      "pct_variable_used",
      "detected_preview",
      "missing_preview"
    )]
    
    usage <- computed$score_usage_df
    usage$cohort <- cohort
    usage_rows_all[[length(usage_rows_all) + 1]] <- usage[, c(
      "cohort",
      "score_column",
      "module",
      "score_computed",
      "n_genes_used",
      "genes_used_preview"
    )]
    
    feat <- computed$feature_df
    feat$cohort <- cohort
    
    if (!is.null(meta) && nrow(meta) == nrow(feat)) {
      feat$sample_rowname <- rownames(meta)
      
      # Add top response candidate columns as raw metadata previews.
      resp_cols <- detect_response_columns(meta)
      
      if (nrow(resp_cols) > 0) {
        top_resp <- head(resp_cols$column, 5)
        
        for (cc in top_resp) {
          feat[[paste0("metadata_", make.names(cc))]] <- as.character(meta[[cc]])
        }
      }
    } else {
      feat$sample_rowname <- feat$sample_id
    }
    
    feature_rows_all[[length(feature_rows_all) + 1]] <- feat
  }
}

object_summary <- rbind_fill(object_rows)
metadata_columns <- rbind_fill(metadata_col_rows)
response_columns <- rbind_fill(response_col_rows)
score_columns <- rbind_fill(score_col_rows)
coverage_all <- rbind_fill(coverage_rows_all)
usage_all <- rbind_fill(usage_rows_all)
computed_feature_preview <- rbind_fill(feature_rows_all)

write_csv_safe(object_summary, "01_response_cohort_object_summary.csv")
write_csv_safe(metadata_columns, "02_response_metadata_columns_full.csv")
write_csv_safe(response_columns, "03_response_label_candidate_columns.csv")
write_csv_safe(score_columns, "04_existing_score_feature_candidate_columns.csv")
write_csv_safe(coverage_all, "05_response_cohort_gene_coverage.csv")
write_csv_safe(usage_all, "06_response_cohort_computed_score_gene_usage.csv")
write_csv_safe(computed_feature_preview, "07_response_cohort_computed_feature_matrix_preview.csv")

saveRDS(
  computed_feature_preview,
  file.path(DATA_OUT_DIR, "response_cohort_computed_feature_matrix_preview.rds")
)

log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "response_cohort_computed_feature_matrix_preview.rds")))

############################################################
# 6. Existing ML/response file inventory
############################################################

log_msg("[STEP 3] Scanning existing ML/response outputs...")

scan_dirs <- c(
  file.path(ROOT, "results"),
  file.path(ROOT, "tables"),
  file.path(ROOT, "metadata"),
  file.path(ROOT, "data_processed"),
  file.path(ROOT, "manuscript_review")
)

all_files <- safe_list_files(scan_dirs, recursive = TRUE, full.names = TRUE)

ml_patterns <- paste(
  c(
    "ML",
    "machine",
    "response",
    "responder",
    "non.?responder",
    "GSE14671",
    "GSE2535",
    "roc",
    "auc",
    "precision",
    "recall",
    "xgboost",
    "elastic",
    "logit",
    "bootstrap",
    "permutation"
  ),
  collapse = "|"
)

ml_files <- all_files[grepl(ml_patterns, basename(all_files), ignore.case = TRUE) |
                        grepl(ml_patterns, dirname(all_files), ignore.case = TRUE)]

if (length(ml_files) > 0) {
  fi <- file.info(ml_files)
  
  ml_inventory <- data.frame(
    rel_path = vapply(ml_files, rel_path_safe, character(1)),
    file_name = basename(ml_files),
    extension = tolower(tools::file_ext(ml_files)),
    size_bytes = as.numeric(fi$size),
    modified_time = as.character(fi$mtime),
    stringsAsFactors = FALSE
  )
  
  ml_inventory <- ml_inventory[order(ml_inventory$rel_path), ]
} else {
  ml_inventory <- data.frame(
    rel_path = character(0),
    file_name = character(0),
    extension = character(0),
    size_bytes = numeric(0),
    modified_time = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(ml_inventory, "08_existing_ML_response_file_inventory.csv")

############################################################
# 7. Decision synthesis
############################################################

log_msg("[STEP 4] Writing decision synthesis...")

n_cohorts_read_ok <- sum(object_summary$read_status == "READ_OK", na.rm = TRUE)
n_cohorts_expr_ok <- sum(!is.na(object_summary$n_genes) & object_summary$n_genes > 0 &
                           !is.na(object_summary$n_samples) & object_summary$n_samples > 0)

n_response_candidate_rows <- nrow(response_columns)
n_existing_score_candidate_rows <- nrow(score_columns)

cfvi_cov <- coverage_all[coverage_all$module == "CFVI_v1_75", , drop = FALSE]

min_cfvi_cov <- if (nrow(cfvi_cov) > 0) {
  suppressWarnings(min(cfvi_cov$pct_detected, na.rm = TRUE))
} else {
  NA_real_
}

if (!is.finite(min_cfvi_cov)) min_cfvi_cov <- NA_real_

computed_score_counts <- aggregate(
  score_computed ~ cohort,
  data = usage_all,
  FUN = function(x) sum(x, na.rm = TRUE)
)

min_computed_scores <- if (nrow(computed_score_counts) > 0) {
  min(computed_score_counts$score_computed, na.rm = TRUE)
} else {
  0
}

has_two_cohorts <- n_cohorts_read_ok == 2 && n_cohorts_expr_ok == 2
has_response_candidates <- n_response_candidate_rows >= 2
has_good_coverage <- !is.na(min_cfvi_cov) && min_cfvi_cov >= 60
has_enough_computed_features <- min_computed_scores >= 6

if (has_two_cohorts && has_response_candidates && has_good_coverage && has_enough_computed_features) {
  recommendation <- "GO_FOR_RESPONSE_ML_ROBUSTNESS_SCRIPT"
  reason <- paste(
    "Both response cohorts are readable, response-label candidate columns were detected,",
    "and computed CFVI/module features are available with acceptable gene coverage.",
    "Proceed to permutation/bootstrap robustness, but keep claims exploratory."
  )
} else if (has_two_cohorts && has_good_coverage && has_enough_computed_features && !has_response_candidates) {
  recommendation <- "HOLD_NEED_MANUAL_RESPONSE_LABEL_SELECTION"
  reason <- paste(
    "Both response cohorts and features are available, but response-label columns were not confidently detected.",
    "Inspect 03_response_label_candidate_columns.csv and metadata manually before modeling."
  )
} else {
  recommendation <- "STOP_ML_ROBUSTNESS_INPUTS_NOT_READY"
  reason <- paste(
    "Required inputs for robust response ML are incomplete.",
    "Do not run permutation/bootstrap until cohort objects, labels, and features are resolved."
  )
}

summary_df <- data.frame(
  item = c(
    "response_cohorts_read_OK",
    "response_cohorts_expression_OK",
    "response_label_candidate_rows",
    "existing_score_candidate_rows",
    "minimum_CFVI_v1_75_gene_coverage_pct",
    "minimum_number_computed_scores_per_cohort",
    "existing_ML_response_files_detected",
    "recommendation"
  ),
  value = c(
    n_cohorts_read_ok,
    n_cohorts_expr_ok,
    n_response_candidate_rows,
    n_existing_score_candidate_rows,
    ifelse(is.na(min_cfvi_cov), "NA", as.character(min_cfvi_cov)),
    min_computed_scores,
    nrow(ml_inventory),
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "09_response_ML_input_audit_summary.csv")

report_lines <- c(
  "RESPONSE ML ROBUSTNESS INPUT AUDIT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Cohort-readiness status",
  paste0("   - response cohorts read OK: ", n_cohorts_read_ok, "/2"),
  paste0("   - response cohorts expression OK: ", n_cohorts_expr_ok, "/2"),
  paste0("   - response label candidate rows: ", n_response_candidate_rows),
  paste0("   - existing score candidate rows: ", n_existing_score_candidate_rows),
  paste0("   - minimum CFVI_v1_75 coverage: ", ifelse(is.na(min_cfvi_cov), "NA", paste0(min_cfvi_cov, "%"))),
  paste0("   - minimum computed scores per cohort: ", min_computed_scores),
  "",
  "2) Existing ML-output inventory",
  paste0("   - ML/response-related files detected: ", nrow(ml_inventory)),
  "",
  "3) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "4) Guardrails for next script",
  "   - ML remains exploratory.",
  "   - Required: label permutation testing.",
  "   - Required: bootstrap confidence intervals.",
  "   - Required: PR-AUC interpretation relative to non-responder prevalence.",
  "   - Forbidden: validated biomarker language.",
  "   - Forbidden: clinical deployment language.",
  "",
  "5) Files to send back",
  "   - Full console output",
  "   - 09_response_ML_input_audit_summary.csv",
  "   - 10_next_step_response_ML_input_decision.txt",
  "   - 01_response_cohort_object_summary.csv",
  "   - 03_response_label_candidate_columns.csv",
  "   - 04_existing_score_feature_candidate_columns.csv",
  "   - 05_response_cohort_gene_coverage.csv",
  "   - 06_response_cohort_computed_score_gene_usage.csv",
  "   - 07_response_cohort_computed_feature_matrix_preview.csv",
  "   - 08_existing_ML_response_file_inventory.csv",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "10_next_step_response_ML_input_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 10_next_step_response_ML_input_decision.txt")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 98_session_info.txt")

############################################################
# 8. Final console
############################################################

log_msg(make_line("-"))
log_msg("RESPONSE ML INPUT AUDIT COMPLETE")
log_msg("Response cohorts read OK: ", n_cohorts_read_ok, "/2")
log_msg("Expression OK: ", n_cohorts_expr_ok, "/2")
log_msg("Response label candidate rows: ", n_response_candidate_rows)
log_msg("Existing score candidate rows: ", n_existing_score_candidate_rows)
log_msg("Minimum CFVI coverage: ", ifelse(is.na(min_cfvi_cov), "NA", paste0(min_cfvi_cov, "%")))
log_msg("Minimum computed scores per cohort: ", min_computed_scores)
log_msg("Existing ML/response files detected: ", nrow(ml_inventory))
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files:\n")
cat("1) ", file.path(OUT_DIR, "09_response_ML_input_audit_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "10_next_step_response_ML_input_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "01_response_cohort_object_summary.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "03_response_label_candidate_columns.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "04_existing_score_feature_candidate_columns.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "05_response_cohort_gene_coverage.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "06_response_cohort_computed_score_gene_usage.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "07_response_cohort_computed_feature_matrix_preview.csv"), "\n", sep = "")
cat("9) ", file.path(OUT_DIR, "08_existing_ML_response_file_inventory.csv"), "\n\n", sep = "")