############################################################
# 36b_CMap_CLUE_GCT_fast_topk_decision_gate.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Fast, memory-controlled parser for CLUE/CMap ncs.gct results.
#
# Why:
#   Script 36 parsed 4.66M rows but stalled during all-row
#   perturbagen aggregation. This script reads each GCT one at a time,
#   keeps only top connectivity rows needed for manuscript-level
#   class synthesis, and avoids full 4.6M-row CSV/aggregation.
#
# Output:
#   manuscript_review/upgrade_audit/CMap_CLUE_GCT_fast_topk_decision_gate/
#   tables/CMap_CLUE_GCT_fast_topk_decision_gate/
#   data_processed/CMap_LINCS/CLUE_GCT_fast_topk/
############################################################

options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

EXTRACT_ROOT <- file.path(
  ROOT,
  "data_processed",
  "CMap_LINCS",
  "CLUE_individual_query_parsed",
  "extracted_archives"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_CLUE_GCT_fast_topk_decision_gate"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "CMap_CLUE_GCT_fast_topk_decision_gate"
)

PROCESSED_DIR <- file.path(
  ROOT,
  "data_processed",
  "CMap_LINCS",
  "CLUE_GCT_fast_topk"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)

if (!requireNamespace("data.table", quietly = TRUE)) {
  stop(
    "\n[FATAL] Package 'data.table' is required for this fast parser.\n",
    "Install it once with:\n",
    "install.packages('data.table')\n",
    call. = FALSE
  )
}

dtpkg <- asNamespace("data.table")
suppressPackageStartupMessages(library(data.table))

N_TOP_ABS <- 20000
N_TOP_POS <- 15000
N_TOP_NEG <- 15000
N_TOP_RELEVANT <- 25000
N_TOP_EXPORT_PER_QUERY <- 200

QUERY_MAP <- data.frame(
  query_name = c(
    "CMapGSE279135TKI150",
    "CMapGSE279135Dx150",
    "CMapGSE33075IM150",
    "CMapGSE279135TKI50"
  ),
  signature_id = c(
    "GSE279135_12M_TKI_vs_Dx",
    "GSE279135_Dx_vs_CTRL",
    "GSE33075_1M_IM_vs_Dx",
    "GSE279135_12M_TKI_vs_Dx"
  ),
  signature_role = c(
    "treatment_mimic_primary",
    "disease_reverse_primary",
    "short_term_treatment_mimic_supportive",
    "treatment_mimic_backup_top50"
  ),
  query_size = c(150, 150, 150, 50),
  desired_direction = c(
    "positive",
    "negative",
    "positive",
    "positive"
  ),
  desired_interpretation = c(
    "positive connectivity may mimic long-term TKI-associated remodeling",
    "negative connectivity may reverse diagnosis-associated disease signature",
    "positive connectivity may mimic short-term imatinib-associated remodeling",
    "backup top50 positive connectivity may mimic long-term TKI remodeling"
  ),
  priority = c(1, 2, 3, 4),
  stringsAsFactors = FALSE
)

now_chr <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
make_line <- function(char = "-", n = 78) paste(rep(char, n), collapse = "")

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

safe_file_size <- function(path) {
  if (!file.exists(path)) return(NA_real_)
  as.numeric(file.info(path)$size)
}

safe_list_files <- function(path, pattern = NULL, recursive = TRUE, full.names = TRUE) {
  if (!dir.exists(path)) return(character(0))
  list.files(path, pattern = pattern, recursive = recursive, full.names = full.names)
}

clean_col <- function(x) {
  y <- tolower(as.character(x))
  y <- gsub("[^a-z0-9]+", "_", y)
  y <- gsub("_+", "_", y)
  y <- gsub("^_|_$", "", y)
  y
}

find_first_col <- function(cols_clean, patterns) {
  for (pat in patterns) {
    idx <- grep(pat, cols_clean, ignore.case = TRUE)
    if (length(idx) > 0) return(idx[1])
  }
  NA_integer_
}

collapse_limited <- function(x, n = 8, max_chars = 250) {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & x != "" & x != "NA"]
  if (length(x) == 0) return(NA_character_)
  y <- paste(head(sort(x), n), collapse = "; ")
  if (nchar(y) > max_chars) y <- paste0(substr(y, 1, max_chars), "...")
  y
}

infer_broad_class <- function(perturbagen, moa) {
  txt <- tolower(paste(perturbagen, moa, collapse = " "))
  out <- rep("other_or_unclassified", length(txt))
  
  out[grepl("abl|bcr|src|dasatinib|imatinib|nilotinib|bosutinib|ponatinib", txt)] <- "ABL/SRC_TKI_related"
  out[grepl("mek|mapk|raf|erk|trametinib|selumetinib|cobimetinib|binimetinib", txt)] <- "MAPK_MEK_RAF"
  out[grepl("pi3k|akt|mtor|rapamycin|everolimus|temsirolimus", txt)] <- "PI3K_AKT_mTOR"
  out[grepl("proteasome|bortezomib|carfilzomib|ixazomib", txt)] <- "proteasome_proteostasis"
  out[grepl("hdac|histone deacetylase|vorinostat|panobinostat|entinostat", txt)] <- "HDAC_epigenetic"
  out[grepl("hsp90|geldanamycin|tanespimycin", txt)] <- "HSP90_chaperone"
  out[grepl("jak|stat|ruxolitinib|tofacitinib|baricitinib", txt)] <- "JAK_STAT"
  out[grepl("cdk|palbociclib|ribociclib|abemaciclib|dinaciclib", txt)] <- "cell_cycle_CDK"
  out[grepl("topoisomerase|etoposide|doxorubicin|camptothecin", txt)] <- "DNA_damage_topoisomerase"
  out[grepl("oxid|ros|redox|glutathione|nrf2|keap1|ferropt|iron|erastin|rsl3", txt)] <- "redox_ferroptosis_related"
  out[grepl("mitochond|oxidative phosphorylation|oxphos|complex i|complex iii", txt)] <- "mitochondrial_OXPHOS"
  out[grepl("glucocorticoid|dexamethasone|prednisolone", txt)] <- "glucocorticoid"
  out[grepl("microtubule|tubulin|taxol|paclitaxel|vincristine|nocodazole", txt)] <- "microtubule"
  out[grepl("egfr|erbb|lapatinib|gefitinib|erlotinib|afatinib", txt)] <- "EGFR_ERBB"
  out
}

LOG_FILE <- file.path(OUT_DIR, "99_CMap_fast_topk_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

inspect_gct_header <- function(path, n_preview = 8) {
  lines <- tryCatch(
    readLines(path, n = n_preview, warn = FALSE),
    error = function(e) character(0)
  )
  
  if (length(lines) < 3) {
    return(list(ok = FALSE, message = "too_few_lines"))
  }
  
  dims <- strsplit(lines[2], "\t| ", perl = TRUE)[[1]]
  dims <- dims[dims != ""]
  dims_num <- suppressWarnings(as.integer(dims))
  
  header_fields <- strsplit(lines[3], "\t", fixed = TRUE)[[1]]
  
  list(
    ok = TRUE,
    version = lines[1],
    dim_line = lines[2],
    n_rows_declared = ifelse(length(dims_num) >= 1, dims_num[1], NA_integer_),
    n_cols_declared = ifelse(length(dims_num) >= 2, dims_num[2], NA_integer_),
    n_row_meta = ifelse(length(dims_num) >= 3, dims_num[3], NA_integer_),
    n_col_meta = ifelse(length(dims_num) >= 4, dims_num[4], 0L),
    header_fields = header_fields,
    header_preview = paste(head(header_fields, 30), collapse = ";"),
    message = "ok"
  )
}

parse_one_gct_topk <- function(gct_path, qinfo) {
  qn <- qinfo$query_name
  info <- inspect_gct_header(gct_path)
  
  if (!isTRUE(info$ok)) {
    return(list(
      ok = FALSE,
      audit = data.frame(
        query_name = qn,
        parse_ok = FALSE,
        parse_message = info$message,
        stringsAsFactors = FALSE
      ),
      reduced = data.table::data.table(),
      pert = data.table::data.table(),
      query_summary = data.frame()
    ))
  }
  
  n_row_meta <- as.integer(info$n_row_meta)
  n_col_meta <- as.integer(info$n_col_meta)
  
  if (is.na(n_row_meta)) n_row_meta <- 17L
  if (is.na(n_col_meta)) n_col_meta <- 0L
  
  header_fields <- make.unique(info$header_fields)
  skip_lines <- 3L + n_col_meta
  
  log_msg("[GCT] Fast reading ", qn, " | ", rel_path_safe(gct_path))
  log_msg(
    "[GCT] rows=", info$n_rows_declared,
    " cols=", info$n_cols_declared,
    " row_meta=", n_row_meta,
    " col_meta=", n_col_meta,
    " skip=", skip_lines
  )
  
  dt <- data.table::fread(
    file = gct_path,
    sep = "\t",
    header = FALSE,
    skip = skip_lines,
    quote = "",
    data.table = TRUE,
    showProgress = TRUE,
    nThread = max(1L, parallel::detectCores(logical = TRUE) - 1L)
  )
  
  if (ncol(dt) != length(header_fields)) {
    if (ncol(dt) < length(header_fields)) {
      header_fields <- header_fields[seq_len(ncol(dt))]
    } else {
      header_fields <- c(header_fields, paste0("extra_", seq_len(ncol(dt) - length(header_fields))))
    }
  }
  
  data.table::setnames(dt, header_fields)
  
  cols_orig <- colnames(dt)
  cols_clean <- clean_col(cols_orig)
  
  id_col <- 1L
  score_start <- 1L + n_row_meta + 1L
  if (score_start > ncol(dt)) score_start <- ncol(dt)
  
  score_cols <- score_start:ncol(dt)
  
  if (length(score_cols) < 1) {
    stop("No score columns detected in GCT: ", gct_path)
  }
  
  score_col <- score_cols[1]
  
  pert_idx <- find_first_col(cols_clean, c(
    "^pert_iname$", "pert_iname", "pert_name", "cmap_name",
    "compound", "drug", "^name$", "pert"
  ))
  
  moa_idx <- find_first_col(cols_clean, c(
    "^moa$", "pert_moa", "mechanism", "target", "moa"
  ))
  
  pert_type_idx <- find_first_col(cols_clean, c("pert_type", "type"))
  cell_idx <- find_first_col(cols_clean, c("^cell_id$", "cell_id", "cell_line", "cell"))
  
  if (is.na(pert_idx)) pert_idx <- id_col
  
  score_vec <- suppressWarnings(as.numeric(dt[[score_col]]))
  
  work <- data.table::data.table(
    query_name = qn,
    signature_id = qinfo$signature_id,
    signature_role = qinfo$signature_role,
    query_size = qinfo$query_size,
    desired_direction = qinfo$desired_direction,
    row_id = as.character(dt[[id_col]]),
    perturbagen = as.character(dt[[pert_idx]]),
    moa_or_target = if (!is.na(moa_idx)) as.character(dt[[moa_idx]]) else NA_character_,
    perturbagen_type = if (!is.na(pert_type_idx)) as.character(dt[[pert_type_idx]]) else NA_character_,
    cell_context = if (!is.na(cell_idx)) as.character(dt[[cell_idx]]) else NA_character_,
    connectivity_score = score_vec
  )
  
  rm(dt)
  invisible(gc())
  
  work <- work[
    is.finite(connectivity_score) &
      !is.na(perturbagen) &
      perturbagen != ""
  ]
  
  if (nrow(work) == 0) {
    return(list(
      ok = FALSE,
      audit = data.frame(
        query_name = qn,
        parse_ok = FALSE,
        parse_message = "no_finite_scores_after_cleaning",
        stringsAsFactors = FALSE
      ),
      reduced = data.table::data.table(),
      pert = data.table::data.table(),
      query_summary = data.frame()
    ))
  }
  
  work[, abs_connectivity_score := abs(connectivity_score)]
  work[, connectivity_direction := fifelse(
    connectivity_score > 0, "positive",
    fifelse(connectivity_score < 0, "negative", "zero")
  )]
  
  work[, directionally_relevant := (
    (desired_direction == "positive" & connectivity_score > 0) |
      (desired_direction == "negative" & connectivity_score < 0)
  )]
  
  work[, interpretation := fifelse(
    signature_role == "disease_reverse_primary" & connectivity_score < 0,
    "candidate_disease_reverser",
    fifelse(
      grepl("treatment_mimic", signature_role) & connectivity_score > 0,
      "candidate_treatment_mimic",
      "opposite_or_unclear"
    )
  )]
  
  qsum <- work[, .(
    n_connectivity_rows = .N,
    n_unique_perturbagens = data.table::uniqueN(perturbagen),
    n_positive_rows = sum(connectivity_score > 0, na.rm = TRUE),
    n_negative_rows = sum(connectivity_score < 0, na.rm = TRUE),
    n_directionally_relevant_rows = sum(directionally_relevant, na.rm = TRUE),
    min_score = min(connectivity_score, na.rm = TRUE),
    q01_score = as.numeric(stats::quantile(connectivity_score, 0.01, na.rm = TRUE)),
    median_score = median(connectivity_score, na.rm = TRUE),
    q99_score = as.numeric(stats::quantile(connectivity_score, 0.99, na.rm = TRUE)),
    max_score = max(connectivity_score, na.rm = TRUE),
    max_abs_score = max(abs_connectivity_score, na.rm = TRUE)
  ), by = .(query_name, signature_id, signature_role, query_size, desired_direction)]
  
  top_abs <- work[order(-abs_connectivity_score)][seq_len(min(.N, N_TOP_ABS))]
  top_pos <- work[connectivity_score > 0][order(-connectivity_score)][seq_len(min(.N, N_TOP_POS))]
  top_neg <- work[connectivity_score < 0][order(connectivity_score)][seq_len(min(.N, N_TOP_NEG))]
  top_rel <- work[directionally_relevant == TRUE][order(-abs_connectivity_score)][seq_len(min(.N, N_TOP_RELEVANT))]
  
  reduced <- unique(
    data.table::rbindlist(
      list(top_abs, top_pos, top_neg, top_rel),
      use.names = TRUE,
      fill = TRUE
    ),
    by = c("query_name", "row_id", "perturbagen", "cell_context", "connectivity_score")
  )
  
  reduced[, broad_keyword_class_preliminary := infer_broad_class(perturbagen, moa_or_target)]
  
  pert <- reduced[, {
    idx <- which.max(abs_connectivity_score)
    .(
      signature_id = signature_id[1],
      signature_role = signature_role[1],
      query_size = query_size[1],
      desired_direction = desired_direction[1],
      broad_keyword_class_preliminary = collapse_limited(broad_keyword_class_preliminary, n = 5),
      moa_or_target_collapsed = collapse_limited(moa_or_target, n = 10),
      perturbagen_type_collapsed = collapse_limited(perturbagen_type, n = 5),
      n_top_subset_rows = .N,
      n_cell_contexts_top_subset = data.table::uniqueN(na.omit(cell_context)),
      median_connectivity_score_top_subset = median(connectivity_score, na.rm = TRUE),
      mean_connectivity_score_top_subset = mean(connectivity_score, na.rm = TRUE),
      max_connectivity_score_top_subset = max(connectivity_score, na.rm = TRUE),
      min_connectivity_score_top_subset = min(connectivity_score, na.rm = TRUE),
      strongest_abs_connectivity_score = connectivity_score[idx],
      strongest_abs_score = abs_connectivity_score[idx],
      strongest_cell_context = cell_context[idx],
      direction_of_strongest = connectivity_direction[idx],
      directionally_relevant_strongest = directionally_relevant[idx],
      interpretation_strongest = interpretation[idx]
    )
  }, by = .(query_name, perturbagen)]
  
  pert <- pert[order(query_name, -strongest_abs_score)]
  
  audit <- data.frame(
    query_name = qn,
    signature_id = qinfo$signature_id,
    signature_role = qinfo$signature_role,
    query_size = qinfo$query_size,
    parse_ok = TRUE,
    parse_message = "fast_topk_parse_ok",
    declared_rows = info$n_rows_declared,
    declared_cols = info$n_cols_declared,
    row_meta = n_row_meta,
    col_meta = n_col_meta,
    score_col_used = cols_orig[score_col],
    perturbagen_col_used = cols_orig[pert_idx],
    moa_col_used = ifelse(!is.na(moa_idx), cols_orig[moa_idx], NA_character_),
    cell_col_used = ifelse(!is.na(cell_idx), cols_orig[cell_idx], NA_character_),
    full_rows_after_cleaning = nrow(work),
    reduced_top_rows = nrow(reduced),
    perturbagen_summary_rows = nrow(pert),
    stringsAsFactors = FALSE
  )
  
  rm(work)
  invisible(gc())
  
  list(
    ok = TRUE,
    audit = audit,
    reduced = reduced,
    pert = pert,
    query_summary = as.data.frame(qsum)
  )
}

log_msg(make_line("="))
log_msg("CMap/CLUE FAST TOP-K GCT PARSER + DECISION GATE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("EXTRACT_ROOT: ", EXTRACT_ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg("Top settings: abs=", N_TOP_ABS, ", pos=", N_TOP_POS, ", neg=", N_TOP_NEG, ", relevant=", N_TOP_RELEVANT)
log_msg(make_line("-"))

############################################################
# STEP 1: Locate GCT files
############################################################

log_msg("[STEP 1] Locating ncs.gct files...")

gct_files <- safe_list_files(EXTRACT_ROOT, pattern = "ncs\\.gct$", recursive = TRUE, full.names = TRUE)

if (length(gct_files) == 0) {
  stop(
    "\n[FATAL] No ncs.gct files found. Run script 35 extraction first.\n",
    call. = FALSE
  )
}

gct_inventory <- data.frame(
  file_path = gct_files,
  rel_path = vapply(gct_files, rel_path_safe, character(1)),
  basename = basename(gct_files),
  size_bytes = vapply(gct_files, safe_file_size, numeric(1)),
  query_name = NA_character_,
  stringsAsFactors = FALSE
)

for (qn in QUERY_MAP$query_name) {
  gct_inventory$query_name[
    grepl(paste0("/", qn, "/"), normalize_path_safe(gct_inventory$file_path), fixed = TRUE)
  ] <- qn
}

gct_inventory <- merge(
  gct_inventory,
  QUERY_MAP,
  by = "query_name",
  all.x = TRUE,
  sort = FALSE
)

gct_inventory <- gct_inventory[order(gct_inventory$priority), , drop = FALSE]

write_csv_safe(gct_inventory, "01_fast_ncs_gct_file_inventory.csv")
write_csv_safe(gct_inventory, "fast_ncs_gct_file_inventory.csv", out_dir = TABLE_DIR)

log_msg("[INFO] ncs.gct files detected: ", nrow(gct_inventory))

############################################################
# STEP 2: Parse each GCT with top-k reduction
############################################################

log_msg("[STEP 2] Fast parsing each GCT one at a time...")

audit_list <- list()
query_summary_list <- list()
reduced_list <- list()
pert_list <- list()

for (i in seq_len(nrow(gct_inventory))) {
  qinfo <- gct_inventory[i, , drop = FALSE]
  res <- parse_one_gct_topk(gct_inventory$file_path[i], qinfo)
  
  audit_list[[i]] <- res$audit
  query_summary_list[[i]] <- res$query_summary
  reduced_list[[i]] <- res$reduced
  pert_list[[i]] <- res$pert
  
  log_msg(
    "[OK] ", qinfo$query_name,
    " | reduced rows: ", nrow(res$reduced),
    " | perturbagens: ", nrow(res$pert)
  )
}

parse_audit <- do.call(rbind, audit_list)
query_summary <- do.call(rbind, query_summary_list)
reduced_all <- data.table::rbindlist(reduced_list, use.names = TRUE, fill = TRUE)
pert_all <- data.table::rbindlist(pert_list, use.names = TRUE, fill = TRUE)

write_csv_safe(parse_audit, "02_fast_GCT_parse_audit.csv")
write_csv_safe(query_summary, "03_fast_query_level_connectivity_summary.csv")
write_csv_safe(as.data.frame(reduced_all), "04_fast_reduced_top_connectivity_rows.csv")
write_csv_safe(as.data.frame(pert_all), "05_fast_perturbagen_level_summary_top_subset.csv")

write_csv_safe(parse_audit, "fast_GCT_parse_audit.csv", out_dir = TABLE_DIR)
write_csv_safe(query_summary, "fast_query_level_connectivity_summary.csv", out_dir = TABLE_DIR)
write_csv_safe(as.data.frame(pert_all), "fast_perturbagen_level_summary_top_subset.csv", out_dir = TABLE_DIR)

saveRDS(reduced_all, file.path(PROCESSED_DIR, "fast_reduced_top_connectivity_rows.rds"))
saveRDS(pert_all, file.path(PROCESSED_DIR, "fast_perturbagen_level_summary_top_subset.rds"))

log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "fast_reduced_top_connectivity_rows.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "fast_perturbagen_level_summary_top_subset.rds")))

############################################################
# STEP 3: Directionally relevant top hits
############################################################

log_msg("[STEP 3] Building top directionally relevant perturbagen tables...")

relevant_pert <- pert_all[directionally_relevant_strongest == TRUE]
relevant_pert <- relevant_pert[order(query_name, -strongest_abs_score)]

top_relevant_by_query <- relevant_pert[
  ,
  head(.SD, N_TOP_EXPORT_PER_QUERY),
  by = query_name
]

write_csv_safe(as.data.frame(relevant_pert), "06_directionally_relevant_perturbagen_summary_top_subset.csv")
write_csv_safe(as.data.frame(top_relevant_by_query), "07_top200_directionally_relevant_perturbagens_by_query.csv")

write_csv_safe(as.data.frame(relevant_pert), "directionally_relevant_perturbagen_summary_top_subset.csv", out_dir = TABLE_DIR)
write_csv_safe(as.data.frame(top_relevant_by_query), "top200_directionally_relevant_perturbagens_by_query.csv", out_dir = TABLE_DIR)

############################################################
# STEP 4: Preliminary keyword-class summary
############################################################

log_msg("[STEP 4] Building preliminary keyword-class summary...")

class_summary <- relevant_pert[
  ,
  .(
    n_perturbagens = data.table::uniqueN(perturbagen),
    best_abs_score = max(strongest_abs_score, na.rm = TRUE),
    median_abs_score = median(strongest_abs_score, na.rm = TRUE),
    top_perturbagens = collapse_limited(perturbagen[order(-strongest_abs_score)], n = 12, max_chars = 400),
    top_moa_or_target = collapse_limited(moa_or_target_collapsed, n = 10, max_chars = 400)
  ),
  by = .(query_name, signature_id, signature_role, broad_keyword_class_preliminary)
]

class_summary <- class_summary[order(query_name, -best_abs_score)]

write_csv_safe(as.data.frame(class_summary), "08_preliminary_keyword_class_summary.csv")
write_csv_safe(as.data.frame(class_summary), "preliminary_keyword_class_summary.csv", out_dir = TABLE_DIR)

############################################################
# STEP 5: Decision gate
############################################################

log_msg("[STEP 5] Writing decision gate...")

top150_queries <- c("CMapGSE279135TKI150", "CMapGSE279135Dx150", "CMapGSE33075IM150")

n_top150_gct_detected <- sum(gct_inventory$query_name %in% top150_queries)
n_top150_parsed_ok <- sum(parse_audit$query_name %in% top150_queries & parse_audit$parse_ok)
n_top150_with_relevant_hits <- length(intersect(top150_queries, unique(relevant_pert$query_name)))
n_relevant_perturbagens <- nrow(relevant_pert)
n_classes <- length(unique(class_summary$broad_keyword_class_preliminary))

if (n_top150_gct_detected < 3) {
  recommendation <- "STOP_MISSING_TOP150_GCT_FILES"
} else if (n_top150_parsed_ok < 3) {
  recommendation <- "STOP_NOT_ALL_TOP150_GCT_FILES_PARSED"
} else if (n_top150_with_relevant_hits < 2) {
  recommendation <- "STOP_TOO_FEW_DIRECTIONALLY_RELEVANT_QUERY_OUTPUTS"
} else if (n_relevant_perturbagens < 100) {
  recommendation <- "STOP_TOO_FEW_DIRECTIONALLY_RELEVANT_PERTURBAGENS"
} else {
  recommendation <- "GO_FOR_CMAP_CLASS_LEVEL_SYNTHESIS"
}

decision_summary <- data.frame(
  item = c(
    "top150_gct_files_detected",
    "top150_gct_files_parsed_ok",
    "all_gct_files_parsed_ok",
    "query_level_summary_rows",
    "reduced_top_connectivity_rows",
    "perturbagen_summary_rows_top_subset",
    "directionally_relevant_perturbagen_rows",
    "top150_queries_with_directionally_relevant_hits",
    "preliminary_keyword_classes_detected",
    "recommendation"
  ),
  value = c(
    n_top150_gct_detected,
    n_top150_parsed_ok,
    sum(parse_audit$parse_ok),
    nrow(query_summary),
    nrow(reduced_all),
    nrow(pert_all),
    n_relevant_perturbagens,
    n_top150_with_relevant_hits,
    n_classes,
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision_summary, "09_fast_CMap_GCT_parser_decision_summary.csv")
write_csv_safe(decision_summary, "fast_CMap_GCT_parser_decision_summary.csv", out_dir = TABLE_DIR)

decision_text <- c(
  "CMap/CLUE FAST TOP-K GCT PARSER DECISION",
  make_line("="),
  paste0("Generated: ", now_chr()),
  "",
  paste0("Recommendation: ", recommendation),
  "",
  "What this means:",
  if (recommendation == "GO_FOR_CMAP_CLASS_LEVEL_SYNTHESIS") {
    c(
      "The CLUE ncs.gct files were successfully parsed using a memory-controlled top-k strategy.",
      "Proceed to class-level synthesis.",
      "Do not make a therapeutic claim yet.",
      "The next gate must test whether directionally relevant perturbagens cluster into coherent MoA/classes across signatures."
    )
  } else {
    c(
      "CMap parsing or top-hit recovery did not pass the gate.",
      "Do not include CMap in the manuscript yet.",
      "Review the parse audit and query-level summaries before deciding whether to salvage this layer."
    )
  },
  "",
  "Allowed language if later class synthesis passes:",
  "- perturbational connectivity support",
  "- candidate perturbation classes",
  "- therapy-remodeling mimicry/reversal signatures",
  "- hypothesis-generating perturbational layer",
  "",
  "Forbidden language:",
  "- validated drug",
  "- therapeutic validation",
  "- clinical repurposing",
  "- causal proof",
  make_line("=")
)

decision_file <- file.path(OUT_DIR, "10_next_step_fast_CMap_GCT_parser_decision.txt")
writeLines(decision_text, decision_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path_safe(decision_file))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)
log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

log_msg(make_line("-"))
log_msg("CMap/CLUE FAST TOP-K GCT PARSER COMPLETE")
log_msg("Top150 GCT files detected: ", n_top150_gct_detected, "/3")
log_msg("Top150 parsed OK: ", n_top150_parsed_ok, "/3")
log_msg("Reduced top rows: ", nrow(reduced_all))
log_msg("Perturbagen top-subset rows: ", nrow(pert_all))
log_msg("Directionally relevant perturbagen rows: ", nrow(relevant_pert))
log_msg("Preliminary keyword classes: ", n_classes)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) ", file.path(OUT_DIR, "09_fast_CMap_GCT_parser_decision_summary.csv"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "10_next_step_fast_CMap_GCT_parser_decision.txt"), "\n", sep = "")
cat("4) If recommendation IS GO_FOR_CMAP_CLASS_LEVEL_SYNTHESIS, also send:\n")
cat("   ", file.path(OUT_DIR, "03_fast_query_level_connectivity_summary.csv"), "\n", sep = "")
cat("   ", file.path(OUT_DIR, "07_top200_directionally_relevant_perturbagens_by_query.csv"), "\n", sep = "")
cat("   ", file.path(OUT_DIR, "08_preliminary_keyword_class_summary.csv"), "\n", sep = "")
cat("5) If recommendation is NOT GO_FOR_CMAP_CLASS_LEVEL_SYNTHESIS, also send:\n")
cat("   ", file.path(OUT_DIR, "02_fast_GCT_parse_audit.csv"), "\n", sep = "")
