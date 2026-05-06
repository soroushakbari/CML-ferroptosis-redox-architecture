############################################################
# 08_GSE236233_clean_scores_cellstate.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Clean post-processing for GSE236233 after successful
#   pseudo-bulk processing pilot.
#
# Fixes / adds:
#   1) Recomputes clean core ferroptosis/redox scores.
#   2) Fixes scRNA pseudo-bulk CFVI-like weighted PC1 score.
#   3) Restricts scoring to the intended 6 core modules + CFVI.
#   4) Runs paired patient-level 38n vs 34p comparisons.
#   5) Re-reads metadata files and cleanly summarizes:
#        - transferred_labels
#        - primitive BApopos/BAneg flag columns
#   6) Runs paired cell-state proportion comparisons.
#   7) Writes a decision report for manuscript figure planning.
#
# Statistical unit:
#   sample / patient / fraction pseudo-bulk
#
# Forbidden:
#   - no per-cell p-values
#   - no response claim
#   - no clinical prediction claim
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

DATA_IN_DIR <- file.path(
  ROOT,
  "data_processed",
  "single_cell",
  "GSE236233_pilot"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_clean_scores_cellstate"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "single_cell",
  "GSE236233_clean"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "single_cell",
  "GSE236233_clean"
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

PSEUDOBULK_LOGCPM_RDS <- file.path(DATA_IN_DIR, "GSE236233_pseudobulk_logCPM.rds")
PSEUDOBULK_COUNTS_RDS <- file.path(DATA_IN_DIR, "GSE236233_pseudobulk_counts.rds")
SAMPLE_INFO_RDS <- file.path(DATA_IN_DIR, "GSE236233_sample_info.rds")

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

extract_sample_tag <- function(x) {
  b <- basename(x)
  b <- sub("_counts\\.mtx$", "", b, ignore.case = TRUE)
  b <- sub("_genes\\.txt$", "", b, ignore.case = TRUE)
  b <- sub("_cells\\.txt$", "", b, ignore.case = TRUE)
  b <- sub("_metadata\\.txt$", "", b, ignore.case = TRUE)
  b
}

extract_gsm_from_path <- function(x) {
  y <- normalize_path_safe(x)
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
  if (grepl("34p", y)) return("Lin_CD34pos")
  if (grepl("38n", y)) return("Lin_CD34pos_CD38neg")
  NA_character_
}

fraction_order_value <- function(x) {
  ifelse(x == "Lin_CD34pos", 1,
         ifelse(x == "Lin_CD34pos_CD38neg", 2, 99))
}

read_metadata_file <- function(path) {
  tryCatch(
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) data.frame()
  )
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

scale_rows_clean <- function(mat) {
  mat <- as.matrix(mat)
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- apply(mat, 1, stats::sd, na.rm = TRUE)
  keep <- !is.na(sdv) & sdv > 0
  
  z <- matrix(NA_real_, nrow = nrow(mat), ncol = ncol(mat),
              dimnames = dimnames(mat))
  
  z[keep, ] <- sweep(mat[keep, , drop = FALSE], 1, mu[keep], "-")
  z[keep, ] <- sweep(z[keep, , drop = FALSE], 1, sdv[keep], "/")
  
  attr(z, "variable_gene_keep") <- keep
  z
}

safe_wilcox_paired <- function(x, y) {
  tryCatch(
    stats::wilcox.test(x, y, paired = TRUE, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

safe_t_paired <- function(x, y) {
  tryCatch(
    stats::t.test(x, y, paired = TRUE)$p.value,
    error = function(e) NA_real_
  )
}

cohen_dz <- function(delta) {
  delta <- delta[!is.na(delta)]
  if (length(delta) < 2) return(NA_real_)
  sdv <- stats::sd(delta)
  if (is.na(sdv) || sdv == 0) return(NA_real_)
  mean(delta) / sdv
}

paired_compare <- function(df, value_col, id_col = "patient_id", group_col = "fraction",
                           group_a = "Lin_CD34pos", group_b = "Lin_CD34pos_CD38neg") {
  ids <- sort(unique(df[[id_col]]))
  ids <- ids[!is.na(ids) & ids != ""]
  
  rows <- list()
  
  for (id in ids) {
    sub <- df[df[[id_col]] == id, , drop = FALSE]
    a <- sub[sub[[group_col]] == group_a, value_col]
    b <- sub[sub[[group_col]] == group_b, value_col]
    
    if (length(a) >= 1 && length(b) >= 1) {
      rows[[length(rows) + 1]] <- data.frame(
        patient_id = id,
        value_A = as.numeric(a[1]),
        value_B = as.numeric(b[1]),
        delta_B_minus_A = as.numeric(b[1]) - as.numeric(a[1]),
        stringsAsFactors = FALSE
      )
    }
  }
  
  wide <- rbind_fill(rows)
  
  if (nrow(wide) == 0) {
    return(list(
      wide = data.frame(),
      summary = data.frame(
        n_paired = 0,
        patients = "",
        mean_A = NA_real_,
        mean_B = NA_real_,
        mean_delta_B_minus_A = NA_real_,
        median_delta_B_minus_A = NA_real_,
        wilcoxon_p = NA_real_,
        paired_t_p = NA_real_,
        cohen_dz = NA_real_,
        direction = NA_character_,
        stringsAsFactors = FALSE
      )
    ))
  }
  
  delta <- wide$delta_B_minus_A
  
  summary <- data.frame(
    n_paired = nrow(wide),
    patients = collapse_vec(wide$patient_id, n = 80),
    mean_A = mean(wide$value_A, na.rm = TRUE),
    mean_B = mean(wide$value_B, na.rm = TRUE),
    mean_delta_B_minus_A = mean(delta, na.rm = TRUE),
    median_delta_B_minus_A = stats::median(delta, na.rm = TRUE),
    wilcoxon_p = ifelse(nrow(wide) >= 2, safe_wilcox_paired(wide$value_B, wide$value_A), NA_real_),
    paired_t_p = ifelse(nrow(wide) >= 2, safe_t_paired(wide$value_B, wide$value_A), NA_real_),
    cohen_dz = cohen_dz(delta),
    direction = ifelse(
      stats::median(delta, na.rm = TRUE) > 0,
      "higher_in_CD34pos_CD38neg",
      ifelse(stats::median(delta, na.rm = TRUE) < 0,
             "lower_in_CD34pos_CD38neg",
             "no_median_difference")
    ),
    stringsAsFactors = FALSE
  )
  
  list(wide = wide, summary = summary)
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
if (!dir.exists(EXTRACT_DIR)) stop_clear(paste0("Missing extracted directory:\n", EXTRACT_DIR))
if (!file.exists(PSEUDOBULK_LOGCPM_RDS)) stop_clear(paste0("Missing pseudo-bulk logCPM RDS:\n", PSEUDOBULK_LOGCPM_RDS))
if (!file.exists(PSEUDOBULK_COUNTS_RDS)) stop_clear(paste0("Missing pseudo-bulk counts RDS:\n", PSEUDOBULK_COUNTS_RDS))
if (!file.exists(SAMPLE_INFO_RDS)) stop_clear(paste0("Missing sample info RDS:\n", SAMPLE_INFO_RDS))
if (!file.exists(CFVI_MODEL_PATH)) stop_clear(paste0("Missing CFVI model:\n", CFVI_MODEL_PATH))
if (!file.exists(GENE_REQUIREMENTS_CSV)) stop_clear(paste0("Missing gene requirements:\n", GENE_REQUIREMENTS_CSV))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_clean_scores_cellstate_console_log.txt")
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
log_msg("GSE236233 CLEAN SCORES + CELL-STATE ANALYSIS")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Load pseudo-bulk objects
############################################################

log_msg("[STEP 1] Loading pseudo-bulk matrices and sample info...")

pb_logcpm <- readRDS(PSEUDOBULK_LOGCPM_RDS)
pb_counts <- readRDS(PSEUDOBULK_COUNTS_RDS)
sample_info <- readRDS(SAMPLE_INFO_RDS)

sample_info <- as.data.frame(sample_info)
sample_info <- sample_info[match(colnames(pb_logcpm), sample_info$sample_tag), ]

write_csv_safe(sample_info, "01_sample_info_clean.csv")

log_msg("[INFO] pseudo-bulk genes: ", nrow(pb_logcpm))
log_msg("[INFO] pseudo-bulk samples: ", ncol(pb_logcpm))

############################################################
# 5. Load gene requirements and CFVI
############################################################

log_msg("[STEP 2] Loading core modules and CFVI loadings...")

gene_req_all <- utils::read.csv(GENE_REQUIREMENTS_CSV, stringsAsFactors = FALSE, check.names = FALSE)
gene_req_all$module <- as.character(gene_req_all$module)
gene_req_all$gene <- as.character(gene_req_all$gene)

gene_req_core <- unique(gene_req_all[
  gene_req_all$module %in% c("CFVI_v1_75", CORE_MODULES) &
    !is.na(gene_req_all$gene) &
    gene_req_all$gene != "",
  c("module", "gene")
])

cfvi_model <- readRDS(CFVI_MODEL_PATH)
cfvi_genes <- get_field(cfvi_model, c("genes", "input_genes", "cfvi_genes", "gene_symbols"))
cfvi_genes <- unique(as.character(unlist(cfvi_genes)))
cfvi_genes <- cfvi_genes[!is.na(cfvi_genes) & cfvi_genes != ""]

load_raw <- get_field(cfvi_model, c("loadings_pc1", "loadings_PC1", "pc1_loadings", "PC1_loadings", "loadings"))
cfvi_loadings <- make_named_numeric(load_raw, fallback_names = cfvi_genes)
cfvi_loadings <- cfvi_loadings[!is.na(cfvi_loadings)]

if ((is.null(names(cfvi_loadings)) || all(names(cfvi_loadings) == "")) &&
    length(cfvi_loadings) == length(cfvi_genes)) {
  names(cfvi_loadings) <- cfvi_genes
}

core_module_summary <- aggregate(
  gene ~ module,
  data = gene_req_core,
  FUN = function(x) length(unique(x))
)
colnames(core_module_summary) <- c("module", "n_unique_genes_required")

write_csv_safe(core_module_summary, "02_core_module_gene_requirements.csv")

log_msg("[INFO] Core module rows: ", nrow(gene_req_core))
log_msg("[INFO] CFVI model genes: ", length(cfvi_genes))
log_msg("[INFO] CFVI loading vector length: ", length(cfvi_loadings))

############################################################
# 6. Clean z-scores and gene coverage
############################################################

log_msg("[STEP 3] Computing clean row-wise z-score matrix and coverage...")

z_mat <- scale_rows_clean(pb_logcpm)
variable_keep <- attr(z_mat, "variable_gene_keep")

coverage_rows <- list()

for (mod in unique(gene_req_core$module)) {
  req <- unique(gene_req_core$gene[gene_req_core$module == mod])
  req <- req[!is.na(req) & req != ""]
  detected <- intersect(req, rownames(pb_logcpm))
  variable <- intersect(req, rownames(pb_logcpm)[variable_keep])
  
  coverage_rows[[length(coverage_rows) + 1]] <- data.frame(
    module = mod,
    n_required = length(req),
    n_detected = length(detected),
    pct_detected = ifelse(length(req) > 0, round(100 * length(detected) / length(req), 2), NA_real_),
    n_variable_used_for_z_scores = length(variable),
    pct_variable_used_for_z_scores = ifelse(length(req) > 0, round(100 * length(variable) / length(req), 2), NA_real_),
    detected_genes_preview = collapse_vec(detected, n = 40),
    variable_genes_preview = collapse_vec(variable, n = 40),
    missing_genes_preview = collapse_vec(setdiff(req, rownames(pb_logcpm)), n = 40),
    stringsAsFactors = FALSE
  )
}

coverage_df <- rbind_fill(coverage_rows)
write_csv_safe(coverage_df, "03_clean_core_gene_coverage.csv")

############################################################
# 7. Clean score calculation
############################################################

log_msg("[STEP 4] Computing clean module and CFVI-like scores...")

score_df <- sample_info

for (mod in unique(gene_req_core$module)) {
  req <- unique(gene_req_core$gene[gene_req_core$module == mod])
  ov <- intersect(req, rownames(z_mat)[variable_keep])
  
  score_col <- paste0("score_", mod)
  
  if (length(ov) >= MIN_MODULE_GENES_FOR_SCORE) {
    score_df[[score_col]] <- colMeans(z_mat[ov, , drop = FALSE], na.rm = TRUE)
  } else {
    score_df[[score_col]] <- NA_real_
  }
}

# Robust weighted CFVI-like PC1 score:
# Use only CFVI loading genes that are present AND variable after z-scoring.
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

cfvi_like_summary <- data.frame(
  score = "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean",
  n_CFVI_loading_genes_used = length(load_genes),
  n_CFVI_model_genes = length(unique(cfvi_genes)),
  pct_CFVI_loading_genes_used = ifelse(
    length(unique(cfvi_genes)) > 0,
    round(100 * length(load_genes) / length(unique(cfvi_genes)), 2),
    NA_real_
  ),
  n_missing_or_nonvariable_CFVI_genes = length(setdiff(cfvi_genes, load_genes)),
  missing_or_nonvariable_CFVI_genes = collapse_vec(setdiff(cfvi_genes, load_genes), n = 60),
  interpretation = "Clean scRNA pseudo-bulk CFVI-like score using bulk CFVI_v1 PC1 loading direction and variable genes only; not directly comparable to bulk CFVI_v1_z.",
  stringsAsFactors = FALSE
)

write_csv_safe(cfvi_like_summary, "04_clean_CFVI_like_weighted_PC1_summary.csv")
write_csv_safe(score_df, "05_clean_pseudobulk_scores_by_sample.csv")

saveRDS(score_df, file.path(DATA_OUT_DIR, "GSE236233_clean_pseudobulk_scores.rds"))
saveRDS(coverage_df, file.path(DATA_OUT_DIR, "GSE236233_clean_gene_coverage.rds"))
log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "GSE236233_clean_pseudobulk_scores.rds")))

############################################################
# 8. Paired comparisons for clean scores
############################################################

log_msg("[STEP 5] Running clean paired patient-level comparisons...")

score_cols <- grep("^score_", colnames(score_df), value = TRUE)

paired_rows <- list()
paired_wide_rows <- list()

for (sc in score_cols) {
  res <- paired_compare(score_df, value_col = sc)
  summ <- res$summary
  summ$score <- sc
  paired_rows[[length(paired_rows) + 1]] <- summ[, c(
    "score",
    "n_paired",
    "patients",
    "mean_A",
    "mean_B",
    "mean_delta_B_minus_A",
    "median_delta_B_minus_A",
    "wilcoxon_p",
    "paired_t_p",
    "cohen_dz",
    "direction"
  )]
  
  if (nrow(res$wide) > 0) {
    tmp <- res$wide
    tmp$score <- sc
    paired_wide_rows[[length(paired_wide_rows) + 1]] <- tmp[, c(
      "score", "patient_id", "value_A", "value_B", "delta_B_minus_A"
    )]
  }
}

paired_score_summary <- rbind_fill(paired_rows)
paired_score_wide <- rbind_fill(paired_wide_rows)

paired_score_summary$wilcoxon_fdr <- stats::p.adjust(paired_score_summary$wilcoxon_p, method = "BH")
paired_score_summary$group_A <- "Lin_CD34pos"
paired_score_summary$group_B <- "Lin_CD34pos_CD38neg"

write_csv_safe(paired_score_summary, "06_clean_paired_score_comparisons.csv")
write_csv_safe(paired_score_wide, "07_clean_paired_score_patient_wide.csv")

############################################################
# 9. Re-read metadata and cell-state composition
############################################################

log_msg("[STEP 6] Re-reading metadata files for clean cell-state composition...")

metadata_files <- safe_list_files(EXTRACT_DIR, recursive = TRUE, full.names = TRUE)
metadata_files <- metadata_files[grepl("_metadata\\.txt$", basename(metadata_files), ignore.case = TRUE)]

meta_overview_rows <- list()
state_rows <- list()
primitive_flag_rows <- list()

for (mf in metadata_files) {
  tag <- extract_sample_tag(mf)
  gsm <- extract_gsm_from_path(mf)
  patient_id <- extract_patient(tag)
  fraction <- extract_fraction(tag)
  
  meta <- read_metadata_file(mf)
  
  meta_overview_rows[[length(meta_overview_rows) + 1]] <- data.frame(
    sample_tag = tag,
    gsm = gsm,
    patient_id = patient_id,
    fraction = fraction,
    n_cells = nrow(meta),
    n_columns = ncol(meta),
    columns = collapse_vec(colnames(meta), n = 100),
    has_transferred_labels = "transferred_labels" %in% colnames(meta),
    primitive_flag_columns = collapse_vec(grep("prim.*bapos|bapos", colnames(meta), ignore.case = TRUE, value = TRUE), n = 20),
    stringsAsFactors = FALSE
  )
  
  if ("transferred_labels" %in% colnames(meta)) {
    tb <- as.data.frame(table(meta$transferred_labels), stringsAsFactors = FALSE)
    colnames(tb) <- c("transferred_label", "n_cells")
    tb$sample_tag <- tag
    tb$gsm <- gsm
    tb$patient_id <- patient_id
    tb$fraction <- fraction
    tb$total_cells_in_sample <- nrow(meta)
    tb$proportion <- tb$n_cells / nrow(meta)
    
    state_rows[[length(state_rows) + 1]] <- tb[, c(
      "sample_tag", "gsm", "patient_id", "fraction",
      "transferred_label", "n_cells", "total_cells_in_sample", "proportion"
    )]
  }
  
  flag_cols <- grep("prim.*bapos|bapos", colnames(meta), ignore.case = TRUE, value = TRUE)
  
  if (length(flag_cols) > 0) {
    for (fc in flag_cols) {
      vals <- as.character(meta[[fc]])
      vals[is.na(vals) | vals == ""] <- "NA_or_blank"
      
      tb2 <- as.data.frame(table(vals), stringsAsFactors = FALSE)
      colnames(tb2) <- c("primitive_flag_value", "n_cells")
      tb2$sample_tag <- tag
      tb2$gsm <- gsm
      tb2$patient_id <- patient_id
      tb2$fraction <- fraction
      tb2$primitive_flag_column <- fc
      tb2$total_cells_in_sample <- nrow(meta)
      tb2$proportion <- tb2$n_cells / nrow(meta)
      
      primitive_flag_rows[[length(primitive_flag_rows) + 1]] <- tb2[, c(
        "sample_tag", "gsm", "patient_id", "fraction",
        "primitive_flag_column", "primitive_flag_value",
        "n_cells", "total_cells_in_sample", "proportion"
      )]
    }
  }
}

meta_overview <- rbind_fill(meta_overview_rows)
state_counts <- rbind_fill(state_rows)
primitive_flags <- rbind_fill(primitive_flag_rows)

if (nrow(state_counts) == 0) {
  state_counts <- data.frame(
    sample_tag = character(0),
    gsm = character(0),
    patient_id = character(0),
    fraction = character(0),
    transferred_label = character(0),
    n_cells = integer(0),
    total_cells_in_sample = integer(0),
    proportion = numeric(0),
    stringsAsFactors = FALSE
  )
}

if (nrow(primitive_flags) == 0) {
  primitive_flags <- data.frame(
    sample_tag = character(0),
    gsm = character(0),
    patient_id = character(0),
    fraction = character(0),
    primitive_flag_column = character(0),
    primitive_flag_value = character(0),
    n_cells = integer(0),
    total_cells_in_sample = integer(0),
    proportion = numeric(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(meta_overview, "08_metadata_overview_clean.csv")
write_csv_safe(state_counts, "09_transferred_label_counts_by_sample.csv")
write_csv_safe(primitive_flags, "10_primitive_flag_counts_by_sample.csv")

############################################################
# 10. Paired cell-state proportion comparisons
############################################################

log_msg("[STEP 7] Running paired cell-state proportion comparisons...")

state_pair_rows <- list()

if (nrow(state_counts) > 0) {
  labels <- sort(unique(state_counts$transferred_label))
  
  for (lab in labels) {
    sub <- state_counts[state_counts$transferred_label == lab, , drop = FALSE]
    
    res <- paired_compare(
      df = sub,
      value_col = "proportion"
    )
    
    summ <- res$summary
    summ$transferred_label <- lab
    
    state_pair_rows[[length(state_pair_rows) + 1]] <- summ[, c(
      "transferred_label",
      "n_paired",
      "patients",
      "mean_A",
      "mean_B",
      "mean_delta_B_minus_A",
      "median_delta_B_minus_A",
      "wilcoxon_p",
      "paired_t_p",
      "cohen_dz",
      "direction"
    )]
  }
}

state_pair_summary <- rbind_fill(state_pair_rows)

if (nrow(state_pair_summary) > 0) {
  state_pair_summary$wilcoxon_fdr <- stats::p.adjust(state_pair_summary$wilcoxon_p, method = "BH")
  state_pair_summary$group_A <- "Lin_CD34pos"
  state_pair_summary$group_B <- "Lin_CD34pos_CD38neg"
} else {
  state_pair_summary <- data.frame(
    transferred_label = character(0),
    n_paired = integer(0),
    patients = character(0),
    mean_A = numeric(0),
    mean_B = numeric(0),
    mean_delta_B_minus_A = numeric(0),
    median_delta_B_minus_A = numeric(0),
    wilcoxon_p = numeric(0),
    paired_t_p = numeric(0),
    cohen_dz = numeric(0),
    direction = character(0),
    wilcoxon_fdr = numeric(0),
    group_A = character(0),
    group_B = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(state_pair_summary, "11_paired_transferred_label_proportion_comparisons.csv")

# Primitive BApopos summary:
primitive_bapos_rows <- list()

if (nrow(primitive_flags) > 0) {
  tmp <- primitive_flags
  tmp$is_bapos_value <- grepl("bapos", tmp$primitive_flag_value, ignore.case = TRUE)
  
  # Per sample proportion of Bapos-like values.
  split_keys <- unique(tmp[, c("sample_tag", "gsm", "patient_id", "fraction"), drop = FALSE])
  
  for (i in seq_len(nrow(split_keys))) {
    key <- split_keys[i, , drop = FALSE]
    sub <- tmp[
      tmp$sample_tag == key$sample_tag &
        tmp$gsm == key$gsm &
        tmp$patient_id == key$patient_id &
        tmp$fraction == key$fraction,
      ,
      drop = FALSE
    ]
    
    n_total <- unique(sub$total_cells_in_sample)
    if (length(n_total) == 0 || is.na(n_total[1]) || n_total[1] == 0) {
      prop_bapos <- NA_real_
      n_bapos <- NA_integer_
    } else {
      n_bapos <- sum(sub$n_cells[sub$is_bapos_value], na.rm = TRUE)
      prop_bapos <- n_bapos / n_total[1]
    }
    
    primitive_bapos_rows[[length(primitive_bapos_rows) + 1]] <- data.frame(
      sample_tag = key$sample_tag,
      gsm = key$gsm,
      patient_id = key$patient_id,
      fraction = key$fraction,
      n_bapos_like_cells = n_bapos,
      total_cells = n_total[1],
      proportion_bapos_like = prop_bapos,
      primitive_flag_columns = collapse_vec(sub$primitive_flag_column, n = 10),
      stringsAsFactors = FALSE
    )
  }
}

primitive_bapos_sample <- rbind_fill(primitive_bapos_rows)

if (nrow(primitive_bapos_sample) == 0) {
  primitive_bapos_sample <- data.frame(
    sample_tag = character(0),
    gsm = character(0),
    patient_id = character(0),
    fraction = character(0),
    n_bapos_like_cells = integer(0),
    total_cells = integer(0),
    proportion_bapos_like = numeric(0),
    primitive_flag_columns = character(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(primitive_bapos_sample, "12_primitive_BApos_like_proportion_by_sample.csv")

if (nrow(primitive_bapos_sample) > 0) {
  res_bapos <- paired_compare(primitive_bapos_sample, value_col = "proportion_bapos_like")
  bapos_pair_summary <- res_bapos$summary
  bapos_pair_summary$comparison <- "primitive_BApos_like_proportion"
  bapos_pair_summary <- bapos_pair_summary[, c(
    "comparison",
    "n_paired",
    "patients",
    "mean_A",
    "mean_B",
    "mean_delta_B_minus_A",
    "median_delta_B_minus_A",
    "wilcoxon_p",
    "paired_t_p",
    "cohen_dz",
    "direction"
  )]
} else {
  bapos_pair_summary <- data.frame(
    comparison = "primitive_BApos_like_proportion",
    n_paired = 0,
    patients = "",
    mean_A = NA_real_,
    mean_B = NA_real_,
    mean_delta_B_minus_A = NA_real_,
    median_delta_B_minus_A = NA_real_,
    wilcoxon_p = NA_real_,
    paired_t_p = NA_real_,
    cohen_dz = NA_real_,
    direction = NA_character_,
    stringsAsFactors = FALSE
  )
}

write_csv_safe(bapos_pair_summary, "13_paired_primitive_BApos_like_comparison.csv")

############################################################
# 11. Plots
############################################################

log_msg("[STEP 8] Making clean pilot plots...")

if (MAKE_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  score_plot_cols <- c(
    "score_CFVI_v1_75",
    "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean",
    paste0("score_", CORE_MODULES)
  )
  score_plot_cols <- score_plot_cols[score_plot_cols %in% colnames(score_df)]
  
  plot_score_long <- rbind_fill(lapply(score_plot_cols, function(sc) {
    data.frame(
      sample_tag = score_df$sample_tag,
      patient_id = score_df$patient_id,
      fraction = score_df$fraction,
      score = sc,
      value = as.numeric(score_df[[sc]]),
      stringsAsFactors = FALSE
    )
  }))
  
  plot_score_long <- plot_score_long[!is.na(plot_score_long$value), ]
  plot_score_long$fraction <- factor(
    plot_score_long$fraction,
    levels = c("Lin_CD34pos", "Lin_CD34pos_CD38neg")
  )
  
  if (nrow(plot_score_long) > 0) {
    p_scores <- ggplot2::ggplot(
      plot_score_long,
      ggplot2::aes(x = fraction, y = value, group = patient_id)
    ) +
      ggplot2::geom_line(alpha = 0.5) +
      ggplot2::geom_point(size = 2) +
      ggplot2::facet_wrap(~ score, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "GSE236233 clean pseudo-bulk ferroptosis/redox scores",
        subtitle = "Paired patient-level comparison only; no per-cell statistics and no response claim",
        x = NULL,
        y = "Score"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p_scores, "GSE236233_clean_paired_scores", width = 11, height = 7)
  }
  
  if (nrow(state_counts) > 0) {
    state_means <- aggregate(
      proportion ~ fraction + transferred_label,
      data = state_counts,
      FUN = mean
    )
    
    # Keep labels with meaningful average abundance.
    label_keep <- aggregate(
      proportion ~ transferred_label,
      data = state_means,
      FUN = max
    )
    label_keep <- label_keep$transferred_label[label_keep$proportion >= 0.03]
    state_means <- state_means[state_means$transferred_label %in% label_keep, ]
    
    state_means$fraction <- factor(
      state_means$fraction,
      levels = c("Lin_CD34pos", "Lin_CD34pos_CD38neg")
    )
    
    if (nrow(state_means) > 0) {
      p_state <- ggplot2::ggplot(
        state_means,
        ggplot2::aes(x = fraction, y = transferred_label, fill = proportion)
      ) +
        ggplot2::geom_tile() +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::labs(
          title = "GSE236233 transferred cell-state composition",
          subtitle = "Mean sample-level proportions by fraction",
          x = NULL,
          y = NULL,
          fill = "Mean proportion"
        ) +
        ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
      
      save_dual_plot(p_state, "GSE236233_clean_cell_state_composition", width = 7, height = 5)
    }
  }
} else {
  log_msg("[INFO] ggplot2 unavailable or plotting disabled.")
}

############################################################
# 12. Decision synthesis
############################################################

log_msg("[STEP 9] Writing decision synthesis...")

n_samples <- nrow(score_df)
n_patients <- length(unique(score_df$patient_id))
n_fractions <- length(unique(score_df$fraction))
n_pairs <- max(paired_score_summary$n_paired, na.rm = TRUE)

cfvi_cov <- coverage_df[coverage_df$module == "CFVI_v1_75", , drop = FALSE]
cfvi_cov_pct <- if (nrow(cfvi_cov) > 0) cfvi_cov$pct_detected[1] else NA_real_
cfvi_variable_pct <- if (nrow(cfvi_cov) > 0) cfvi_cov$pct_variable_used_for_z_scores[1] else NA_real_

weighted_cfvi_ok <- "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean" %in% colnames(score_df) &&
  any(!is.na(score_df$score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean))

transferred_labels_ok <- nrow(state_counts) > 0 && length(unique(state_counts$transferred_label)) >= 3
primitive_flags_ok <- nrow(primitive_flags) > 0
response_classes_detected <- 0

go_cell_state <- n_samples == 17 &&
  n_patients >= 8 &&
  n_fractions == 2 &&
  n_pairs >= 8 &&
  !is.na(cfvi_cov_pct) &&
  cfvi_cov_pct >= 90 &&
  weighted_cfvi_ok

if (go_cell_state && response_classes_detected == 0) {
  recommendation <- "GO_FIGURE_DRAFT_CELL_STATE_FRACTION_ARCHITECTURE_NO_RESPONSE"
  reason <- paste(
    "Clean pseudo-bulk scores are usable, weighted CFVI-like score is fixed,",
    "and paired patient/fraction analysis is available.",
    "Response labels are absent; response-stratified single-cell claims remain forbidden."
  )
} else {
  recommendation <- "HOLD_REVIEW_CLEAN_OUTPUTS_BEFORE_FIGURE"
  reason <- paste(
    "Clean scoring completed but one or more Go criteria were not met.",
    "Review score, coverage, and cell-state outputs before figure drafting."
  )
}

summary_df <- data.frame(
  item = c(
    "samples",
    "patients",
    "fractions",
    "paired_patients_34p_vs_38n",
    "CFVI_v1_75_detected_pct",
    "CFVI_v1_75_variable_pct",
    "weighted_CFVI_like_score_fixed_and_nonNA",
    "weighted_CFVI_like_loading_genes_used",
    "transferred_labels_available",
    "n_transferred_labels",
    "primitive_flag_available",
    "response_classes_detected",
    "recommendation"
  ),
  value = c(
    n_samples,
    n_patients,
    n_fractions,
    n_pairs,
    ifelse(is.na(cfvi_cov_pct), "NA", as.character(cfvi_cov_pct)),
    ifelse(is.na(cfvi_variable_pct), "NA", as.character(cfvi_variable_pct)),
    weighted_cfvi_ok,
    cfvi_like_summary$n_CFVI_loading_genes_used[1],
    transferred_labels_ok,
    length(unique(state_counts$transferred_label)),
    primitive_flags_ok,
    response_classes_detected,
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "14_clean_scores_cellstate_summary.csv")

report_lines <- c(
  "GSE236233 CLEAN SCORES + CELL-STATE DECISION REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Clean score status",
  paste0("   - samples: ", n_samples),
  paste0("   - patients: ", n_patients),
  paste0("   - fractions: ", n_fractions),
  paste0("   - paired patients 34p vs 38n: ", n_pairs),
  paste0("   - CFVI_v1_75 detected genes: ", ifelse(is.na(cfvi_cov_pct), "NA", paste0(cfvi_cov_pct, "%"))),
  paste0("   - CFVI_v1_75 variable genes used in z-scores: ", ifelse(is.na(cfvi_variable_pct), "NA", paste0(cfvi_variable_pct, "%"))),
  paste0("   - weighted CFVI-like score fixed/non-NA: ", weighted_cfvi_ok),
  paste0("   - weighted CFVI-like loading genes used: ", cfvi_like_summary$n_CFVI_loading_genes_used[1]),
  "",
  "2) Cell-state metadata",
  paste0("   - transferred_labels available: ", transferred_labels_ok),
  paste0("   - number of transferred labels: ", length(unique(state_counts$transferred_label))),
  paste0("   - primitive flag columns available: ", primitive_flags_ok),
  "",
  "3) Response metadata",
  paste0("   - response classes detected: ", response_classes_detected),
  "   - Response-stratified single-cell analysis is still forbidden.",
  "",
  "4) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "5) Manuscript interpretation allowed",
  "   - Allowed: GSE236233 supports a single-cell-derived pseudo-bulk fraction/cell-state architecture layer.",
  "   - Allowed: paired patient-level comparison of Lin-/CD34+ versus Lin-/CD34+/CD38- candidate fractions.",
  "   - Allowed: transferred cell-state composition as descriptive/supportive context.",
  "   - Forbidden: response-stratified single-cell statistics.",
  "   - Forbidden: per-cell differential p-values.",
  "   - Forbidden: calling 34p/38n definitive LSC validation without conservative wording.",
  "",
  "6) Files to send back",
  "   - Full console output",
  "   - 14_clean_scores_cellstate_summary.csv",
  "   - 15_next_step_clean_scores_cellstate_decision.txt",
  "   - 05_clean_pseudobulk_scores_by_sample.csv",
  "   - 06_clean_paired_score_comparisons.csv",
  "   - 09_transferred_label_counts_by_sample.csv",
  "   - 11_paired_transferred_label_proportion_comparisons.csv",
  "   - 12_primitive_BApos_like_proportion_by_sample.csv",
  "   - 13_paired_primitive_BApos_like_comparison.csv",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "15_next_step_clean_scores_cellstate_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 15_next_step_clean_scores_cellstate_decision.txt")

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
log_msg("CLEAN SCORES + CELL-STATE ANALYSIS COMPLETE")
log_msg("Samples: ", n_samples)
log_msg("Patients: ", n_patients)
log_msg("Fractions: ", n_fractions)
log_msg("Paired patients: ", n_pairs)
log_msg("CFVI detected pct: ", ifelse(is.na(cfvi_cov_pct), "NA", paste0(cfvi_cov_pct, "%")))
log_msg("Weighted CFVI-like fixed/non-NA: ", weighted_cfvi_ok)
log_msg("Transferred labels available: ", transferred_labels_ok)
log_msg("Primitive flags available: ", primitive_flags_ok)
log_msg("Response classes detected: ", response_classes_detected)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files:\n")
cat("1) ", file.path(OUT_DIR, "14_clean_scores_cellstate_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "15_next_step_clean_scores_cellstate_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "05_clean_pseudobulk_scores_by_sample.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "06_clean_paired_score_comparisons.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "09_transferred_label_counts_by_sample.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "11_paired_transferred_label_proportion_comparisons.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "12_primitive_BApos_like_proportion_by_sample.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "13_paired_primitive_BApos_like_comparison.csv"), "\n\n", sep = "")