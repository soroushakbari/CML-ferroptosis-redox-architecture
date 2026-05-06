############################################################
# 09_GSE236233_response_map_overlay.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Lock published patient-level response mapping for GSE236233
#   and run strictly exploratory response overlays on clean
#   pseudo-bulk cell-state/fraction analysis.
#
# Published mapping used:
#   Optimal: CML1-CML4
#   Warning: CML5-CML7
#   Failure: CML8-CML9
#
# Critical guardrail:
#   This is external published mapping, NOT recovered from GEO
#   metadata. Therefore, all response analyses are exploratory.
#
# Forbidden:
#   - no response prediction claim
#   - no validated biomarker claim
#   - no per-cell response p-values
#   - no clinical deployment language
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"
GSE <- "GSE236233"

CLEAN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_clean_scores_cellstate"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_response_overlay"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "single_cell",
  "GSE236233_response_overlay"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "single_cell",
  "GSE236233_response_overlay"
)

SCORES_CSV <- file.path(CLEAN_DIR, "05_clean_pseudobulk_scores_by_sample.csv")
STATE_COUNTS_CSV <- file.path(CLEAN_DIR, "09_transferred_label_counts_by_sample.csv")
BAPOS_SAMPLE_CSV <- file.path(CLEAN_DIR, "12_primitive_BApos_like_proportion_by_sample.csv")

MAKE_PLOTS <- TRUE

CORE_RESPONSE_SCORES <- c(
  "score_CFVI_v1_75",
  "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean",
  "score_FRG_Driver_core",
  "score_FRG_Suppressor_core",
  "score_Iron_Metabolism_core",
  "score_Antioxidant_GPX4_axis",
  "score_Lipid_Peroxidation_core",
  "score_GSH_NADPH_axis"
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
  
  if (length(lst) == 0) {
    return(data.frame())
  }
  
  all_names <- unique(unlist(lapply(lst, names)))
  
  fixed <- lapply(lst, function(d) {
    for (nm in setdiff(all_names, names(d))) {
      d[[nm]] <- NA
    }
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

safe_read_csv <- function(path) {
  if (!file.exists(path)) {
    stop_clear(paste0("Missing required input file:\n", path))
  }
  
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

safe_cor_spearman <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  x <- as.numeric(x[keep])
  y <- as.numeric(y[keep])
  
  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(data.frame(
      n = length(x),
      spearman_rho = NA_real_,
      spearman_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  ct <- suppressWarnings(
    tryCatch(
      stats::cor.test(x, y, method = "spearman", exact = FALSE),
      error = function(e) NULL
    )
  )
  
  if (is.null(ct)) {
    return(data.frame(
      n = length(x),
      spearman_rho = NA_real_,
      spearman_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  data.frame(
    n = length(x),
    spearman_rho = as.numeric(ct$estimate),
    spearman_p = as.numeric(ct$p.value),
    stringsAsFactors = FALSE
  )
}

safe_lm_trend <- function(value, ordinal) {
  keep <- !is.na(value) & !is.na(ordinal)
  value <- as.numeric(value[keep])
  ordinal <- as.numeric(ordinal[keep])
  
  if (length(value) < 3 || length(unique(ordinal)) < 2) {
    return(data.frame(
      lm_beta_per_response_step = NA_real_,
      lm_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  fit <- tryCatch(
    stats::lm(value ~ ordinal),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(data.frame(
      lm_beta_per_response_step = NA_real_,
      lm_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  sm <- summary(fit)$coefficients
  
  if (!"ordinal" %in% rownames(sm)) {
    return(data.frame(
      lm_beta_per_response_step = NA_real_,
      lm_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  data.frame(
    lm_beta_per_response_step = as.numeric(sm["ordinal", "Estimate"]),
    lm_p = as.numeric(sm["ordinal", "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}

safe_kruskal <- function(value, group) {
  group <- as.character(group)
  keep <- !is.na(value) & !is.na(group) & group != ""
  value <- as.numeric(value[keep])
  group <- group[keep]
  
  if (length(value) < 3 || length(unique(group)) < 2) {
    return(NA_real_)
  }
  
  tryCatch(
    stats::kruskal.test(value ~ as.factor(group))$p.value,
    error = function(e) NA_real_
  )
}

safe_wilcox_two_group <- function(value, group, group_a, group_b) {
  group <- as.character(group)
  keep <- !is.na(value) & !is.na(group) & group %in% c(group_a, group_b)
  value <- as.numeric(value[keep])
  group <- group[keep]
  
  if (length(unique(group)) < 2) return(NA_real_)
  
  a <- value[group == group_a]
  b <- value[group == group_b]
  
  if (length(a) < 1 || length(b) < 1) return(NA_real_)
  
  tryCatch(
    stats::wilcox.test(a, b, exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

write_csv_safe <- function(df, filename) {
  out <- file.path(OUT_DIR, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", filename, " | rows: ", nrow(df))
  invisible(out)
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

if (!dir.exists(ROOT)) {
  stop_clear("Project root does not exist.")
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_response_overlay_console_log.txt")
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
log_msg("GSE236233 RESPONSE-MAP LOCK + EXPLORATORY OVERLAY")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Load clean outputs
############################################################

log_msg("[STEP 1] Loading clean GSE236233 outputs...")

scores <- safe_read_csv(SCORES_CSV)
state_counts <- safe_read_csv(STATE_COUNTS_CSV)
bapos_sample <- safe_read_csv(BAPOS_SAMPLE_CSV)

required_score_cols <- c("sample_tag", "patient_id", "fraction")
missing_cols <- setdiff(required_score_cols, colnames(scores))

if (length(missing_cols) > 0) {
  stop_clear(paste0(
    "Scores file is missing required columns: ",
    paste(missing_cols, collapse = ", ")
  ))
}

log_msg("[INFO] Score rows: ", nrow(scores))
log_msg("[INFO] State-count rows: ", nrow(state_counts))
log_msg("[INFO] BApos sample rows: ", nrow(bapos_sample))

############################################################
# 5. Lock published response map
############################################################

log_msg("[STEP 2] Locking published patient response map...")

response_map <- data.frame(
  patient_id = paste0("CML", 1:9),
  response_class = c(
    rep("Optimal", 4),
    rep("Warning", 3),
    rep("Failure", 2)
  ),
  response_ordinal = c(
    rep(0, 4),
    rep(1, 3),
    rep(2, 2)
  ),
  response_binary_failure_vs_other = c(
    rep("Non_failure", 7),
    rep("Failure", 2)
  ),
  response_binary_optimal_vs_nonoptimal = c(
    rep("Optimal", 4),
    rep("Non_optimal", 5)
  ),
  mapping_source = "Warfvinge et al. eLife/PMC11540304: Optimal CML1-CML4; Warning CML5-CML7; Failure CML8-CML9.",
  mapping_status = "EXTERNAL_PUBLISHED_MAPPING_NOT_RECOVERED_FROM_GEO_METADATA",
  allowed_use = "Exploratory patient-level response overlay only; no response-prediction or validation claim.",
  stringsAsFactors = FALSE
)

response_map$response_class <- factor(
  response_map$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

write_csv_safe(response_map, "01_locked_published_response_map.csv")

scores_mapped <- merge(
  scores,
  response_map,
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

scores_mapped$response_class <- factor(
  scores_mapped$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

unmapped <- unique(scores_mapped$patient_id[is.na(scores_mapped$response_class)])

if (length(unmapped) > 0) {
  log_msg("[WARN] Unmapped patients in score table: ", collapse_vec(unmapped))
}

write_csv_safe(scores_mapped, "02_scores_with_locked_response_mapping.csv")

saveRDS(
  scores_mapped,
  file.path(DATA_OUT_DIR, "GSE236233_scores_with_locked_response_mapping.rds")
)

log_msg("[WRITE] ", rel_path_safe(
  file.path(DATA_OUT_DIR, "GSE236233_scores_with_locked_response_mapping.rds")
))

############################################################
# 6. Score response overlay
############################################################

log_msg("[STEP 3] Running exploratory response overlay for pseudo-bulk scores...")

score_cols <- CORE_RESPONSE_SCORES[CORE_RESPONSE_SCORES %in% colnames(scores_mapped)]

if (length(score_cols) == 0) {
  score_cols <- grep("^score_", colnames(scores_mapped), value = TRUE)
}

score_long <- rbind_fill(lapply(score_cols, function(sc) {
  data.frame(
    sample_tag = scores_mapped$sample_tag,
    patient_id = scores_mapped$patient_id,
    fraction = scores_mapped$fraction,
    response_class = as.character(scores_mapped$response_class),
    response_ordinal = scores_mapped$response_ordinal,
    score = sc,
    value = as.numeric(scores_mapped[[sc]]),
    stringsAsFactors = FALSE
  )
}))

score_long$response_class <- factor(
  score_long$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

write_csv_safe(score_long, "03_score_long_with_response.csv")

score_group_rows <- list()

for (sc in unique(score_long$score)) {
  for (fr in unique(score_long$fraction)) {
    for (rc in c("Optimal", "Warning", "Failure")) {
      sub <- score_long[
        score_long$score == sc &
          score_long$fraction == fr &
          as.character(score_long$response_class) == rc,
        ,
        drop = FALSE
      ]
      
      x <- sub$value
      
      score_group_rows[[length(score_group_rows) + 1]] <- data.frame(
        score = sc,
        fraction = fr,
        response_class = rc,
        n = sum(!is.na(x)),
        mean = ifelse(sum(!is.na(x)) > 0, mean(x, na.rm = TRUE), NA_real_),
        median = ifelse(sum(!is.na(x)) > 0, stats::median(x, na.rm = TRUE), NA_real_),
        sd = ifelse(sum(!is.na(x)) > 1, stats::sd(x, na.rm = TRUE), NA_real_),
        stringsAsFactors = FALSE
      )
    }
  }
}

score_group_summary <- rbind_fill(score_group_rows)
write_csv_safe(score_group_summary, "04_score_response_group_summary.csv")

score_trend_rows <- list()

for (sc in unique(score_long$score)) {
  for (fr in unique(score_long$fraction)) {
    sub <- score_long[
      score_long$score == sc &
        score_long$fraction == fr,
      ,
      drop = FALSE
    ]
    
    sp <- safe_cor_spearman(sub$value, sub$response_ordinal)
    lmres <- safe_lm_trend(sub$value, sub$response_ordinal)
    kp <- safe_kruskal(sub$value, sub$response_class)
    w_opt_fail <- safe_wilcox_two_group(
      sub$value,
      sub$response_class,
      "Optimal",
      "Failure"
    )
    
    score_trend_rows[[length(score_trend_rows) + 1]] <- data.frame(
      score = sc,
      fraction = fr,
      n = sp$n,
      n_patients = length(unique(sub$patient_id[!is.na(sub$value)])),
      spearman_rho_vs_worse_response = sp$spearman_rho,
      spearman_p = sp$spearman_p,
      lm_beta_per_worse_response_step = lmres$lm_beta_per_response_step,
      lm_p = lmres$lm_p,
      kruskal_p_3class = kp,
      wilcox_p_optimal_vs_failure = w_opt_fail,
      interpretation_guardrail = "Exploratory only; n=9 patients and mapping is external published mapping, not GEO metadata.",
      stringsAsFactors = FALSE
    )
  }
}

score_trends <- rbind_fill(score_trend_rows)
score_trends$spearman_fdr <- stats::p.adjust(score_trends$spearman_p, method = "BH")
score_trends$lm_fdr <- stats::p.adjust(score_trends$lm_p, method = "BH")

write_csv_safe(score_trends, "05_fraction_specific_score_response_trends.csv")

############################################################
# 7. Paired delta response overlay
############################################################

log_msg("[STEP 4] Running response overlay on paired 38n-minus-34p score deltas...")

delta_long <- rbind_fill(lapply(score_cols, function(sc) {
  rows <- list()
  
  for (p in unique(scores_mapped$patient_id)) {
    sub <- scores_mapped[scores_mapped$patient_id == p, , drop = FALSE]
    
    a <- sub[sub$fraction == "Lin_CD34pos", sc]
    b <- sub[sub$fraction == "Lin_CD34pos_CD38neg", sc]
    
    if (length(a) >= 1 && length(b) >= 1) {
      rm <- response_map[response_map$patient_id == p, , drop = FALSE]
      
      rows[[length(rows) + 1]] <- data.frame(
        patient_id = p,
        response_class = as.character(rm$response_class[1]),
        response_ordinal = rm$response_ordinal[1],
        score = sc,
        value_CD34pos = as.numeric(a[1]),
        value_CD34pos_CD38neg = as.numeric(b[1]),
        delta_38n_minus_34p = as.numeric(b[1]) - as.numeric(a[1]),
        stringsAsFactors = FALSE
      )
    }
  }
  
  rbind_fill(rows)
}))

if (nrow(delta_long) > 0) {
  delta_long$response_class <- factor(
    delta_long$response_class,
    levels = c("Optimal", "Warning", "Failure"),
    ordered = TRUE
  )
}

delta_summary <- rbind_fill(lapply(score_cols, function(sc) {
  sub <- delta_long[delta_long$score == sc, , drop = FALSE]
  
  if (nrow(sub) == 0) {
    return(data.frame(
      score = sc,
      n_paired_patients = 0,
      patients = "",
      mean_delta = NA_real_,
      median_delta = NA_real_,
      spearman_rho_delta_vs_worse_response = NA_real_,
      spearman_p = NA_real_,
      lm_beta_delta_per_worse_response_step = NA_real_,
      lm_p = NA_real_,
      kruskal_p_3class = NA_real_,
      wilcox_p_optimal_vs_failure = NA_real_,
      direction_of_delta = NA_character_,
      interpretation_guardrail = "No paired data available.",
      stringsAsFactors = FALSE
    ))
  }
  
  sp <- safe_cor_spearman(
    sub$delta_38n_minus_34p,
    sub$response_ordinal
  )
  
  lmres <- safe_lm_trend(
    sub$delta_38n_minus_34p,
    sub$response_ordinal
  )
  
  data.frame(
    score = sc,
    n_paired_patients = nrow(sub),
    patients = collapse_vec(sub$patient_id, n = 50),
    mean_delta = mean(sub$delta_38n_minus_34p, na.rm = TRUE),
    median_delta = stats::median(sub$delta_38n_minus_34p, na.rm = TRUE),
    spearman_rho_delta_vs_worse_response = sp$spearman_rho,
    spearman_p = sp$spearman_p,
    lm_beta_delta_per_worse_response_step = lmres$lm_beta_per_response_step,
    lm_p = lmres$lm_p,
    kruskal_p_3class = safe_kruskal(
      sub$delta_38n_minus_34p,
      sub$response_class
    ),
    wilcox_p_optimal_vs_failure = safe_wilcox_two_group(
      sub$delta_38n_minus_34p,
      sub$response_class,
      "Optimal",
      "Failure"
    ),
    direction_of_delta = ifelse(
      stats::median(sub$delta_38n_minus_34p, na.rm = TRUE) > 0,
      "higher_in_38n",
      ifelse(
        stats::median(sub$delta_38n_minus_34p, na.rm = TRUE) < 0,
        "lower_in_38n",
        "no_median_difference"
      )
    ),
    interpretation_guardrail = "Exploratory only; do not call response prediction.",
    stringsAsFactors = FALSE
  )
}))

delta_summary$spearman_fdr <- stats::p.adjust(delta_summary$spearman_p, method = "BH")
delta_summary$lm_fdr <- stats::p.adjust(delta_summary$lm_p, method = "BH")

write_csv_safe(delta_long, "06_paired_delta_score_long_with_response.csv")
write_csv_safe(delta_summary, "07_paired_delta_score_response_trends.csv")

############################################################
# 8. Cell-state response overlay
############################################################

log_msg("[STEP 5] Running exploratory response overlay for cell-state composition...")

if (nrow(state_counts) > 0) {
  state_mapped <- merge(
    state_counts,
    response_map,
    by = "patient_id",
    all.x = TRUE,
    sort = FALSE
  )
  
  state_mapped$response_class <- factor(
    state_mapped$response_class,
    levels = c("Optimal", "Warning", "Failure"),
    ordered = TRUE
  )
} else {
  state_mapped <- data.frame()
}

write_csv_safe(state_mapped, "08_transferred_label_counts_with_response.csv")

state_trend_rows <- list()

if (nrow(state_mapped) > 0) {
  for (lab in sort(unique(state_mapped$transferred_label))) {
    for (fr in sort(unique(state_mapped$fraction))) {
      sub <- state_mapped[
        state_mapped$transferred_label == lab &
          state_mapped$fraction == fr,
        ,
        drop = FALSE
      ]
      
      if (nrow(sub) == 0) next
      
      sp <- safe_cor_spearman(sub$proportion, sub$response_ordinal)
      lmres <- safe_lm_trend(sub$proportion, sub$response_ordinal)
      
      state_trend_rows[[length(state_trend_rows) + 1]] <- data.frame(
        transferred_label = lab,
        fraction = fr,
        n = sp$n,
        n_patients = length(unique(sub$patient_id[!is.na(sub$proportion)])),
        mean_proportion = mean(sub$proportion, na.rm = TRUE),
        median_proportion = stats::median(sub$proportion, na.rm = TRUE),
        spearman_rho_vs_worse_response = sp$spearman_rho,
        spearman_p = sp$spearman_p,
        lm_beta_per_worse_response_step = lmres$lm_beta_per_response_step,
        lm_p = lmres$lm_p,
        kruskal_p_3class = safe_kruskal(sub$proportion, sub$response_class),
        interpretation_guardrail = "Exploratory cell-state composition overlay only.",
        stringsAsFactors = FALSE
      )
    }
  }
}

state_trends <- rbind_fill(state_trend_rows)

if (nrow(state_trends) > 0) {
  state_trends$spearman_fdr <- stats::p.adjust(state_trends$spearman_p, method = "BH")
  state_trends$lm_fdr <- stats::p.adjust(state_trends$lm_p, method = "BH")
} else {
  state_trends <- data.frame(
    transferred_label = character(0),
    fraction = character(0),
    n = integer(0),
    n_patients = integer(0),
    mean_proportion = numeric(0),
    median_proportion = numeric(0),
    spearman_rho_vs_worse_response = numeric(0),
    spearman_p = numeric(0),
    lm_beta_per_worse_response_step = numeric(0),
    lm_p = numeric(0),
    kruskal_p_3class = numeric(0),
    interpretation_guardrail = character(0),
    spearman_fdr = numeric(0),
    lm_fdr = numeric(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(state_trends, "09_transferred_label_response_trends.csv")

############################################################
# 9. Primitive BApos-like response overlay
############################################################

log_msg("[STEP 6] Running exploratory response overlay for primitive BApos-like proportions...")

if (nrow(bapos_sample) > 0) {
  bapos_mapped <- merge(
    bapos_sample,
    response_map,
    by = "patient_id",
    all.x = TRUE,
    sort = FALSE
  )
  
  bapos_mapped$response_class <- factor(
    bapos_mapped$response_class,
    levels = c("Optimal", "Warning", "Failure"),
    ordered = TRUE
  )
} else {
  bapos_mapped <- data.frame()
}

write_csv_safe(bapos_mapped, "10_primitive_BApos_like_with_response.csv")

bapos_trend_rows <- list()

if (nrow(bapos_mapped) > 0) {
  for (fr in sort(unique(bapos_mapped$fraction))) {
    sub <- bapos_mapped[bapos_mapped$fraction == fr, , drop = FALSE]
    
    sp <- safe_cor_spearman(sub$proportion_bapos_like, sub$response_ordinal)
    lmres <- safe_lm_trend(sub$proportion_bapos_like, sub$response_ordinal)
    
    bapos_trend_rows[[length(bapos_trend_rows) + 1]] <- data.frame(
      fraction = fr,
      n = sp$n,
      n_patients = length(unique(sub$patient_id[!is.na(sub$proportion_bapos_like)])),
      mean_proportion_bapos_like = mean(sub$proportion_bapos_like, na.rm = TRUE),
      median_proportion_bapos_like = stats::median(sub$proportion_bapos_like, na.rm = TRUE),
      spearman_rho_vs_worse_response = sp$spearman_rho,
      spearman_p = sp$spearman_p,
      lm_beta_per_worse_response_step = lmres$lm_beta_per_response_step,
      lm_p = lmres$lm_p,
      kruskal_p_3class = safe_kruskal(
        sub$proportion_bapos_like,
        sub$response_class
      ),
      wilcox_p_optimal_vs_failure = safe_wilcox_two_group(
        sub$proportion_bapos_like,
        sub$response_class,
        "Optimal",
        "Failure"
      ),
      interpretation_guardrail = "Exploratory primitive BApos-like response overlay only.",
      stringsAsFactors = FALSE
    )
  }
}

bapos_trends <- rbind_fill(bapos_trend_rows)

if (nrow(bapos_trends) > 0) {
  bapos_trends$spearman_fdr <- stats::p.adjust(bapos_trends$spearman_p, method = "BH")
  bapos_trends$lm_fdr <- stats::p.adjust(bapos_trends$lm_p, method = "BH")
} else {
  bapos_trends <- data.frame(
    fraction = character(0),
    n = integer(0),
    n_patients = integer(0),
    mean_proportion_bapos_like = numeric(0),
    median_proportion_bapos_like = numeric(0),
    spearman_rho_vs_worse_response = numeric(0),
    spearman_p = numeric(0),
    lm_beta_per_worse_response_step = numeric(0),
    lm_p = numeric(0),
    kruskal_p_3class = numeric(0),
    wilcox_p_optimal_vs_failure = numeric(0),
    interpretation_guardrail = character(0),
    spearman_fdr = numeric(0),
    lm_fdr = numeric(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(bapos_trends, "11_primitive_BApos_like_response_trends.csv")

############################################################
# 10. Candidate response signal summary
############################################################

log_msg("[STEP 7] Summarizing candidate response-overlay signals...")

candidate_score_hits <- score_trends[
  !is.na(score_trends$spearman_rho_vs_worse_response) &
    abs(score_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(score_trends$spearman_p) &
    score_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

candidate_delta_hits <- delta_summary[
  !is.na(delta_summary$spearman_rho_delta_vs_worse_response) &
    abs(delta_summary$spearman_rho_delta_vs_worse_response) >= 0.5 &
    !is.na(delta_summary$spearman_p) &
    delta_summary$spearman_p <= 0.2,
  ,
  drop = FALSE
]

candidate_state_hits <- state_trends[
  !is.na(state_trends$spearman_rho_vs_worse_response) &
    abs(state_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(state_trends$spearman_p) &
    state_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

candidate_bapos_hits <- bapos_trends[
  !is.na(bapos_trends$spearman_rho_vs_worse_response) &
    abs(bapos_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(bapos_trends$spearman_p) &
    bapos_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

write_csv_safe(candidate_score_hits, "12_candidate_score_response_overlay_hits_relaxed.csv")
write_csv_safe(candidate_delta_hits, "13_candidate_delta_response_overlay_hits_relaxed.csv")
write_csv_safe(candidate_state_hits, "14_candidate_cellstate_response_overlay_hits_relaxed.csv")
write_csv_safe(candidate_bapos_hits, "15_candidate_BApos_response_overlay_hits_relaxed.csv")

candidate_summary <- data.frame(
  category = c(
    "fraction_specific_score_trends",
    "paired_delta_score_trends",
    "transferred_label_proportion_trends",
    "primitive_BApos_like_trends"
  ),
  n_relaxed_candidate_hits = c(
    nrow(candidate_score_hits),
    nrow(candidate_delta_hits),
    nrow(candidate_state_hits),
    nrow(candidate_bapos_hits)
  ),
  relaxed_hit_definition = "abs(Spearman rho) >= 0.5 and nominal p <= 0.2; exploratory ranking only, not significance claim.",
  stringsAsFactors = FALSE
)

write_csv_safe(candidate_summary, "16_response_overlay_candidate_summary.csv")

############################################################
# 11. Plots
############################################################

log_msg("[STEP 8] Making exploratory response overlay plots...")

if (MAKE_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_scores <- c(
    "score_CFVI_v1_75",
    "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean",
    "score_Iron_Metabolism_core",
    "score_Antioxidant_GPX4_axis",
    "score_GSH_NADPH_axis",
    "score_Lipid_Peroxidation_core"
  )
  
  plot_scores <- plot_scores[plot_scores %in% score_long$score]
  
  score_plot <- score_long[score_long$score %in% plot_scores, , drop = FALSE]
  score_plot <- score_plot[!is.na(score_plot$value), , drop = FALSE]
  
  if (nrow(score_plot) > 0) {
    p1 <- ggplot2::ggplot(
      score_plot,
      ggplot2::aes(x = response_class, y = value)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        ggplot2::aes(shape = fraction),
        position = ggplot2::position_jitter(width = 0.08, height = 0),
        size = 2
      ) +
      ggplot2::facet_wrap(~ score + fraction, scales = "free_y") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(
        title = "GSE236233 exploratory response overlay",
        subtitle = "Published patient response map; exploratory only, no prediction claim",
        x = "Published response class",
        y = "Pseudo-bulk score"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(
      p1,
      "GSE236233_response_overlay_scores_by_fraction",
      width = 12,
      height = 8
    )
  }
  
  delta_plot <- delta_long[delta_long$score %in% plot_scores, , drop = FALSE]
  
  if (nrow(delta_plot) > 0) {
    p2 <- ggplot2::ggplot(
      delta_plot,
      ggplot2::aes(x = response_class, y = delta_38n_minus_34p)
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        size = 2,
        position = ggplot2::position_jitter(width = 0.08, height = 0)
      ) +
      ggplot2::facet_wrap(~ score, scales = "free_y") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(
        title = "GSE236233 response overlay on paired fraction deltas",
        subtitle = "Delta = Lin-/CD34+/CD38- minus Lin-/CD34+; exploratory only",
        x = "Published response class",
        y = "Paired delta"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(
      p2,
      "GSE236233_response_overlay_paired_deltas",
      width = 10,
      height = 6
    )
  }
  
  if (nrow(bapos_mapped) > 0) {
    p3 <- ggplot2::ggplot(
      bapos_mapped,
      ggplot2::aes(x = response_class, y = proportion_bapos_like)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        ggplot2::aes(shape = fraction),
        position = ggplot2::position_jitter(width = 0.08, height = 0),
        size = 2
      ) +
      ggplot2::facet_wrap(~ fraction) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(
        title = "GSE236233 primitive BApos-like proportion response overlay",
        subtitle = "Exploratory only; patient/sample-level proportions",
        x = "Published response class",
        y = "BApos-like proportion"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
      )
    
    save_dual_plot(
      p3,
      "GSE236233_response_overlay_BApos_like",
      width = 8,
      height = 5
    )
  }
} else {
  log_msg("[INFO] ggplot2 unavailable or plotting disabled.")
}

############################################################
# 12. Decision synthesis
############################################################

log_msg("[STEP 9] Writing decision synthesis...")

n_patients_mapped <- length(unique(scores_mapped$patient_id[!is.na(scores_mapped$response_class)]))
n_response_classes <- length(unique(as.character(scores_mapped$response_class[!is.na(scores_mapped$response_class)])))

has_complete_mapping <- n_patients_mapped == 9 && n_response_classes == 3
has_any_relaxed_signal <- sum(candidate_summary$n_relaxed_candidate_hits, na.rm = TRUE) > 0

if (has_complete_mapping && has_any_relaxed_signal) {
  recommendation <- "RESPONSE_OVERLAY_ALLOWED_AS_EXPLORATORY_SUPPLEMENT_OR_SMALL_PANEL"
  reason <- paste(
    "Published response mapping was locked for all nine patients and at least one relaxed exploratory trend was detected.",
    "Use only as hypothesis-generating overlay, preferably supplement unless visually coherent."
  )
} else if (has_complete_mapping && !has_any_relaxed_signal) {
  recommendation <- "LOCK_MAPPING_BUT_DO_NOT_PRIORITIZE_RESPONSE_OVERLAY"
  reason <- paste(
    "Published response mapping was locked, but no relaxed exploratory trend was detected.",
    "Do not spend main-figure space on response overlay."
  )
} else {
  recommendation <- "DO_NOT_USE_RESPONSE_OVERLAY"
  reason <- paste(
    "Response mapping was incomplete or failed.",
    "Do not use response-stratified single-cell claims."
  )
}

decision_summary <- data.frame(
  item = c(
    "patients_with_locked_response_mapping",
    "response_classes_detected",
    "response_mapping_source",
    "response_mapping_status",
    "score_response_relaxed_hits",
    "paired_delta_response_relaxed_hits",
    "cellstate_response_relaxed_hits",
    "BApos_response_relaxed_hits",
    "response_overlay_allowed_claim_level",
    "recommendation"
  ),
  value = c(
    n_patients_mapped,
    n_response_classes,
    "Published Warfvinge et al. eLife/PMC11540304 mapping: Optimal CML1-4; Warning CML5-7; Failure CML8-9.",
    "External published mapping; not recovered from GEO metadata.",
    nrow(candidate_score_hits),
    nrow(candidate_delta_hits),
    nrow(candidate_state_hits),
    nrow(candidate_bapos_hits),
    "Exploratory/hypothesis-generating only; no prediction, no validation.",
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision_summary, "17_response_overlay_decision_summary.csv")

report_lines <- c(
  "GSE236233 RESPONSE-MAP LOCK + EXPLORATORY OVERLAY REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Locked response map",
  "   - Optimal: CML1-CML4",
  "   - Warning: CML5-CML7",
  "   - Failure: CML8-CML9",
  paste0("   - patients mapped: ", n_patients_mapped),
  paste0("   - response classes detected: ", n_response_classes),
  "   - mapping source: published Warfvinge et al. eLife/PMC11540304 text",
  "   - mapping status: external published mapping, not recovered from GEO metadata",
  "",
  "2) Exploratory overlay results",
  paste0("   - relaxed fraction-specific score hits: ", nrow(candidate_score_hits)),
  paste0("   - relaxed paired-delta score hits: ", nrow(candidate_delta_hits)),
  paste0("   - relaxed cell-state proportion hits: ", nrow(candidate_state_hits)),
  paste0("   - relaxed BApos-like hits: ", nrow(candidate_bapos_hits)),
  "   - relaxed hit definition: abs(Spearman rho) >= 0.5 and nominal p <= 0.2",
  "   - This threshold is for ranking only, not significance.",
  "",
  "3) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "4) Allowed manuscript language",
  "   - Allowed: exploratory overlay of published response categories on single-cell-derived pseudo-bulk scores.",
  "   - Allowed: hypothesis-generating response-associated trends, if coherent.",
  "   - Forbidden: predicts response.",
  "   - Forbidden: validated response biomarker.",
  "   - Forbidden: per-cell response testing.",
  "   - Forbidden: treating n=9 as definitive clinical evidence.",
  "",
  "5) Practical figure decision",
  "   - If trends are coherent: use one small exploratory panel or supplementary panel.",
  "   - If trends are weak/noisy: keep Figure 3 focused on fraction/cell-state architecture and move response overlay to supplement or omit.",
  "",
  "6) Files to send back",
  "   - Full console output",
  "   - 17_response_overlay_decision_summary.csv",
  "   - 18_next_step_response_overlay_decision.txt",
  "   - 01_locked_published_response_map.csv",
  "   - 05_fraction_specific_score_response_trends.csv",
  "   - 07_paired_delta_score_response_trends.csv",
  "   - 09_transferred_label_response_trends.csv",
  "   - 11_primitive_BApos_like_response_trends.csv",
  "   - 16_response_overlay_candidate_summary.csv",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "18_next_step_response_overlay_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 18_next_step_response_overlay_decision.txt")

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
log_msg("RESPONSE-MAP OVERLAY COMPLETE")
log_msg("Patients mapped: ", n_patients_mapped)
log_msg("Response classes: ", n_response_classes)
log_msg("Relaxed score hits: ", nrow(candidate_score_hits))
log_msg("Relaxed delta hits: ", nrow(candidate_delta_hits))
log_msg("Relaxed cell-state hits: ", nrow(candidate_state_hits))
log_msg("Relaxed BApos hits: ", nrow(candidate_bapos_hits))
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files:\n")
cat("1) ", file.path(OUT_DIR, "17_response_overlay_decision_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "18_next_step_response_overlay_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "01_locked_published_response_map.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "05_fraction_specific_score_response_trends.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "07_paired_delta_score_response_trends.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "09_transferred_label_response_trends.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "11_primitive_BApos_like_response_trends.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "16_response_overlay_candidate_summary.csv"), "\n\n", sep = "")