############################################################
# 13_GSE218184_supportive_sensitivity_audit.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Sensitivity/outlier audit for the GSE218184 supportive
#   pseudo-bulk layer.
#
# Why:
#   Processing pilot succeeded, but one CML sample may be influential.
#   Before using GSE218184 in manuscript, we must test whether
#   the CML-vs-NonCML signal is robust or outlier-driven.
#
# This script:
#   1) Loads GSE218184 pseudo-bulk scores and comparisons.
#   2) Audits QC outliers using robust MAD z-scores.
#   3) Runs leave-one-sample-out sensitivity for all scores.
#   4) Runs predefined sensitivity excluding CML446 if present.
#   5) Ranks robust supportive signals.
#   6) Writes a strict Go/No-Go manuscript-use decision.
#   7) Makes diagnostic plots.
#
# Forbidden:
#   - no response claims
#   - no definitive LSC validation
#   - no per-cell statistics
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

IN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE218184_processing_pilot"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE218184_supportive_sensitivity"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "single_cell",
  "GSE218184_supportive_sensitivity"
)

TABLE_OUT_DIR <- file.path(
  ROOT,
  "tables",
  "single_cell",
  "GSE218184_supportive"
)

SCORES_CSV <- file.path(IN_DIR, "11_pseudobulk_scores_by_sample.csv")
QC_CSV <- file.path(IN_DIR, "05_sample_qc_summary.csv")
FULL_COMPARISON_CSV <- file.path(IN_DIR, "13_CML_vs_NonCML_score_comparisons.csv")
PROCESSING_SUMMARY_CSV <- file.path(IN_DIR, "14_processing_pilot_summary.csv")

MAKE_PLOTS <- TRUE

CORE_SCORE_ORDER <- c(
  "score_CFVI_v1_75",
  "score_FRG_Driver_core",
  "score_FRG_Suppressor_core",
  "score_Iron_Metabolism_core",
  "score_Antioxidant_GPX4_axis",
  "score_Lipid_Peroxidation_core",
  "score_GSH_NADPH_axis",
  "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean"
)

SCORE_LABELS <- c(
  score_CFVI_v1_75 = "CFVI-like mean score",
  score_FRG_Driver_core = "FRG driver",
  score_FRG_Suppressor_core = "FRG suppressor",
  score_Iron_Metabolism_core = "Iron metabolism",
  score_Antioxidant_GPX4_axis = "GPX4 antioxidant",
  score_Lipid_Peroxidation_core = "Lipid peroxidation",
  score_GSH_NADPH_axis = "GSH/NADPH",
  score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean = "Weighted PC1-like"
)

PREDEFINED_SUSPECT_SAMPLE <- "GSM6736191_CML446"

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

safe_read_csv <- function(path) {
  if (!file.exists(path)) {
    stop_clear(paste0("Missing required input:\n", path))
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

pretty_score <- function(x) {
  out <- SCORE_LABELS[x]
  out[is.na(out)] <- x[is.na(out)]
  unname(out)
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
  x_cml <- as.numeric(x_cml[!is.na(x_cml)])
  x_ctrl <- as.numeric(x_ctrl[!is.na(x_ctrl)])
  
  if (length(x_cml) < 2 || length(x_ctrl) < 2) return(NA_real_)
  
  s1 <- stats::sd(x_cml)
  s0 <- stats::sd(x_ctrl)
  
  if (is.na(s1) || is.na(s0)) return(NA_real_)
  
  sp <- sqrt(((length(x_cml) - 1) * s1^2 + (length(x_ctrl) - 1) * s0^2) /
               (length(x_cml) + length(x_ctrl) - 2))
  
  if (is.na(sp) || sp == 0) return(NA_real_)
  
  (mean(x_cml) - mean(x_ctrl)) / sp
}

compare_score <- function(df, score_col) {
  x_cml <- df[[score_col]][df$disease_group_short == "CML"]
  x_ctrl <- df[[score_col]][df$disease_group_short == "NonCML"]
  
  n_cml <- sum(!is.na(x_cml))
  n_ctrl <- sum(!is.na(x_ctrl))
  
  if (n_cml == 0 || n_ctrl == 0) {
    return(data.frame(
      score = score_col,
      n_CML = n_cml,
      n_NonCML = n_ctrl,
      mean_CML = NA_real_,
      mean_NonCML = NA_real_,
      median_CML = NA_real_,
      median_NonCML = NA_real_,
      mean_delta_CML_minus_NonCML = NA_real_,
      median_delta_CML_minus_NonCML = NA_real_,
      wilcoxon_p_CML_vs_NonCML = NA_real_,
      cohen_d_CML_minus_NonCML = NA_real_,
      direction = NA_character_,
      stringsAsFactors = FALSE
    ))
  }
  
  med_cml <- stats::median(x_cml, na.rm = TRUE)
  med_ctrl <- stats::median(x_ctrl, na.rm = TRUE)
  
  data.frame(
    score = score_col,
    n_CML = n_cml,
    n_NonCML = n_ctrl,
    mean_CML = mean(x_cml, na.rm = TRUE),
    mean_NonCML = mean(x_ctrl, na.rm = TRUE),
    median_CML = med_cml,
    median_NonCML = med_ctrl,
    mean_delta_CML_minus_NonCML = mean(x_cml, na.rm = TRUE) - mean(x_ctrl, na.rm = TRUE),
    median_delta_CML_minus_NonCML = med_cml - med_ctrl,
    wilcoxon_p_CML_vs_NonCML = safe_wilcox_two_group(df[[score_col]], df$disease_group_short, "NonCML", "CML"),
    cohen_d_CML_minus_NonCML = cohen_d_unpaired(x_cml, x_ctrl),
    direction = ifelse(
      med_cml > med_ctrl,
      "higher_in_CML",
      ifelse(med_cml < med_ctrl, "lower_in_CML", "no_median_difference")
    ),
    stringsAsFactors = FALSE
  )
}

robust_z <- function(x) {
  x <- as.numeric(x)
  med <- stats::median(x, na.rm = TRUE)
  madv <- stats::mad(x, constant = 1.4826, na.rm = TRUE)
  
  if (is.na(madv) || madv == 0) {
    return(rep(NA_real_, length(x)))
  }
  
  (x - med) / madv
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

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_GSE218184_supportive_sensitivity_console_log.txt")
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
log_msg("GSE218184 SUPPORTIVE SENSITIVITY / OUTLIER AUDIT")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# 4. Load data
############################################################

log_msg("[STEP 1] Loading GSE218184 pilot outputs...")

scores <- safe_read_csv(SCORES_CSV)
qc <- safe_read_csv(QC_CSV)
full_comp <- safe_read_csv(FULL_COMPARISON_CSV)
processing_summary <- safe_read_csv(PROCESSING_SUMMARY_CSV)

score_cols <- CORE_SCORE_ORDER[CORE_SCORE_ORDER %in% colnames(scores)]
if (length(score_cols) == 0) {
  score_cols <- grep("^score_", colnames(scores), value = TRUE)
}

scores$disease_group_short <- as.character(scores$disease_group_short)
scores$sample_stem <- as.character(scores$sample_stem)

log_msg("[INFO] score rows: ", nrow(scores))
log_msg("[INFO] score columns: ", length(score_cols))
log_msg("[INFO] groups: ", collapse_vec(unique(scores$disease_group_short)))

############################################################
# 5. QC outlier audit
############################################################

log_msg("[STEP 2] Auditing QC outliers...")

qc2 <- qc

qc_metrics <- intersect(
  c(
    "n_cells",
    "n_features",
    "total_counts",
    "median_counts_per_cell",
    "median_features_per_cell"
  ),
  colnames(qc2)
)

for (m in qc_metrics) {
  qc2[[paste0(m, "_robust_z")]] <- robust_z(qc2[[m]])
}

qc2$n_qc_flags_abs_robust_z_ge_3 <- rowSums(
  abs(qc2[, paste0(qc_metrics, "_robust_z"), drop = FALSE]) >= 3,
  na.rm = TRUE
)

qc2$qc_outlier_flag <- qc2$n_qc_flags_abs_robust_z_ge_3 > 0

write_csv_safe(qc2, "01_QC_outlier_audit.csv")
write_csv_safe(qc2, "GSE218184_QC_outlier_audit.csv", out_dir = TABLE_OUT_DIR)

qc_outliers <- qc2$sample_stem[qc2$qc_outlier_flag]
log_msg("[INFO] QC outlier candidates: ", ifelse(length(qc_outliers) == 0, "none", collapse_vec(qc_outliers)))

############################################################
# 6. Full comparison recalc
############################################################

log_msg("[STEP 3] Recomputing full CML vs NonCML comparisons...")

full_recalc <- rbind_fill(lapply(score_cols, function(sc) {
  compare_score(scores, sc)
}))

full_recalc$wilcoxon_fdr <- stats::p.adjust(full_recalc$wilcoxon_p_CML_vs_NonCML, method = "BH")
full_recalc$score_label <- pretty_score(full_recalc$score)

write_csv_safe(full_recalc, "02_full_comparison_recomputed.csv")
write_csv_safe(full_recalc, "GSE218184_full_comparison_recomputed.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 7. Leave-one-sample-out sensitivity
############################################################

log_msg("[STEP 4] Running leave-one-sample-out sensitivity...")

loo_rows <- list()

for (left_out in scores$sample_stem) {
  sub <- scores[scores$sample_stem != left_out, , drop = FALSE]
  
  for (sc in score_cols) {
    cmp <- compare_score(sub, sc)
    cmp$left_out_sample <- left_out
    cmp$left_out_group <- scores$disease_group_short[match(left_out, scores$sample_stem)]
    cmp$left_out_subject_id <- scores$subject_id[match(left_out, scores$sample_stem)]
    loo_rows[[length(loo_rows) + 1]] <- cmp
  }
}

loo_df <- rbind_fill(loo_rows)
loo_df$score_label <- pretty_score(loo_df$score)

write_csv_safe(loo_df, "03_leave_one_sample_out_comparisons.csv")

############################################################
# 8. Summarize leave-one-out stability
############################################################

log_msg("[STEP 5] Summarizing leave-one-out stability...")

stability_rows <- list()

for (sc in score_cols) {
  full <- full_recalc[full_recalc$score == sc, , drop = FALSE]
  sub <- loo_df[loo_df$score == sc, , drop = FALSE]
  
  full_direction <- full$direction[1]
  full_d <- full$cohen_d_CML_minus_NonCML[1]
  full_p <- full$wilcoxon_p_CML_vs_NonCML[1]
  full_delta <- full$median_delta_CML_minus_NonCML[1]
  
  loo_same_direction <- mean(sub$direction == full_direction, na.rm = TRUE)
  loo_all_same_direction <- all(sub$direction == full_direction, na.rm = TRUE)
  
  loo_min_abs_d <- suppressWarnings(min(abs(sub$cohen_d_CML_minus_NonCML), na.rm = TRUE))
  if (!is.finite(loo_min_abs_d)) loo_min_abs_d <- NA_real_
  
  loo_median_abs_d <- stats::median(abs(sub$cohen_d_CML_minus_NonCML), na.rm = TRUE)
  loo_max_p <- suppressWarnings(max(sub$wilcoxon_p_CML_vs_NonCML, na.rm = TRUE))
  if (!is.finite(loo_max_p)) loo_max_p <- NA_real_
  
  worst_by_d <- sub$left_out_sample[which.min(abs(sub$cohen_d_CML_minus_NonCML))]
  worst_by_p <- sub$left_out_sample[which.max(sub$wilcoxon_p_CML_vs_NonCML)]
  
  stability_rows[[length(stability_rows) + 1]] <- data.frame(
    score = sc,
    score_label = pretty_score(sc),
    full_direction = full_direction,
    full_median_delta_CML_minus_NonCML = full_delta,
    full_cohen_d = full_d,
    full_wilcoxon_p = full_p,
    loo_same_direction_fraction = loo_same_direction,
    loo_all_same_direction = loo_all_same_direction,
    loo_min_abs_cohen_d = loo_min_abs_d,
    loo_median_abs_cohen_d = loo_median_abs_d,
    loo_max_wilcoxon_p = loo_max_p,
    most_influential_left_out_by_min_abs_d = worst_by_d[1],
    most_influential_left_out_by_max_p = worst_by_p[1],
    stringsAsFactors = FALSE
  )
}

stability_df <- rbind_fill(stability_rows)

stability_df$robust_directional_signal <- with(
  stability_df,
  loo_same_direction_fraction >= 0.8 &
    !is.na(loo_median_abs_cohen_d) &
    loo_median_abs_cohen_d >= 0.8
)

stability_df$strict_robust_signal <- with(
  stability_df,
  loo_all_same_direction &
    !is.na(loo_min_abs_cohen_d) &
    loo_min_abs_cohen_d >= 0.5
)

write_csv_safe(stability_df, "04_leave_one_out_stability_summary.csv")
write_csv_safe(stability_df, "GSE218184_leave_one_out_stability_summary.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 9. Predefined suspect-sample sensitivity
############################################################

log_msg("[STEP 6] Running predefined suspect-sample sensitivity...")

suspect_present <- PREDEFINED_SUSPECT_SAMPLE %in% scores$sample_stem

if (suspect_present) {
  scores_no_suspect <- scores[scores$sample_stem != PREDEFINED_SUSPECT_SAMPLE, , drop = FALSE]
  
  no_suspect_comp <- rbind_fill(lapply(score_cols, function(sc) {
    compare_score(scores_no_suspect, sc)
  }))
  
  no_suspect_comp$excluded_sample <- PREDEFINED_SUSPECT_SAMPLE
  no_suspect_comp$score_label <- pretty_score(no_suspect_comp$score)
  no_suspect_comp$wilcoxon_fdr <- stats::p.adjust(no_suspect_comp$wilcoxon_p_CML_vs_NonCML, method = "BH")
} else {
  no_suspect_comp <- data.frame(
    score = character(0),
    n_CML = integer(0),
    n_NonCML = integer(0),
    mean_CML = numeric(0),
    mean_NonCML = numeric(0),
    median_CML = numeric(0),
    median_NonCML = numeric(0),
    mean_delta_CML_minus_NonCML = numeric(0),
    median_delta_CML_minus_NonCML = numeric(0),
    wilcoxon_p_CML_vs_NonCML = numeric(0),
    cohen_d_CML_minus_NonCML = numeric(0),
    direction = character(0),
    excluded_sample = character(0),
    score_label = character(0),
    wilcoxon_fdr = numeric(0),
    stringsAsFactors = FALSE
  )
}

write_csv_safe(no_suspect_comp, "05_predefined_suspect_exclusion_comparisons.csv")
write_csv_safe(no_suspect_comp, "GSE218184_predefined_suspect_exclusion_comparisons.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 10. Curated manuscript-use decision table
############################################################

log_msg("[STEP 7] Building curated supportive-signal table...")

curated <- merge(
  full_recalc,
  stability_df[, c(
    "score",
    "loo_same_direction_fraction",
    "loo_all_same_direction",
    "loo_min_abs_cohen_d",
    "loo_median_abs_cohen_d",
    "loo_max_wilcoxon_p",
    "robust_directional_signal",
    "strict_robust_signal",
    "most_influential_left_out_by_min_abs_d",
    "most_influential_left_out_by_max_p"
  )],
  by = "score",
  all.x = TRUE,
  sort = FALSE
)

if (nrow(no_suspect_comp) > 0) {
  no_suspect_sub <- no_suspect_comp[, c(
    "score",
    "direction",
    "median_delta_CML_minus_NonCML",
    "wilcoxon_p_CML_vs_NonCML",
    "cohen_d_CML_minus_NonCML"
  )]
  colnames(no_suspect_sub) <- c(
    "score",
    "no_suspect_direction",
    "no_suspect_median_delta",
    "no_suspect_wilcoxon_p",
    "no_suspect_cohen_d"
  )
  
  curated <- merge(curated, no_suspect_sub, by = "score", all.x = TRUE, sort = FALSE)
} else {
  curated$no_suspect_direction <- NA_character_
  curated$no_suspect_median_delta <- NA_real_
  curated$no_suspect_wilcoxon_p <- NA_real_
  curated$no_suspect_cohen_d <- NA_real_
}

curated$manuscript_tier <- ifelse(
  curated$strict_robust_signal,
  "supportive_signal_strict",
  ifelse(
    curated$robust_directional_signal,
    "supportive_signal_directional",
    ifelse(
      !is.na(curated$cohen_d_CML_minus_NonCML) &
        abs(curated$cohen_d_CML_minus_NonCML) >= 0.8,
      "effect_size_only_sensitive",
      "weak_or_unstable"
    )
  )
)

curated$allowed_use <- ifelse(
  curated$manuscript_tier %in% c("supportive_signal_strict", "supportive_signal_directional"),
  "May be used as supportive independent pseudo-bulk evidence; preferably supplement or small supporting panel.",
  "Do not emphasize in main text; at most mention as weak/sensitive or omit."
)

curated <- curated[order(
  match(curated$manuscript_tier, c(
    "supportive_signal_strict",
    "supportive_signal_directional",
    "effect_size_only_sensitive",
    "weak_or_unstable"
  )),
  -abs(curated$cohen_d_CML_minus_NonCML)
), ]

write_csv_safe(curated, "06_curated_supportive_signal_decision_table.csv")
write_csv_safe(curated, "GSE218184_curated_supportive_signal_decision_table.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 11. Plots
############################################################

log_msg("[STEP 8] Making sensitivity plots...")

if (MAKE_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  plot_scores <- c(
    "score_CFVI_v1_75",
    "score_FRG_Driver_core",
    "score_Iron_Metabolism_core",
    "score_Lipid_Peroxidation_core",
    "score_GSH_NADPH_axis",
    "score_scRNA_pseudobulk_CFVI_like_weighted_PC1_clean"
  )
  plot_scores <- plot_scores[plot_scores %in% score_cols]
  
  plot_long <- rbind_fill(lapply(plot_scores, function(sc) {
    data.frame(
      sample_stem = scores$sample_stem,
      subject_id = scores$subject_id,
      disease_group_short = scores$disease_group_short,
      score = sc,
      score_label = pretty_score(sc),
      value = as.numeric(scores[[sc]]),
      qc_outlier_flag = qc2$qc_outlier_flag[match(scores$sample_stem, qc2$sample_stem)],
      predefined_suspect = scores$sample_stem == PREDEFINED_SUSPECT_SAMPLE,
      stringsAsFactors = FALSE
    )
  }))
  
  plot_long$disease_group_short <- factor(plot_long$disease_group_short, levels = c("NonCML", "CML"))
  plot_long$score_label <- factor(plot_long$score_label, levels = pretty_score(plot_scores))
  
  if (nrow(plot_long) > 0) {
    p1 <- ggplot2::ggplot(
      plot_long,
      ggplot2::aes(x = disease_group_short, y = value)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        ggplot2::aes(shape = predefined_suspect),
        size = 2.4,
        position = ggplot2::position_jitter(width = 0.08, height = 0)
      ) +
      ggplot2::facet_wrap(~ score_label, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "GSE218184 supportive pseudo-bulk scores with suspect-sample flag",
        subtitle = "Supportive only; no response claim, no definitive LSC validation",
        x = NULL,
        y = "Pseudo-bulk score",
        shape = paste0("Predefined suspect\n", PREDEFINED_SUSPECT_SAMPLE)
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 20, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p1, "GSE218184_scores_with_suspect_flag", width = 11, height = 7)
  }
  
  loo_plot <- loo_df[loo_df$score %in% plot_scores, , drop = FALSE]
  loo_plot$score_label <- factor(pretty_score(loo_plot$score), levels = pretty_score(plot_scores))
  loo_plot$left_out_is_suspect <- loo_plot$left_out_sample == PREDEFINED_SUSPECT_SAMPLE
  
  if (nrow(loo_plot) > 0) {
    p2 <- ggplot2::ggplot(
      loo_plot,
      ggplot2::aes(x = left_out_sample, y = cohen_d_CML_minus_NonCML)
    ) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
      ggplot2::geom_point(ggplot2::aes(shape = left_out_is_suspect), size = 2.2) +
      ggplot2::facet_wrap(~ score_label, scales = "free_y") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(
        title = "GSE218184 leave-one-sample-out sensitivity",
        subtitle = "Cohen's d for CML minus NonCML after excluding each sample",
        x = "Left-out sample",
        y = "Cohen's d",
        shape = "Left-out sample is\npredefined suspect"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 70, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p2, "GSE218184_leave_one_out_cohen_d", width = 13, height = 8)
  }
  
  qc_plot_metrics <- c("n_cells", "total_counts", "median_counts_per_cell", "median_features_per_cell")
  qc_plot_metrics <- qc_plot_metrics[qc_plot_metrics %in% colnames(qc2)]
  
  qc_long <- rbind_fill(lapply(qc_plot_metrics, function(m) {
    data.frame(
      sample_stem = qc2$sample_stem,
      disease_group_short = qc2$disease_group_short,
      metric = m,
      value = as.numeric(qc2[[m]]),
      qc_outlier_flag = qc2$qc_outlier_flag,
      predefined_suspect = qc2$sample_stem == PREDEFINED_SUSPECT_SAMPLE,
      stringsAsFactors = FALSE
    )
  }))
  
  qc_long$disease_group_short <- factor(qc_long$disease_group_short, levels = c("NonCML", "CML"))
  
  if (nrow(qc_long) > 0) {
    p3 <- ggplot2::ggplot(
      qc_long,
      ggplot2::aes(x = disease_group_short, y = value)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        ggplot2::aes(shape = predefined_suspect),
        position = ggplot2::position_jitter(width = 0.08, height = 0),
        size = 2.2
      ) +
      ggplot2::facet_wrap(~ metric, scales = "free_y") +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::labs(
        title = "GSE218184 QC sensitivity audit",
        subtitle = "Sample-level QC; suspect sample flagged",
        x = NULL,
        y = "Value",
        shape = paste0("Predefined suspect\n", PREDEFINED_SUSPECT_SAMPLE)
      ) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 20, hjust = 1))
    
    save_dual_plot(p3, "GSE218184_QC_sensitivity", width = 10, height = 6)
  }
}

############################################################
# 12. Final decision
############################################################

log_msg("[STEP 9] Writing final manuscript-use decision...")

n_qc_outliers <- length(qc_outliers)
n_strict <- sum(curated$manuscript_tier == "supportive_signal_strict", na.rm = TRUE)
n_directional <- sum(curated$manuscript_tier == "supportive_signal_directional", na.rm = TRUE)
n_effect_only <- sum(curated$manuscript_tier == "effect_size_only_sensitive", na.rm = TRUE)

suspect_is_qc_outlier <- PREDEFINED_SUSPECT_SAMPLE %in% qc_outliers

if (n_strict >= 1 || n_directional >= 2) {
  recommendation <- "USE_GSE218184_AS_SUPPORTIVE_SUPPLEMENTARY_LAYER"
  reason <- paste(
    "At least one robust or multiple directional supportive signals remained after sensitivity analysis.",
    "Use GSE218184 as an independent supportive pseudo-bulk layer, preferably supplement or small supporting panel."
  )
} else if ((n_directional + n_effect_only) >= 2) {
  recommendation <- "USE_WITH_CAUTION_ONLY_IN_SUPPLEMENT_OR_TEXT"
  reason <- paste(
    "Signals are directionally present but sensitivity/outlier dependence is nontrivial.",
    "Do not use as a main panel."
  )
} else {
  recommendation <- "DO_NOT_USE_GSE218184_IN_MANUSCRIPT"
  reason <- paste(
    "Supportive signals were weak or unstable.",
    "Avoid adding noise to the upgraded manuscript."
  )
}

summary_df <- data.frame(
  item = c(
    "samples",
    "CML_samples",
    "NonCML_samples",
    "QC_outlier_candidates",
    "QC_outlier_samples",
    "predefined_suspect_sample",
    "predefined_suspect_is_QC_outlier",
    "strict_robust_supportive_signals",
    "directional_robust_supportive_signals",
    "effect_size_only_sensitive_signals",
    "recommendation"
  ),
  value = c(
    nrow(scores),
    sum(scores$disease_group_short == "CML", na.rm = TRUE),
    sum(scores$disease_group_short == "NonCML", na.rm = TRUE),
    n_qc_outliers,
    ifelse(n_qc_outliers == 0, "none", collapse_vec(qc_outliers)),
    PREDEFINED_SUSPECT_SAMPLE,
    suspect_is_qc_outlier,
    n_strict,
    n_directional,
    n_effect_only,
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "07_GSE218184_supportive_sensitivity_summary.csv")
write_csv_safe(summary_df, "GSE218184_supportive_sensitivity_summary.csv", out_dir = TABLE_OUT_DIR)

report_lines <- c(
  "GSE218184 SUPPORTIVE SENSITIVITY / OUTLIER AUDIT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) QC/outlier status",
  paste0("   - QC outlier candidates: ", n_qc_outliers),
  paste0("   - QC outlier samples: ", ifelse(n_qc_outliers == 0, "none", collapse_vec(qc_outliers))),
  paste0("   - predefined suspect sample: ", PREDEFINED_SUSPECT_SAMPLE),
  paste0("   - predefined suspect is QC outlier: ", suspect_is_qc_outlier),
  "",
  "2) Sensitivity status",
  paste0("   - strict robust supportive signals: ", n_strict),
  paste0("   - directional robust supportive signals: ", n_directional),
  paste0("   - effect-size-only sensitive signals: ", n_effect_only),
  "",
  "3) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "4) Allowed manuscript use",
  "   - Allowed: independent supportive pseudo-bulk CML vs non-CML/control evidence.",
  "   - Prefer: supplement or one small supporting panel.",
  "   - Forbidden: response claim.",
  "   - Forbidden: definitive LSC validation.",
  "   - Forbidden: over-weighting this dataset if signals are sensitivity-dependent.",
  "",
  "5) Files to send back",
  "   - Full console output",
  "   - 07_GSE218184_supportive_sensitivity_summary.csv",
  "   - 08_next_step_GSE218184_supportive_sensitivity_decision.txt",
  "   - 01_QC_outlier_audit.csv",
  "   - 04_leave_one_out_stability_summary.csv",
  "   - 05_predefined_suspect_exclusion_comparisons.csv",
  "   - 06_curated_supportive_signal_decision_table.csv",
  "   - PNG previews from results/single_cell/GSE218184_supportive_sensitivity/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "08_next_step_GSE218184_supportive_sensitivity_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] 08_next_step_GSE218184_supportive_sensitivity_decision.txt")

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
log_msg("GSE218184 SUPPORTIVE SENSITIVITY AUDIT COMPLETE")
log_msg("QC outlier candidates: ", n_qc_outliers)
log_msg("QC outlier samples: ", ifelse(n_qc_outliers == 0, "none", collapse_vec(qc_outliers)))
log_msg("Strict robust supportive signals: ", n_strict)
log_msg("Directional robust supportive signals: ", n_directional)
log_msg("Effect-size-only sensitive signals: ", n_effect_only)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "07_GSE218184_supportive_sensitivity_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "08_next_step_GSE218184_supportive_sensitivity_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "01_QC_outlier_audit.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "04_leave_one_out_stability_summary.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "05_predefined_suspect_exclusion_comparisons.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "06_curated_supportive_signal_decision_table.csv"), "\n", sep = "")
cat("7) PNG previews from: ", FIG_OUT_DIR, "\n\n", sep = "")