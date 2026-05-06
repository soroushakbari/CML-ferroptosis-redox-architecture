############################################################
# 16_response_ML_robustness_package.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Create final manuscript-ready package for response ML
#   robustness outputs.
#
# Input:
#   Outputs from 15_response_ML_permutation_bootstrap.R
#
# Output:
#   - compact ML robustness summary tables
#   - cleaned supplementary/minor-panel plots
#   - manuscript interpretation text
#
# Final interpretation:
#   ML is exploratory only.
#   Cross-cohort transfer is not robust.
#   Do not claim validated prediction.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

IN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_robustness"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_final_package"
)

TABLE_OUT_DIR <- file.path(
  ROOT,
  "tables",
  "ML_robustness_final"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "ML_robustness_final"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

now_chr <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
make_line <- function(char = "-", n = 78) paste(rep(char, n), collapse = "")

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

LOG_FILE <- file.path(OUT_DIR, "99_response_ML_final_package_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) stop_clear(paste0("Missing input:\n", path))
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

collapse_vec <- function(x, n = 30) {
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

pretty_model <- function(x) {
  out <- x
  out[out == "logit"] <- "Logistic regression"
  out[out == "elastic_net"] <- "Elastic net"
  out[out == "xgboost"] <- "XGBoost"
  out
}

pretty_metric <- function(x) {
  out <- x
  out[out == "auroc"] <- "AUROC"
  out[out == "auprc_average_precision"] <- "AUPRC"
  out[out == "auprc_lift_over_prevalence"] <- "AUPRC / prevalence"
  out[out == "balanced_accuracy"] <- "Balanced accuracy"
  out[out == "brier"] <- "Brier score"
  out
}

############################################################
# Start
############################################################

log_msg(make_line("="))
log_msg("RESPONSE ML FINAL ROBUSTNESS PACKAGE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("IN_DIR: ", IN_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Load inputs
############################################################

summary_df <- safe_read_csv(file.path(IN_DIR, "15_response_ML_robustness_summary.csv"))
decision <- safe_read_csv(file.path(IN_DIR, "14_ML_robustness_metric_decision_table.csv"))
within_obs <- safe_read_csv(file.path(IN_DIR, "05_within_cohort_observed_metrics.csv"))
within_perm <- safe_read_csv(file.path(IN_DIR, "08_within_cohort_permutation_summary.csv"))
within_boot <- safe_read_csv(file.path(IN_DIR, "06_within_cohort_bootstrap_CI.csv"))
cross_obs <- safe_read_csv(file.path(IN_DIR, "10_cross_cohort_observed_metrics.csv"))
cross_perm <- safe_read_csv(file.path(IN_DIR, "13_cross_cohort_permutation_summary.csv"))
cross_boot <- safe_read_csv(file.path(IN_DIR, "11_cross_cohort_bootstrap_CI.csv"))
label_lock <- safe_read_csv(file.path(IN_DIR, "01_locked_response_label_summary.csv"))

############################################################
# 1. Compact decision table
############################################################

log_msg("[STEP 1] Building compact ML decision table...")

decision2 <- decision

decision2$model_label <- pretty_model(decision2$model)
decision2$metric_label <- pretty_metric(decision2$metric)

decision2$evidence_tier <- ifelse(
  decision2$passes_strict_null,
  "strict_permutation_support",
  ifelse(
    decision2$passes_relaxed_null,
    "relaxed_permutation_support",
    "no_permutation_support"
  )
)

decision2$allowed_manuscript_use <- ifelse(
  decision2$passes_strict_null,
  "Can be mentioned as the strongest exploratory ML signal.",
  ifelse(
    decision2$passes_relaxed_null,
    "Can be mentioned only as relaxed exploratory support.",
    "Do not emphasize; use as negative/limited robustness evidence."
  )
)

decision2$analysis_label <- ifelse(
  decision2$analysis == "within_cohort_repeated_CV",
  paste0("Within-cohort CV: ", decision2$test_context),
  paste0("Cross-cohort: ", decision2$train_context, " to ", decision2$test_context)
)

decision_compact <- decision2[, c(
  "analysis_label",
  "model_label",
  "metric_label",
  "observed",
  "null_mean",
  "empirical_p",
  "passes_relaxed_null",
  "passes_strict_null",
  "evidence_tier",
  "allowed_manuscript_use"
)]

decision_compact <- decision_compact[order(
  match(decision_compact$evidence_tier, c(
    "strict_permutation_support",
    "relaxed_permutation_support",
    "no_permutation_support"
  )),
  decision_compact$empirical_p
), ]

write_csv_safe(decision_compact, "01_ML_robustness_compact_decision_table.csv")
write_csv_safe(decision_compact, "ML_robustness_compact_decision_table.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 2. Observed metrics + bootstrap CI table
############################################################

log_msg("[STEP 2] Building observed metrics with bootstrap CI table...")

within_boot_wide <- within_boot[
  within_boot$metric %in% c(
    "auroc",
    "auprc_average_precision",
    "auprc_lift_over_prevalence",
    "balanced_accuracy",
    "sensitivity",
    "specificity",
    "brier"
  ),
  ,
  drop = FALSE
]

within_boot_wide$analysis <- "within_cohort_repeated_CV"
within_boot_wide$train_context <- within_boot_wide$cohort
within_boot_wide$test_context <- within_boot_wide$cohort

cross_boot_wide <- cross_boot[
  cross_boot$metric %in% c(
    "auroc",
    "auprc_average_precision",
    "auprc_lift_over_prevalence",
    "balanced_accuracy",
    "sensitivity",
    "specificity",
    "brier"
  ),
  ,
  drop = FALSE
]

cross_boot_wide$analysis <- "cross_cohort_transfer"
cross_boot_wide$train_context <- cross_boot_wide$train_cohort
cross_boot_wide$test_context <- cross_boot_wide$test_cohort

boot_all <- rbind_fill(list(
  within_boot_wide[, c(
    "analysis", "train_context", "test_context", "model", "metric",
    "n_boot_valid", "median", "ci_low_2.5", "ci_high_97.5"
  )],
  cross_boot_wide[, c(
    "analysis", "train_context", "test_context", "model", "metric",
    "n_boot_valid", "median", "ci_low_2.5", "ci_high_97.5"
  )]
))

obs_within_long <- rbind_fill(lapply(seq_len(nrow(within_obs)), function(i) {
  row <- within_obs[i, ]
  data.frame(
    analysis = "within_cohort_repeated_CV",
    train_context = row$cohort,
    test_context = row$cohort,
    model = row$model,
    metric = c(
      "auroc",
      "auprc_average_precision",
      "auprc_lift_over_prevalence",
      "balanced_accuracy",
      "sensitivity",
      "specificity",
      "brier"
    ),
    observed = c(
      row$auroc,
      row$auprc_average_precision,
      row$auprc_lift_over_prevalence,
      row$balanced_accuracy,
      row$sensitivity,
      row$specificity,
      row$brier
    ),
    prevalence_nonresponse = row$prevalence_nonresponse,
    stringsAsFactors = FALSE
  )
}))

obs_cross_long <- rbind_fill(lapply(seq_len(nrow(cross_obs)), function(i) {
  row <- cross_obs[i, ]
  data.frame(
    analysis = "cross_cohort_transfer",
    train_context = row$train_cohort,
    test_context = row$test_cohort,
    model = row$model,
    metric = c(
      "auroc",
      "auprc_average_precision",
      "auprc_lift_over_prevalence",
      "balanced_accuracy",
      "sensitivity",
      "specificity",
      "brier"
    ),
    observed = c(
      row$auroc,
      row$auprc_average_precision,
      row$auprc_lift_over_prevalence,
      row$balanced_accuracy,
      row$sensitivity,
      row$specificity,
      row$brier
    ),
    prevalence_nonresponse = row$prevalence_nonresponse,
    stringsAsFactors = FALSE
  )
}))

obs_all <- rbind_fill(list(obs_within_long, obs_cross_long))

obs_boot <- merge(
  obs_all,
  boot_all,
  by = c("analysis", "train_context", "test_context", "model", "metric"),
  all.x = TRUE,
  sort = FALSE
)

obs_boot$model_label <- pretty_model(obs_boot$model)
obs_boot$metric_label <- pretty_metric(obs_boot$metric)
obs_boot$analysis_label <- ifelse(
  obs_boot$analysis == "within_cohort_repeated_CV",
  paste0("Within-cohort CV: ", obs_boot$test_context),
  paste0("Cross-cohort: ", obs_boot$train_context, " to ", obs_boot$test_context)
)

obs_boot <- obs_boot[, c(
  "analysis_label",
  "analysis",
  "train_context",
  "test_context",
  "model",
  "model_label",
  "metric",
  "metric_label",
  "observed",
  "median",
  "ci_low_2.5",
  "ci_high_97.5",
  "prevalence_nonresponse",
  "n_boot_valid"
)]

write_csv_safe(obs_boot, "02_ML_observed_metrics_with_bootstrap_CI.csv")
write_csv_safe(obs_boot, "ML_observed_metrics_with_bootstrap_CI.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 3. Final ML evidence summary
############################################################

log_msg("[STEP 3] Building final evidence summary...")

strict_rows <- decision2[decision2$passes_strict_null, , drop = FALSE]
relaxed_rows <- decision2[decision2$passes_relaxed_null & !decision2$passes_strict_null, , drop = FALSE]
cross_pass <- decision2[
  decision2$analysis == "cross_cohort_transfer" &
    decision2$passes_relaxed_null,
  ,
  drop = FALSE
]

evidence_summary <- data.frame(
  item = c(
    "total_samples",
    "GSE14671_samples",
    "GSE2535_samples",
    "positive_class",
    "models_run",
    "strict_permutation_supported_metrics",
    "relaxed_only_permutation_supported_metrics",
    "cross_cohort_supported_metrics",
    "final_ML_position",
    "recommended_figure_position",
    "forbidden_claim"
  ),
  value = c(
    summary_df$value[summary_df$item == "n_samples_total"],
    summary_df$value[summary_df$item == "n_GSE14671"],
    summary_df$value[summary_df$item == "n_GSE2535"],
    summary_df$value[summary_df$item == "positive_class"],
    summary_df$value[summary_df$item == "models_available"],
    nrow(strict_rows),
    nrow(relaxed_rows),
    nrow(cross_pass),
    "Exploratory multivariable response-separability only; limited null-supported signal.",
    "Supplementary figure/table or minor main-panel only.",
    "No validated predictor, no biomarker, no clinical deployment."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(evidence_summary, "03_ML_final_evidence_summary.csv")
write_csv_safe(evidence_summary, "ML_final_evidence_summary.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 4. Manuscript-ready wording
############################################################

log_msg("[STEP 4] Writing manuscript-ready interpretation text...")

strongest <- strict_rows[order(strict_rows$empirical_p), , drop = FALSE]

if (nrow(strongest) > 0) {
  strongest_sentence <- paste0(
    "The strongest null-supported signal was observed for ",
    pretty_model(strongest$model[1]),
    " in ",
    ifelse(
      strongest$analysis[1] == "within_cohort_repeated_CV",
      paste0("within-cohort repeated cross-validation in ", strongest$test_context[1]),
      paste0("cross-cohort transfer from ", strongest$train_context[1], " to ", strongest$test_context[1])
    ),
    " using ",
    pretty_metric(strongest$metric[1]),
    " (observed = ",
    round(strongest$observed[1], 3),
    ", null mean = ",
    round(strongest$null_mean[1], 3),
    ", empirical P = ",
    signif(strongest$empirical_p[1], 3),
    ")."
  )
} else {
  strongest_sentence <- "No ML metric exceeded the strict empirical permutation threshold."
}

manuscript_text <- c(
  "Suggested Results wording:",
  "",
  paste(
    "To avoid over-interpreting response classification in small public cohorts,",
    "we re-evaluated the response analysis using label-permutation null testing and bootstrap uncertainty estimation.",
    "Non-response was treated as the positive class, and eight ferroptosis/redox-derived features were evaluated using logistic regression, elastic net, and XGBoost models."
  ),
  "",
  strongest_sentence,
  "",
  paste(
    "However, cross-cohort transfer did not show robust separation from the training-label permutation null.",
    "Therefore, these results are interpreted as exploratory evidence for limited multivariable response-separability rather than as a validated predictive model."
  ),
  "",
  "Suggested Discussion wording:",
  "",
  paste(
    "The response-cohort analyses should be viewed as hypothesis-generating.",
    "Although selected model/metric combinations exceeded a relaxed or strict permutation threshold,",
    "the lack of robust cross-cohort transfer argues against clinical biomarker claims.",
    "Accordingly, the response modeling layer was used only to prioritize distributed ferroptosis/redox features for future validation."
  ),
  "",
  "Forbidden wording:",
  "",
  "- predicts imatinib response",
  "- validated classifier",
  "- clinically useful biomarker",
  "- response biomarker signature",
  "- deployment-ready model"
)

writeLines(
  manuscript_text,
  file.path(OUT_DIR, "04_ML_manuscript_interpretation_text.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "04_ML_manuscript_interpretation_text.txt")))

############################################################
# 5. Compact plots
############################################################

log_msg("[STEP 5] Making compact ML robustness plots...")

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  
  plot_decision <- decision2[
    decision2$metric %in% c("auroc", "auprc_average_precision", "balanced_accuracy"),
    ,
    drop = FALSE
  ]
  
  plot_decision$metric_label <- factor(
    pretty_metric(plot_decision$metric),
    levels = c("AUROC", "AUPRC", "Balanced accuracy")
  )
  
  plot_decision$model_label <- factor(
    pretty_model(plot_decision$model),
    levels = c("Logistic regression", "Elastic net", "XGBoost")
  )
  
  plot_decision$analysis_label <- factor(
    plot_decision$analysis_label,
    levels = unique(plot_decision$analysis_label)
  )
  
  p1 <- ggplot(
    plot_decision,
    aes(x = null_mean, y = observed)
  ) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
    geom_point(aes(shape = evidence_tier), size = 2.6) +
    facet_grid(metric_label ~ model_label) +
    theme_bw(base_size = 10) +
    labs(
      title = "ML robustness summary",
      subtitle = "Observed performance versus label-permutation null mean",
      x = "Permutation-null mean",
      y = "Observed metric",
      shape = "Evidence tier"
    ) +
    theme(
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )
  
  save_dual_plot(p1, "ML_robustness_observed_vs_null_compact", width = 9.5, height = 7)
  
  pass_plot <- plot_decision
  pass_plot$context <- ifelse(
    pass_plot$analysis == "within_cohort_repeated_CV",
    paste0("Within: ", pass_plot$test_context),
    paste0("Cross: ", pass_plot$train_context, " to ", pass_plot$test_context)
  )
  
  pass_plot$context <- gsub("GSE14671 to GSE2535", "GSE14671 -> GSE2535", pass_plot$context)
  pass_plot$context <- gsub("GSE2535 to GSE14671", "GSE2535 -> GSE14671", pass_plot$context)
  
  p2 <- ggplot(
    pass_plot,
    aes(x = context, y = -log10(empirical_p))
  ) +
    geom_hline(yintercept = -log10(0.10), linetype = "dotted") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    geom_point(aes(shape = evidence_tier), size = 2.4) +
    facet_grid(metric_label ~ model_label) +
    theme_bw(base_size = 9) +
    labs(
      title = "Permutation support for exploratory ML metrics",
      subtitle = "Dotted line: empirical P=0.10; dashed line: empirical P=0.05",
      x = NULL,
      y = "-log10 empirical P",
      shape = "Evidence tier"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold"),
      legend.position = "bottom"
    )
  
  save_dual_plot(p2, "ML_robustness_empirical_p_compact", width = 11, height = 7)
}

############################################################
# 6. Final report
############################################################

log_msg("[STEP 6] Writing final package decision report...")

report_lines <- c(
  "RESPONSE ML FINAL ROBUSTNESS PACKAGE REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Final decision",
  "   - ML should be kept only as exploratory evidence.",
  "   - Preferred location: Supplementary Figure/Table or one minor main-text panel.",
  "   - Cross-cohort transfer did not show robust permutation-supported performance.",
  "",
  "2) Strongest signal",
  paste0("   - ", strongest_sentence),
  "",
  "3) Manuscript claim boundary",
  "   - Allowed: limited exploratory multivariable response-separability.",
  "   - Allowed: null-tested model performance with bootstrap uncertainty.",
  "   - Forbidden: validated predictor.",
  "   - Forbidden: clinical biomarker.",
  "   - Forbidden: response prediction claim.",
  "",
  "4) Files to send back",
  "   - Full console output",
  "   - 03_ML_final_evidence_summary.csv",
  "   - 04_ML_manuscript_interpretation_text.txt",
  "   - 01_ML_robustness_compact_decision_table.csv",
  "   - 02_ML_observed_metrics_with_bootstrap_CI.csv",
  "   - PNG previews from results/manuscript_figures/ML_robustness_final/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "05_next_step_ML_final_package_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "05_next_step_ML_final_package_decision.txt")))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

############################################################
# Final console
############################################################

log_msg(make_line("-"))
log_msg("RESPONSE ML FINAL PACKAGE COMPLETE")
log_msg("Strict supported rows: ", nrow(strict_rows))
log_msg("Relaxed-only supported rows: ", nrow(relaxed_rows))
log_msg("Cross-cohort supported rows: ", nrow(cross_pass))
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "03_ML_final_evidence_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "04_ML_manuscript_interpretation_text.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "05_next_step_ML_final_package_decision.txt"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "01_ML_robustness_compact_decision_table.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "02_ML_observed_metrics_with_bootstrap_CI.csv"), "\n", sep = "")
cat("6) PNG previews from: ", FIG_OUT_DIR, "\n\n", sep = "")