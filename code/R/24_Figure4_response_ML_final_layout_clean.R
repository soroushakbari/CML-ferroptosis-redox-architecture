############################################################
# 24_Figure4_response_ML_final_layout_v2_clean.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Clean final Figure 4 after first layout was too cluttered.
#
# Main Figure 4:
#   A) Univariable CFVI-related score in response cohorts.
#   B) Compact ML permutation/null support heatmap for AUROC/AUPRC only.
#
# Supplement:
#   - Bootstrap CI metrics
#   - AUPRC lift/prevalence metrics
#   - Full ML robustness tables
#
# Guardrails:
#   - No clinical prediction claim.
#   - No validated biomarker claim.
#   - ML remains exploratory.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

ML_ROBUST_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_robustness"
)

ML_FINAL_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_final_package"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure4_response_ML_final_layout_v2_clean"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure4_response_ML_final_v2_clean"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure4_response_ML_final_v2_clean"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

############################################################
# Helpers
############################################################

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

safe_read_csv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop_clear(paste0("Missing input:\n", path))
    return(NULL)
  }
  
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

find_col <- function(df, patterns, required = TRUE, label = "column") {
  cn <- colnames(df)
  
  for (pat in patterns) {
    hit <- cn[grepl(pat, cn, ignore.case = TRUE)]
    if (length(hit) > 0) return(hit[1])
  }
  
  if (required) {
    stop_clear(paste0(
      "Could not detect ", label, ". Available columns:\n",
      paste(cn, collapse = ", ")
    ))
  }
  
  NA_character_
}

find_numeric_col <- function(df, patterns, required = TRUE, label = "numeric column") {
  cn <- colnames(df)
  
  for (pat in patterns) {
    hit <- cn[grepl(pat, cn, ignore.case = TRUE)]
    hit <- hit[vapply(df[hit], is.numeric, logical(1))]
    if (length(hit) > 0) return(hit[1])
  }
  
  if (required) {
    stop_clear(paste0(
      "Could not detect ", label, ". Available columns:\n",
      paste(cn, collapse = ", ")
    ))
  }
  
  NA_character_
}

pretty_model <- function(x) {
  y <- as.character(x)
  y <- gsub("_", " ", y)
  y <- gsub("logit", "Logit", y, ignore.case = TRUE)
  y <- gsub("logistic regression", "Logit", y, ignore.case = TRUE)
  y <- gsub("elastic net", "Elastic net", y, ignore.case = TRUE)
  y <- gsub("xgboost", "XGBoost", y, ignore.case = TRUE)
  y
}

metric_group <- function(x) {
  y <- tolower(as.character(x))
  
  out <- rep(NA_character_, length(y))
  
  out[grepl("auroc|roc_auc|roc auc|auc_roc", y)] <- "AUROC"
  
  out[
    grepl("auprc|pr_auc|pr auc|average_precision|average precision", y) &
      !grepl("lift|prevalence|baseline", y)
  ] <- "AUPRC"
  
  out
}

clean_response_label <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    return(ifelse(as.numeric(x) == 1, "Non-responder", "Responder"))
  }
  
  y <- as.character(x)
  yl <- tolower(y)
  
  out <- rep(NA_character_, length(y))
  out[grepl("non|fail|failure|resist|nr|poor", yl)] <- "Non-responder"
  out[grepl("resp|optimal|sensitive|mcy|ccyr|r$", yl) & is.na(out)] <- "Responder"
  
  out[yl %in% c("1", "true", "positive") & is.na(out)] <- "Non-responder"
  out[yl %in% c("0", "false", "negative") & is.na(out)] <- "Responder"
  
  out[is.na(out) & y != ""] <- y[is.na(out) & y != ""]
  
  out
}

safe_wilcox <- function(x, g) {
  keep <- !is.na(x) & !is.na(g)
  x <- as.numeric(x[keep])
  g <- as.character(g[keep])
  
  if (length(unique(g)) != 2) return(NA_real_)
  if (min(table(g)) < 2) return(NA_real_)
  
  tryCatch(
    stats::wilcox.test(x ~ factor(g), exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

format_p <- function(p) {
  ifelse(
    is.na(p),
    "P = NA",
    ifelse(p < 0.001, "P < 0.001", paste0("P = ", formatC(p, format = "f", digits = 3)))
  )
}

format_metric_value <- function(x) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = 2))
}

format_empirical_p <- function(p) {
  ifelse(
    is.na(p),
    "",
    ifelse(p < 0.001, "p<0.001", paste0("p=", formatC(p, format = "f", digits = 2)))
  )
}

save_dual_plot <- function(plot_obj, stem, width = 9, height = 6) {
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = 360)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height, device = cairo_pdf)
  
  log_msg("[WRITE] plot: ", rel_path_safe(png_path))
  log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  
  invisible(TRUE)
}

############################################################
# Logging
############################################################

LOG_FILE <- file.path(OUT_DIR, "99_Figure4_v2_clean_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

############################################################
# Start
############################################################

log_msg(make_line("="))
log_msg("FIGURE 4 V2 CLEAN: RESPONSE RELEVANCE + ML ROBUSTNESS")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("ML_ROBUST_DIR: ", ML_ROBUST_DIR)
log_msg("ML_FINAL_DIR: ", ML_FINAL_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Package checks
############################################################

required_pkgs <- c("ggplot2")

pkg_status <- data.frame(
  package = required_pkgs,
  available = vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE),
  stringsAsFactors = FALSE
)

write_csv_safe(pkg_status, "00_package_status.csv")

if (!all(pkg_status$available)) {
  stop_clear("ggplot2 is required.")
}

has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
has_cowplot <- requireNamespace("cowplot", quietly = TRUE)

log_msg("[INFO] patchwork available: ", has_patchwork)
log_msg("[INFO] cowplot available: ", has_cowplot)

library(ggplot2)

############################################################
# Step 1. Load inputs
############################################################

log_msg("[STEP 1] Loading ML inputs...")

feature_matrix <- safe_read_csv(file.path(ML_ROBUST_DIR, "02_locked_ML_feature_matrix.csv"))

compact_decision <- safe_read_csv(file.path(
  ML_FINAL_DIR,
  "01_ML_robustness_compact_decision_table.csv"
))

observed_ci <- safe_read_csv(file.path(
  ML_FINAL_DIR,
  "02_ML_observed_metrics_with_bootstrap_CI.csv"
), required = FALSE)

final_summary <- safe_read_csv(file.path(
  ML_FINAL_DIR,
  "03_ML_final_evidence_summary.csv"
), required = FALSE)

log_msg("[INFO] feature_matrix rows: ", nrow(feature_matrix))
log_msg("[INFO] compact_decision rows: ", nrow(compact_decision))
log_msg("[INFO] observed_ci rows: ", ifelse(is.null(observed_ci), 0, nrow(observed_ci)))

############################################################
# Step 2. Panel A
############################################################

log_msg("[STEP 2] Building Panel A: univariable CFVI response...")

cohort_col <- find_col(feature_matrix, c("^cohort$", "dataset", "gse"), TRUE, "cohort column")

response_col <- find_col(
  feature_matrix,
  c("response_label", "response_class", "response_status", "responder", "response", "outcome", "label"),
  TRUE,
  "response label column"
)

cfvi_col <- find_numeric_col(
  feature_matrix,
  c("^CFVI_v1_75$", "CFVI.*v1", "CFVI_like", "^CFVI", "cfvi"),
  TRUE,
  "CFVI score column"
)

sample_col <- find_col(
  feature_matrix,
  c("sample_id", "sample", "gsm", "geo_accession", "id"),
  FALSE,
  "sample column"
)

if (is.na(sample_col)) {
  feature_matrix$sample_id_auto <- paste0("sample_", seq_len(nrow(feature_matrix)))
  sample_col <- "sample_id_auto"
}

resp_plot <- data.frame(
  cohort = as.character(feature_matrix[[cohort_col]]),
  sample_id = as.character(feature_matrix[[sample_col]]),
  response_group = clean_response_label(feature_matrix[[response_col]]),
  cfvi_score = as.numeric(feature_matrix[[cfvi_col]]),
  stringsAsFactors = FALSE
)

resp_plot <- resp_plot[
  !is.na(resp_plot$cohort) &
    !is.na(resp_plot$response_group) &
    !is.na(resp_plot$cfvi_score),
  ,
  drop = FALSE
]

resp_plot$response_group <- factor(
  resp_plot$response_group,
  levels = c("Responder", "Non-responder")
)

resp_plot <- resp_plot[!is.na(resp_plot$response_group), , drop = FALSE]

wilcox_rows <- lapply(split(resp_plot, resp_plot$cohort), function(d) {
  data.frame(
    cohort = unique(d$cohort)[1],
    n_responder = sum(d$response_group == "Responder", na.rm = TRUE),
    n_nonresponder = sum(d$response_group == "Non-responder", na.rm = TRUE),
    wilcoxon_p = safe_wilcox(d$cfvi_score, d$response_group),
    stringsAsFactors = FALSE
  )
})

wilcox_df <- do.call(rbind, wilcox_rows)
wilcox_df$p_label <- format_p(wilcox_df$wilcoxon_p)

write_csv_safe(resp_plot, "01_Figure4A_CFVI_response_plot_data.csv")
write_csv_safe(wilcox_df, "02_Figure4A_CFVI_response_wilcoxon.csv")
write_csv_safe(resp_plot, "Figure4A_CFVI_response_plot_data.csv", out_dir = TABLE_DIR)
write_csv_safe(wilcox_df, "Figure4A_CFVI_response_wilcoxon.csv", out_dir = TABLE_DIR)

p_a <- ggplot(
  resp_plot,
  aes(x = response_group, y = cfvi_score)
) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.35, fill = "white") +
  geom_point(
    position = position_jitter(width = 0.10, height = 0),
    size = 1.7,
    alpha = 0.78,
    color = "grey20"
  ) +
  facet_wrap(~ cohort, scales = "free_y") +
  geom_text(
    data = wilcox_df,
    aes(x = 1.5, y = Inf, label = p_label),
    inherit.aes = FALSE,
    vjust = 1.35,
    size = 3.0
  ) +
  theme_bw(base_size = 10) +
  labs(
    title = "a  CFVI alone is not a robust baseline response biomarker",
    subtitle = "Baseline response cohorts; non-response is the ML positive class",
    x = NULL,
    y = "CFVI-related score"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8),
    axis.text.x = element_text(angle = 25, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 8.5),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_a, "Figure4A_v2_CFVI_univariable_response", width = 6.8, height = 4.5)

############################################################
# Step 3. Panel B compact heatmap
############################################################

log_msg("[STEP 3] Building Panel B: compact ML null-support heatmap...")

model_col <- find_col(compact_decision, c("^model$", "model"), TRUE, "model column")
metric_col <- find_col(compact_decision, c("^metric$", "metric"), TRUE, "metric column")

p_col <- find_numeric_col(
  compact_decision,
  c("empirical.*p", "permutation.*p", "perm.*p", "null.*p", "^p_value$", "^p$"),
  FALSE,
  "empirical/null p-value column"
)

observed_col <- find_numeric_col(
  compact_decision,
  c("observed", "metric_value", "estimate", "performance"),
  FALSE,
  "observed metric column"
)

support_col <- find_col(
  compact_decision,
  c("support", "decision", "gate", "tier", "status"),
  FALSE,
  "support/decision column"
)

setting_col <- find_col(
  compact_decision,
  c("setting", "analysis", "evaluation", "validation", "design", "scope", "transfer", "direction", "train.*test", "cohort_pair", "comparison"),
  FALSE,
  "setting column"
)

cohort_col_decision <- find_col(
  compact_decision,
  c("^cohort$", "dataset", "test_cohort", "train_cohort"),
  FALSE,
  "cohort column in compact decision"
)

if (is.na(setting_col)) {
  if (!is.na(cohort_col_decision)) {
    compact_decision$setting_auto <- as.character(compact_decision[[cohort_col_decision]])
  } else {
    compact_decision$setting_auto <- "ML robustness"
  }
  setting_col <- "setting_auto"
}

ml_plot <- compact_decision

ml_plot$model_label <- pretty_model(ml_plot[[model_col]])
ml_plot$metric_group <- metric_group(ml_plot[[metric_col]])
ml_plot$setting_label <- as.character(ml_plot[[setting_col]])

ml_plot <- ml_plot[
  !is.na(ml_plot$metric_group) &
    ml_plot$metric_group %in% c("AUROC", "AUPRC"),
  ,
  drop = FALSE
]

if (nrow(ml_plot) == 0) {
  stop_clear("No AUROC/AUPRC rows remained for ML heatmap.")
}

ml_plot$model_metric <- paste(ml_plot$model_label, ml_plot$metric_group, sep = " | ")

if (!is.na(p_col)) {
  ml_plot$empirical_p <- as.numeric(ml_plot[[p_col]])
} else {
  ml_plot$empirical_p <- NA_real_
}

if (!is.na(observed_col)) {
  ml_plot$observed_metric <- as.numeric(ml_plot[[observed_col]])
} else {
  ml_plot$observed_metric <- NA_real_
}

if (!is.na(support_col)) {
  ml_plot$support_raw <- as.character(ml_plot[[support_col]])
} else {
  ml_plot$support_raw <- ""
}

ml_plot$support_clean <- "Not supported"

ml_plot$support_clean[
  grepl("strict|strong|pass.*0.05|p<=0.05|p ≤ 0.05", ml_plot$support_raw, ignore.case = TRUE) |
    (!is.na(ml_plot$empirical_p) & ml_plot$empirical_p <= 0.05)
] <- "Strict null pass"

ml_plot$support_clean[
  ml_plot$support_clean != "Strict null pass" &
    (
      grepl("relaxed|nominal|pass.*0.10|p<=0.10|p ≤ 0.10", ml_plot$support_raw, ignore.case = TRUE) |
        (!is.na(ml_plot$empirical_p) & ml_plot$empirical_p <= 0.10)
    )
] <- "Relaxed only"

ml_plot$support_clean <- factor(
  ml_plot$support_clean,
  levels = c("Strict null pass", "Relaxed only", "Not supported")
)

ml_plot$label_text <- ifelse(
  !is.na(ml_plot$empirical_p),
  format_empirical_p(ml_plot$empirical_p),
  ""
)

# Make labels shorter and ordered.
ml_plot$setting_label <- gsub("_", " ", ml_plot$setting_label)
ml_plot$setting_label <- gsub("GSE14671 -> GSE2535", "GSE14671→GSE2535", ml_plot$setting_label, fixed = TRUE)
ml_plot$setting_label <- gsub("GSE2535 -> GSE14671", "GSE2535→GSE14671", ml_plot$setting_label, fixed = TRUE)

setting_levels <- unique(ml_plot$setting_label)
setting_levels <- setting_levels[order(grepl("Cross", setting_levels, ignore.case = TRUE), setting_levels)]

model_metric_levels <- c(
  "Logit | AUROC", "Logit | AUPRC",
  "Elastic net | AUROC", "Elastic net | AUPRC",
  "XGBoost | AUROC", "XGBoost | AUPRC"
)

model_metric_levels <- model_metric_levels[model_metric_levels %in% unique(ml_plot$model_metric)]

ml_plot$setting_label <- factor(ml_plot$setting_label, levels = setting_levels)
ml_plot$model_metric <- factor(ml_plot$model_metric, levels = rev(model_metric_levels))

write_csv_safe(ml_plot, "03_Figure4B_compact_ML_null_support_heatmap_data.csv")
write_csv_safe(ml_plot, "Figure4B_compact_ML_null_support_heatmap_data.csv", out_dir = TABLE_DIR)

support_colors <- c(
  "Strict null pass" = "#2C7FB8",
  "Relaxed only" = "#F0B35A",
  "Not supported" = "#F3F3F3"
)

p_b <- ggplot(
  ml_plot,
  aes(x = setting_label, y = model_metric, fill = support_clean)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(aes(label = label_text), size = 2.4, color = "grey15") +
  scale_fill_manual(values = support_colors, drop = FALSE, name = "Permutation/null support") +
  theme_bw(base_size = 10) +
  labs(
    title = "b  ML support remains limited after permutation testing",
    subtitle = "AUROC/AUPRC only; blank labels indicate no empirical null support reported",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 8.8),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.4),
    axis.text.y = element_text(size = 8.4),
    legend.position = "right",
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8),
    panel.grid = element_blank()
  )

save_dual_plot(p_b, "Figure4B_v2_compact_ML_null_support_heatmap", width = 8.3, height = 4.8)

############################################################
# Step 4. Supplementary bootstrap table/plot data
############################################################

log_msg("[STEP 4] Writing supplementary bootstrap/CI data if available...")

if (!is.null(observed_ci) && nrow(observed_ci) > 0) {
  write_csv_safe(observed_ci, "04_Figure4_supp_full_observed_bootstrap_CI_table.csv")
  write_csv_safe(observed_ci, "Figure4_supp_full_observed_bootstrap_CI_table.csv", out_dir = TABLE_DIR)
}

if (!is.null(final_summary) && nrow(final_summary) > 0) {
  write_csv_safe(final_summary, "05_ML_final_evidence_summary_copy.csv")
}

############################################################
# Step 5. Combined Figure 4 v2
############################################################

log_msg("[STEP 5] Building combined Figure 4 v2 layout...")

combined_status <- "not_combined_package_missing"

if (has_patchwork) {
  library(patchwork)
  
  p_combined <- p_a + p_b +
    plot_layout(widths = c(0.85, 1.15)) +
    plot_annotation(
      title = "Figure 4. Bounded response relevance and ML robustness",
      subtitle = "Response-associated signals are exploratory and constrained by permutation/null testing",
      theme = theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
      )
    )
  
  save_dual_plot(p_combined, "Figure4_final_main_v2", width = 13.0, height = 5.7)
  combined_status <- "combined_with_patchwork"
  
} else if (has_cowplot) {
  library(cowplot)
  
  p_combined <- cowplot::plot_grid(
    p_a,
    p_b,
    ncol = 2,
    rel_widths = c(0.85, 1.15),
    align = "h"
  )
  
  save_dual_plot(p_combined, "Figure4_final_main_v2", width = 13.0, height = 5.7)
  combined_status <- "combined_with_cowplot"
  
} else {
  log_msg("[WARN] Neither patchwork nor cowplot available. Individual panels only.")
}

############################################################
# Step 6. Caption and decision
############################################################

log_msg("[STEP 6] Writing Figure 4 v2 caption and decision report...")

caption <- c(
  "Figure 4. Bounded response relevance and machine-learning robustness.",
  "",
  "(a) Baseline CFVI-related scores in the response cohorts GSE14671 and GSE2535, stratified by responder/non-responder status. Wilcoxon P values are shown within each cohort. CFVI alone did not provide robust univariable response separation.",
  "",
  "(b) Compact AUROC/AUPRC summary of ML robustness after label-permutation testing. Non-response was treated as the positive class. Tile color indicates strict, relaxed, or absent support against the permutation/null distribution. ML results are exploratory and intended for feature prioritization rather than clinical prediction.",
  "",
  "Full bootstrap confidence intervals, PR-AUC/prevalence-derived quantities, and extended model diagnostics are reported in supplementary tables/figures."
)

writeLines(
  caption,
  file.path(OUT_DIR, "06_Figure4_v2_caption_draft.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "06_Figure4_v2_caption_draft.txt")))

n_strict <- sum(ml_plot$support_clean == "Strict null pass", na.rm = TRUE)
n_relaxed <- sum(ml_plot$support_clean == "Relaxed only", na.rm = TRUE)
n_not <- sum(ml_plot$support_clean == "Not supported", na.rm = TRUE)

decision <- data.frame(
  item = c(
    "feature_matrix_rows",
    "compact_decision_rows",
    "ML_heatmap_rows_AUROC_AUPRC_only",
    "strict_null_pass_rows",
    "relaxed_only_rows",
    "not_supported_rows",
    "main_figure_panels",
    "supplementary_material",
    "combined_figure_status",
    "claim_boundary",
    "next_step"
  ),
  value = c(
    nrow(feature_matrix),
    nrow(compact_decision),
    nrow(ml_plot),
    n_strict,
    n_relaxed,
    n_not,
    "A CFVI univariable response; B compact AUROC/AUPRC permutation/null support heatmap",
    "Bootstrap CI and AUPRC lift/prevalence-derived metrics moved to supplement",
    combined_status,
    "Exploratory response relevance only; no clinical prediction, no validated biomarker.",
    "Inspect Figure4_final_main_v2.png. If visually acceptable, lock Figure 4."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision, "07_Figure4_v2_final_layout_decision.csv")
write_csv_safe(decision, "Figure4_v2_final_layout_decision.csv", out_dir = TABLE_DIR)

report_lines <- c(
  "FIGURE 4 V2 CLEAN FINAL LAYOUT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Why v2 was needed",
  "   - v1 Panel B lost many rows due to missing empirical P values.",
  "   - v1 Panel C was too cluttered for a main figure.",
  "   - v2 uses a cleaner AUROC/AUPRC-only support heatmap.",
  "",
  "2) Main Figure 4",
  "   - A: CFVI-related score by response group.",
  "   - B: Compact ML null/permutation support heatmap.",
  "",
  "3) Supplement",
  "   - Bootstrap CI table.",
  "   - AUPRC lift over prevalence.",
  "   - Extended ML robustness diagnostics.",
  "",
  "4) Claim boundary",
  "   - Allowed: exploratory response relevance.",
  "   - Allowed: limited multivariable separability / feature prioritization.",
  "   - Forbidden: clinical prediction.",
  "   - Forbidden: validated biomarker.",
  "",
  "5) Send back only",
  "   - Console output",
  "   - Figure4_final_main_v2.png preview",
  "   - 07_Figure4_v2_final_layout_decision.csv only if something looks wrong",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "08_next_step_Figure4_v2_final_layout_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "08_next_step_Figure4_v2_final_layout_decision.txt")))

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
log_msg("FIGURE 4 V2 CLEAN FINAL LAYOUT COMPLETE")
log_msg("Combined status: ", combined_status)
log_msg("AUROC/AUPRC heatmap rows: ", nrow(ml_plot))
log_msg("Strict null pass rows: ", n_strict)
log_msg("Relaxed-only rows: ", n_relaxed)
log_msg("Not-supported rows: ", n_not)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) PNG preview: ", file.path(FIG_DIR, "Figure4_final_main_v2.png"), "\n", sep = "")
cat("3) If something looks wrong, also send: ", file.path(OUT_DIR, "07_Figure4_v2_final_layout_decision.csv"), "\n\n", sep = "")