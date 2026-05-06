############################################################
# 10_GSE236233_Figure3_data_package.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build Figure 3 data package and draft panels for the
#   GSE236233 single-cell-derived pseudo-bulk layer.
#
# Figure 3 intended message:
#   Single-cell-derived pseudo-bulk analysis identifies a
#   paired primitive/fraction-level ferroptosis-redox architecture
#   in CML, with exploratory overlay onto published response groups.
#
# Main claim allowed:
#   Cell-state/fraction architecture.
#
# Response claim allowed:
#   Exploratory/hypothesis-generating overlay only.
#
# Forbidden:
#   - no response prediction
#   - no validated biomarker
#   - no per-cell p-values
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. Paths
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

CLEAN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_clean_scores_cellstate"
)

RESP_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_response_overlay"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_Figure3_package"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure3_GSE236233_pilot"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "single_cell",
  "GSE236233_Figure3"
)

SCORES_CSV <- file.path(CLEAN_DIR, "05_clean_pseudobulk_scores_by_sample.csv")
PAIRED_SCORE_CSV <- file.path(CLEAN_DIR, "06_clean_paired_score_comparisons.csv")
STATE_COUNTS_CSV <- file.path(CLEAN_DIR, "09_transferred_label_counts_by_sample.csv")
STATE_PAIR_CSV <- file.path(CLEAN_DIR, "11_paired_transferred_label_proportion_comparisons.csv")
BAPOS_SAMPLE_CSV <- file.path(CLEAN_DIR, "12_primitive_BApos_like_proportion_by_sample.csv")
BAPOS_PAIR_CSV <- file.path(CLEAN_DIR, "13_paired_primitive_BApos_like_comparison.csv")

RESP_MAP_CSV <- file.path(RESP_DIR, "01_locked_published_response_map.csv")
RESP_SCORE_TRENDS_CSV <- file.path(RESP_DIR, "05_fraction_specific_score_response_trends.csv")
RESP_DELTA_TRENDS_CSV <- file.path(RESP_DIR, "07_paired_delta_score_response_trends.csv")
RESP_STATE_TRENDS_CSV <- file.path(RESP_DIR, "09_transferred_label_response_trends.csv")
RESP_BAPOS_TRENDS_CSV <- file.path(RESP_DIR, "11_primitive_BApos_like_response_trends.csv")
RESP_DECISION_CSV <- file.path(RESP_DIR, "17_response_overlay_decision_summary.csv")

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

save_dual_plot <- function(plot_obj, stem, width = 8, height = 5) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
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

if (!requireNamespace("ggplot2", quietly = TRUE) && MAKE_PLOTS) {
  stop_clear("ggplot2 is required for plotting. Install ggplot2 or set MAKE_PLOTS <- FALSE.")
}

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_Figure3_package_console_log.txt")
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
log_msg("GSE236233 FIGURE 3 DATA PACKAGE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg("FIG_DIR: ", FIG_DIR)
log_msg(make_line("-"))

############################################################
# 4. Load inputs
############################################################

log_msg("[STEP 1] Loading clean-score and response-overlay outputs...")

scores <- safe_read_csv(SCORES_CSV)
paired_scores <- safe_read_csv(PAIRED_SCORE_CSV)
state_counts <- safe_read_csv(STATE_COUNTS_CSV)
state_pair <- safe_read_csv(STATE_PAIR_CSV)
bapos_sample <- safe_read_csv(BAPOS_SAMPLE_CSV)
bapos_pair <- safe_read_csv(BAPOS_PAIR_CSV)

response_map <- safe_read_csv(RESP_MAP_CSV)
resp_score_trends <- safe_read_csv(RESP_SCORE_TRENDS_CSV)
resp_delta_trends <- safe_read_csv(RESP_DELTA_TRENDS_CSV)
resp_state_trends <- safe_read_csv(RESP_STATE_TRENDS_CSV)
resp_bapos_trends <- safe_read_csv(RESP_BAPOS_TRENDS_CSV)
resp_decision <- safe_read_csv(RESP_DECISION_CSV)

log_msg("[INFO] scores rows: ", nrow(scores))
log_msg("[INFO] paired score rows: ", nrow(paired_scores))
log_msg("[INFO] state-count rows: ", nrow(state_counts))
log_msg("[INFO] response-map rows: ", nrow(response_map))

############################################################
# 5. Merge response map for figure data
############################################################

log_msg("[STEP 2] Building integrated Figure 3 data tables...")

scores_resp <- merge(
  scores,
  response_map[, c("patient_id", "response_class", "response_ordinal")],
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

scores_resp$response_class <- factor(
  scores_resp$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

score_cols <- CORE_SCORE_ORDER[CORE_SCORE_ORDER %in% colnames(scores_resp)]

score_long <- rbind_fill(lapply(score_cols, function(sc) {
  data.frame(
    sample_tag = scores_resp$sample_tag,
    patient_id = scores_resp$patient_id,
    fraction = scores_resp$fraction,
    response_class = as.character(scores_resp$response_class),
    response_ordinal = scores_resp$response_ordinal,
    score = sc,
    score_label = pretty_score(sc),
    value = as.numeric(scores_resp[[sc]]),
    stringsAsFactors = FALSE
  )
}))

score_long$fraction_label <- ifelse(
  score_long$fraction == "Lin_CD34pos",
  "Lin-/CD34+",
  ifelse(score_long$fraction == "Lin_CD34pos_CD38neg", "Lin-/CD34+/CD38-", score_long$fraction)
)

score_long$score_label <- factor(
  score_long$score_label,
  levels = pretty_score(score_cols)
)

score_long$fraction_label <- factor(
  score_long$fraction_label,
  levels = c("Lin-/CD34+", "Lin-/CD34+/CD38-")
)

write_csv_safe(scores_resp, "01_Figure3_scores_with_response.csv")
write_csv_safe(score_long, "02_Figure3_score_long.csv")

write_csv_safe(scores_resp, "Figure3_scores_with_response.csv", out_dir = TABLE_DIR)
write_csv_safe(score_long, "Figure3_score_long.csv", out_dir = TABLE_DIR)

############################################################
# 6. Fraction score summary and selected score panels
############################################################

log_msg("[STEP 3] Building score-panel summaries...")

fraction_score_summary <- rbind_fill(lapply(score_cols, function(sc) {
  sub <- score_long[score_long$score == sc, , drop = FALSE]
  rows <- list()
  
  for (fr in levels(score_long$fraction_label)) {
    x <- sub$value[sub$fraction_label == fr]
    rows[[length(rows) + 1]] <- data.frame(
      score = sc,
      score_label = pretty_score(sc),
      fraction_label = fr,
      n_samples = sum(!is.na(x)),
      mean = ifelse(sum(!is.na(x)) > 0, mean(x, na.rm = TRUE), NA_real_),
      median = ifelse(sum(!is.na(x)) > 0, stats::median(x, na.rm = TRUE), NA_real_),
      sd = ifelse(sum(!is.na(x)) > 1, stats::sd(x, na.rm = TRUE), NA_real_),
      stringsAsFactors = FALSE
    )
  }
  
  rbind_fill(rows)
}))

write_csv_safe(fraction_score_summary, "03_Figure3_fraction_score_summary.csv")
write_csv_safe(fraction_score_summary, "Figure3_fraction_score_summary.csv", out_dir = TABLE_DIR)

paired_scores_fig <- paired_scores[
  paired_scores$score %in% score_cols,
  ,
  drop = FALSE
]

paired_scores_fig$score_label <- pretty_score(paired_scores_fig$score)

paired_scores_fig <- paired_scores_fig[order(
  match(paired_scores_fig$score, score_cols)
), ]

write_csv_safe(paired_scores_fig, "04_Figure3_paired_score_statistics.csv")
write_csv_safe(paired_scores_fig, "Figure3_paired_score_statistics.csv", out_dir = TABLE_DIR)

############################################################
# 7. Cell-state composition tables
############################################################

log_msg("[STEP 4] Building cell-state composition summaries...")

state_counts_resp <- merge(
  state_counts,
  response_map[, c("patient_id", "response_class", "response_ordinal")],
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

state_counts_resp$response_class <- factor(
  state_counts_resp$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

state_counts_resp$fraction_label <- ifelse(
  state_counts_resp$fraction == "Lin_CD34pos",
  "Lin-/CD34+",
  ifelse(state_counts_resp$fraction == "Lin_CD34pos_CD38neg", "Lin-/CD34+/CD38-", state_counts_resp$fraction)
)

state_mean <- stats::aggregate(
  proportion ~ fraction_label + transferred_label,
  data = state_counts_resp,
  FUN = mean
)

state_max <- stats::aggregate(
  proportion ~ transferred_label,
  data = state_mean,
  FUN = max
)

state_keep <- state_max$transferred_label[state_max$proportion >= 0.03]

state_mean_plot <- state_mean[state_mean$transferred_label %in% state_keep, , drop = FALSE]

state_pair_fig <- state_pair[state_pair$transferred_label %in% state_keep, , drop = FALSE]

write_csv_safe(state_counts_resp, "05_Figure3_state_counts_with_response.csv")
write_csv_safe(state_mean_plot, "06_Figure3_state_mean_heatmap_data.csv")
write_csv_safe(state_pair_fig, "07_Figure3_paired_state_proportion_statistics.csv")

write_csv_safe(state_counts_resp, "Figure3_state_counts_with_response.csv", out_dir = TABLE_DIR)
write_csv_safe(state_mean_plot, "Figure3_state_mean_heatmap_data.csv", out_dir = TABLE_DIR)
write_csv_safe(state_pair_fig, "Figure3_paired_state_proportion_statistics.csv", out_dir = TABLE_DIR)

############################################################
# 8. BApos response-overlay data
############################################################

log_msg("[STEP 5] Building BApos-like response-overlay table...")

bapos_resp <- merge(
  bapos_sample,
  response_map[, c("patient_id", "response_class", "response_ordinal")],
  by = "patient_id",
  all.x = TRUE,
  sort = FALSE
)

bapos_resp$response_class <- factor(
  bapos_resp$response_class,
  levels = c("Optimal", "Warning", "Failure"),
  ordered = TRUE
)

bapos_resp$fraction_label <- ifelse(
  bapos_resp$fraction == "Lin_CD34pos",
  "Lin-/CD34+",
  ifelse(bapos_resp$fraction == "Lin_CD34pos_CD38neg", "Lin-/CD34+/CD38-", bapos_resp$fraction)
)

write_csv_safe(bapos_resp, "08_Figure3_BApos_like_with_response.csv")
write_csv_safe(resp_bapos_trends, "09_Figure3_BApos_like_response_trends.csv")

write_csv_safe(bapos_resp, "Figure3_BApos_like_with_response.csv", out_dir = TABLE_DIR)
write_csv_safe(resp_bapos_trends, "Figure3_BApos_like_response_trends.csv", out_dir = TABLE_DIR)

############################################################
# 9. Response-overlay curated table
############################################################

log_msg("[STEP 6] Building curated response-overlay ranking table...")

score_resp_hits <- resp_score_trends[
  !is.na(resp_score_trends$spearman_rho_vs_worse_response) &
    abs(resp_score_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(resp_score_trends$spearman_p) &
    resp_score_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

delta_resp_hits <- resp_delta_trends[
  !is.na(resp_delta_trends$spearman_rho_delta_vs_worse_response) &
    abs(resp_delta_trends$spearman_rho_delta_vs_worse_response) >= 0.5 &
    !is.na(resp_delta_trends$spearman_p) &
    resp_delta_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

state_resp_hits <- resp_state_trends[
  !is.na(resp_state_trends$spearman_rho_vs_worse_response) &
    abs(resp_state_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(resp_state_trends$spearman_p) &
    resp_state_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

bapos_resp_hits <- resp_bapos_trends[
  !is.na(resp_bapos_trends$spearman_rho_vs_worse_response) &
    abs(resp_bapos_trends$spearman_rho_vs_worse_response) >= 0.5 &
    !is.na(resp_bapos_trends$spearman_p) &
    resp_bapos_trends$spearman_p <= 0.2,
  ,
  drop = FALSE
]

curated_hits <- rbind_fill(list(
  if (nrow(score_resp_hits) > 0) {
    data.frame(
      source = "fraction_specific_score",
      feature = score_resp_hits$score,
      fraction = score_resp_hits$fraction,
      rho = score_resp_hits$spearman_rho_vs_worse_response,
      p = score_resp_hits$spearman_p,
      fdr = score_resp_hits$spearman_fdr,
      note = "Exploratory score-response trend",
      stringsAsFactors = FALSE
    )
  },
  if (nrow(delta_resp_hits) > 0) {
    data.frame(
      source = "paired_delta_score",
      feature = delta_resp_hits$score,
      fraction = "38n_minus_34p",
      rho = delta_resp_hits$spearman_rho_delta_vs_worse_response,
      p = delta_resp_hits$spearman_p,
      fdr = delta_resp_hits$spearman_fdr,
      note = "Exploratory paired delta-response trend",
      stringsAsFactors = FALSE
    )
  },
  if (nrow(state_resp_hits) > 0) {
    data.frame(
      source = "transferred_label_proportion",
      feature = state_resp_hits$transferred_label,
      fraction = state_resp_hits$fraction,
      rho = state_resp_hits$spearman_rho_vs_worse_response,
      p = state_resp_hits$spearman_p,
      fdr = state_resp_hits$spearman_fdr,
      note = "Exploratory cell-state proportion-response trend",
      stringsAsFactors = FALSE
    )
  },
  if (nrow(bapos_resp_hits) > 0) {
    data.frame(
      source = "primitive_BApos_like",
      feature = "BApos_like_proportion",
      fraction = bapos_resp_hits$fraction,
      rho = bapos_resp_hits$spearman_rho_vs_worse_response,
      p = bapos_resp_hits$spearman_p,
      fdr = bapos_resp_hits$spearman_fdr,
      note = "Exploratory primitive BApos-like response trend",
      stringsAsFactors = FALSE
    )
  }
))

if (nrow(curated_hits) > 0) {
  curated_hits <- curated_hits[order(abs(curated_hits$rho), decreasing = TRUE), ]
}

write_csv_safe(curated_hits, "10_Figure3_curated_response_overlay_hits.csv")
write_csv_safe(curated_hits, "Figure3_curated_response_overlay_hits.csv", out_dir = TABLE_DIR)

############################################################
# 10. Figure decision table
############################################################

log_msg("[STEP 7] Writing Figure 3 decision table...")

fig_decision <- data.frame(
  panel = c(
    "Figure3A",
    "Figure3B",
    "Figure3C",
    "Figure3D",
    "Figure3E_optional_or_supplement"
  ),
  proposed_content = c(
    "GSE236233 design schematic: 9 CML patients, 17 fractions, paired Lin-/CD34+ vs Lin-/CD34+/CD38- where available",
    "Paired pseudo-bulk ferroptosis/redox module scores across fractions",
    "Transferred cell-state composition heatmap by fraction",
    "Primitive BApos-like proportions across fractions",
    "Exploratory response overlay using published Optimal/Warning/Failure mapping"
  ),
  evidence_strength = c(
    "high_for_dataset_structure",
    "moderate_strong_for_fraction_architecture",
    "supportive_descriptive",
    "supportive_mechanistic",
    "exploratory_only"
  ),
  main_or_supplement = c(
    "main",
    "main",
    "main_or_supplement",
    "main_if_clean",
    "supplement_or_small_main_panel_only_if_visually_coherent"
  ),
  claim_allowed = c(
    "single-cell-derived pseudo-bulk dataset structure",
    "paired fraction-level ferroptosis/redox remodeling",
    "cell-state composition differs by fraction",
    "primitive-enriched state/proportion context",
    "hypothesis-generating response-associated overlay"
  ),
  claim_forbidden = c(
    "none",
    "causal mechanism or definitive LSC validation",
    "per-cell statistical inference",
    "definitive LSC validation",
    "response prediction, validated biomarker, clinical deployment"
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(fig_decision, "11_Figure3_panel_decision_table.csv")
write_csv_safe(fig_decision, "Figure3_panel_decision_table.csv", out_dir = TABLE_DIR)

############################################################
# 11. Plots
############################################################

log_msg("[STEP 8] Making draft Figure 3 plots...")

if (MAKE_PLOTS && requireNamespace("ggplot2", quietly = TRUE)) {
  score_plot_keep <- c(
    "score_CFVI_v1_75",
    "score_Iron_Metabolism_core",
    "score_Antioxidant_GPX4_axis",
    "score_GSH_NADPH_axis",
    "score_Lipid_Peroxidation_core"
  )
  score_plot_keep <- score_plot_keep[score_plot_keep %in% score_long$score]
  
  score_plot_df <- score_long[
    score_long$score %in% score_plot_keep &
      !is.na(score_long$value),
    ,
    drop = FALSE
  ]
  
  score_plot_df$score_label <- factor(
    score_plot_df$score_label,
    levels = pretty_score(score_plot_keep)
  )
  
  if (nrow(score_plot_df) > 0) {
    p_scores <- ggplot2::ggplot(
      score_plot_df,
      ggplot2::aes(x = fraction_label, y = value, group = patient_id)
    ) +
      ggplot2::geom_line(alpha = 0.45) +
      ggplot2::geom_point(size = 2) +
      ggplot2::facet_wrap(~ score_label, scales = "free_y") +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "Figure 3 draft: paired pseudo-bulk ferroptosis/redox scores",
        subtitle = "GSE236233; patient-level paired fractions; no per-cell statistics",
        x = NULL,
        y = "Pseudo-bulk score"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
        strip.text = ggplot2::element_text(face = "bold")
      )
    
    save_dual_plot(p_scores, "Figure3_panel_scores_paired_pseudobulk", width = 11, height = 6.5)
  }
  
  if (nrow(state_mean_plot) > 0) {
    state_mean_plot$fraction_label <- factor(
      state_mean_plot$fraction_label,
      levels = c("Lin-/CD34+", "Lin-/CD34+/CD38-")
    )
    
    p_state <- ggplot2::ggplot(
      state_mean_plot,
      ggplot2::aes(x = fraction_label, y = transferred_label, fill = proportion)
    ) +
      ggplot2::geom_tile() +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "Figure 3 draft: transferred cell-state composition",
        subtitle = "Mean sample-level proportions by fraction",
        x = NULL,
        y = NULL,
        fill = "Mean proportion"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
      )
    
    save_dual_plot(p_state, "Figure3_panel_cell_state_composition_heatmap", width = 7.5, height = 5.5)
  }
  
  if (nrow(bapos_resp) > 0) {
    bapos_resp$fraction_label <- factor(
      bapos_resp$fraction_label,
      levels = c("Lin-/CD34+", "Lin-/CD34+/CD38-")
    )
    
    p_bapos <- ggplot2::ggplot(
      bapos_resp,
      ggplot2::aes(x = fraction_label, y = proportion_bapos_like, group = patient_id)
    ) +
      ggplot2::geom_line(alpha = 0.45) +
      ggplot2::geom_point(size = 2) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "Figure 3 draft: primitive BApos-like proportions",
        subtitle = "Paired patient-level fraction comparison",
        x = NULL,
        y = "BApos-like proportion"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
      )
    
    save_dual_plot(p_bapos, "Figure3_panel_BApos_like_fraction", width = 6.5, height = 5)
  }
  
  # Response overlay: intentionally small / supplement-like.
  if (nrow(bapos_resp) > 0) {
    p_resp <- ggplot2::ggplot(
      bapos_resp,
      ggplot2::aes(x = response_class, y = proportion_bapos_like)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_point(
        ggplot2::aes(shape = fraction_label),
        position = ggplot2::position_jitter(width = 0.08, height = 0),
        size = 2
      ) +
      ggplot2::facet_wrap(~ fraction_label) +
      ggplot2::theme_bw(base_size = 11) +
      ggplot2::labs(
        title = "Exploratory response overlay",
        subtitle = "Published response map; hypothesis-generating only",
        x = "Published response class",
        y = "BApos-like proportion"
      ) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 25, hjust = 1)
      )
    
    save_dual_plot(p_resp, "Figure3_optional_response_overlay_BApos_like", width = 8, height = 5)
  }
}

############################################################
# 12. Summary report
############################################################

log_msg("[STEP 9] Writing package summary...")

response_recommendation <- resp_decision$value[resp_decision$item == "recommendation"]
if (length(response_recommendation) == 0) {
  response_recommendation <- "UNKNOWN"
}

summary_df <- data.frame(
  item = c(
    "scores_rows",
    "patients",
    "samples",
    "fractions",
    "paired_score_rows",
    "state_labels_kept_for_heatmap",
    "curated_response_overlay_hits",
    "response_overlay_recommendation",
    "main_figure_recommendation"
  ),
  value = c(
    nrow(scores_resp),
    length(unique(scores_resp$patient_id)),
    length(unique(scores_resp$sample_tag)),
    length(unique(scores_resp$fraction)),
    nrow(paired_scores_fig),
    length(unique(state_mean_plot$transferred_label)),
    nrow(curated_hits),
    response_recommendation,
    "Build Figure 3 around fraction/cell-state architecture; response overlay as small optional/supplementary panel only."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "12_Figure3_package_summary.csv")

report_lines <- c(
  "GSE236233 FIGURE 3 DATA PACKAGE REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Figure 3 core message",
  "   - Single-cell-derived pseudo-bulk analysis supports a paired primitive/fraction-level ferroptosis-redox architecture in CML.",
  "   - The main evidence is fraction/cell-state architecture, not response prediction.",
  "",
  "2) Response overlay",
  paste0("   - Response overlay recommendation: ", response_recommendation),
  "   - Use only as exploratory/hypothesis-generating overlay.",
  "   - Do not call this predictive, validated, or clinically deployable.",
  "",
  "3) Recommended Figure 3 structure",
  "   - A: Study/fraction design schematic.",
  "   - B: Paired pseudo-bulk redox/module scores.",
  "   - C: Transferred cell-state composition heatmap.",
  "   - D: Primitive BApos-like proportion by fraction.",
  "   - E: Optional small response overlay, or move to supplement.",
  "",
  "4) Outputs",
  paste0("   - Figure tables: ", TABLE_DIR),
  paste0("   - Draft plots: ", FIG_DIR),
  paste0("   - Audit package: ", OUT_DIR),
  "",
  "5) Files to send back",
  "   - Full console output",
  "   - 12_Figure3_package_summary.csv",
  "   - 11_Figure3_panel_decision_table.csv",
  "   - 04_Figure3_paired_score_statistics.csv",
  "   - 07_Figure3_paired_state_proportion_statistics.csv",
  "   - 10_Figure3_curated_response_overlay_hits.csv",
  "   - PNG previews from results/manuscript_figures/Figure3_GSE236233_pilot/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "13_next_step_Figure3_package_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "13_next_step_Figure3_package_decision.txt")))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

############################################################
# 13. Final console
############################################################

log_msg(make_line("-"))
log_msg("FIGURE 3 DATA PACKAGE COMPLETE")
log_msg("Patients: ", length(unique(scores_resp$patient_id)))
log_msg("Samples: ", length(unique(scores_resp$sample_tag)))
log_msg("Fractions: ", length(unique(scores_resp$fraction)))
log_msg("State labels kept for heatmap: ", length(unique(state_mean_plot$transferred_label)))
log_msg("Curated response overlay hits: ", nrow(curated_hits))
log_msg("Figure outputs: ", FIG_DIR)
log_msg("Table outputs: ", TABLE_DIR)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "12_Figure3_package_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "13_next_step_Figure3_package_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "11_Figure3_panel_decision_table.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "04_Figure3_paired_score_statistics.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "07_Figure3_paired_state_proportion_statistics.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "10_Figure3_curated_response_overlay_hits.csv"), "\n", sep = "")
cat("7) PNG previews from: ", FIG_DIR, "\n\n", sep = "")