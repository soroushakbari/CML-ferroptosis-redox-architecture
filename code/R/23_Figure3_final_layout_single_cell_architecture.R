############################################################
# 22_Figure3_final_layout_single_cell_architecture.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build final manuscript-oriented Figure 3 layout from
#   GSE236233 single-cell / fraction-level pseudo-bulk outputs.
#
# Main Figure 3:
#   A) Paired patient-level pseudo-bulk ferroptosis/redox scores
#      between Lin-/CD34+ and Lin-/CD34+/CD38- fractions.
#   B) Paired primitive/BApos-like proportion comparison.
#   C) Transferred cell-state composition heatmap by fraction.
#
# Guardrails:
#   - No per-cell P-values.
#   - No definitive LSC validation claim.
#   - No response-prediction claim from GSE236233.
#   - Response overlay, if available, is supplementary only.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

GSE236233_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "GSE236233_Figure3_package"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure3_final_layout_single_cell_architecture"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure3_final_single_cell_architecture"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure3_final_single_cell_architecture"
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

clean_fraction_label <- function(x) {
  y <- as.character(x)
  
  y[grepl("38", y, ignore.case = TRUE)] <- "Lin-/CD34+/CD38-"
  y[grepl("34", y, ignore.case = TRUE) & !grepl("38", y, ignore.case = TRUE)] <- "Lin-/CD34+"
  
  y <- factor(y, levels = c("Lin-/CD34+", "Lin-/CD34+/CD38-"))
  y
}

pretty_score <- function(x) {
  y <- as.character(x)
  
  y <- gsub("_", " ", y)
  y <- gsub("CFVI like mean score", "CFVI-like mean score", y, ignore.case = TRUE)
  y <- gsub("CFVI like", "CFVI-like", y, ignore.case = TRUE)
  y <- gsub("Iron Metabolism", "Iron metabolism", y, ignore.case = TRUE)
  y <- gsub("Antioxidant GPX4", "GPX4 antioxidant", y, ignore.case = TRUE)
  y <- gsub("GSH NADPH", "GSH/NADPH", y, ignore.case = TRUE)
  y <- gsub("Lipid Peroxidation", "Lipid peroxidation", y, ignore.case = TRUE)
  
  y
}

score_keep_order <- c(
  "CFVI-like mean score",
  "Iron metabolism",
  "GPX4 antioxidant",
  "GSH/NADPH",
  "Lipid peroxidation"
)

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

LOG_FILE <- file.path(OUT_DIR, "99_Figure3_final_layout_console_log.txt")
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
log_msg("FIGURE 3 FINAL LAYOUT: SINGLE-CELL / FRACTION ARCHITECTURE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("GSE236233_DIR: ", GSE236233_DIR)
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

log_msg("[STEP 1] Loading GSE236233 Figure 3 package inputs...")

score_long_path <- file.path(GSE236233_DIR, "02_Figure3_score_long.csv")
paired_stats_path <- file.path(GSE236233_DIR, "04_Figure3_paired_score_statistics.csv")
state_heatmap_path <- file.path(GSE236233_DIR, "06_Figure3_state_mean_heatmap_data.csv")
bapos_path <- file.path(GSE236233_DIR, "08_Figure3_BApos_like_with_response.csv")
response_hits_path <- file.path(GSE236233_DIR, "10_Figure3_curated_response_overlay_hits.csv")

score_long <- safe_read_csv(score_long_path)
paired_stats <- safe_read_csv(paired_stats_path)
state_heatmap <- safe_read_csv(state_heatmap_path)
bapos <- safe_read_csv(bapos_path)

response_hits <- NULL
if (file.exists(response_hits_path)) {
  response_hits <- safe_read_csv(response_hits_path)
}

log_msg("[INFO] score_long rows: ", nrow(score_long))
log_msg("[INFO] paired_stats rows: ", nrow(paired_stats))
log_msg("[INFO] state_heatmap rows: ", nrow(state_heatmap))
log_msg("[INFO] BApos rows: ", nrow(bapos))

############################################################
# Step 2. Detect columns robustly
############################################################

log_msg("[STEP 2] Detecting required columns...")

# score_long columns
score_patient_col <- find_col(score_long, c("^patient", "patient_id", "inferred_patient"), TRUE, "patient column in score_long")
score_fraction_col <- find_col(score_long, c("fraction_label", "^fraction$", "fraction"), TRUE, "fraction column in score_long")
score_name_col <- find_col(score_long, c("score_name", "score_label", "^score$", "feature", "module", "variable"), TRUE, "score-name column in score_long")
score_value_col <- find_col(score_long, c("score_value", "value", "pseudo.*score", "score$"), TRUE, "score-value column in score_long")

# avoid score_name_col == score_value_col if ambiguous
if (score_name_col == score_value_col) {
  numeric_cols <- colnames(score_long)[vapply(score_long, is.numeric, logical(1))]
  candidate_numeric <- setdiff(numeric_cols, c(score_patient_col))
  if (length(candidate_numeric) > 0) {
    score_value_col <- candidate_numeric[1]
  } else {
    stop_clear("Could not separate score name and score value columns in score_long.")
  }
}

# BApos columns
bapos_patient_col <- find_col(bapos, c("^patient", "patient_id", "inferred_patient"), TRUE, "patient column in BApos")
bapos_fraction_col <- find_col(bapos, c("fraction_label", "^fraction$", "fraction"), TRUE, "fraction column in BApos")
bapos_value_col <- find_col(bapos, c("BApos.*proportion", "BAPos.*proportion", "primitive.*proportion", "proportion"), TRUE, "BApos proportion column")

# Heatmap columns
state_fraction_col <- find_col(state_heatmap, c("fraction_label", "^fraction$", "fraction"), TRUE, "fraction column in state heatmap")
state_label_col <- find_col(state_heatmap, c("transferred.*label", "state.*label", "cell.*state", "^label$", "state"), TRUE, "cell-state label column")
state_value_col <- find_col(state_heatmap, c("mean.*proportion", "proportion", "mean"), TRUE, "mean proportion column")

log_msg("[INFO] score columns: patient=", score_patient_col,
        "; fraction=", score_fraction_col,
        "; score_name=", score_name_col,
        "; value=", score_value_col)
log_msg("[INFO] BApos columns: patient=", bapos_patient_col,
        "; fraction=", bapos_fraction_col,
        "; value=", bapos_value_col)
log_msg("[INFO] state heatmap columns: state=", state_label_col,
        "; fraction=", state_fraction_col,
        "; value=", state_value_col)

############################################################
# Step 3. Prepare panel A data
############################################################

log_msg("[STEP 3] Preparing paired score panel data...")

score_plot <- data.frame(
  patient_id = as.character(score_long[[score_patient_col]]),
  fraction_label = clean_fraction_label(score_long[[score_fraction_col]]),
  score_name = pretty_score(score_long[[score_name_col]]),
  score_value = as.numeric(score_long[[score_value_col]]),
  stringsAsFactors = FALSE
)

score_plot <- score_plot[
  !is.na(score_plot$fraction_label) &
    !is.na(score_plot$score_value),
  ,
  drop = FALSE
]

# Keep the most interpretable score subset.
score_plot$score_name <- pretty_score(score_plot$score_name)

score_plot <- score_plot[
  score_plot$score_name %in% score_keep_order,
  ,
  drop = FALSE
]

score_plot$score_name <- factor(score_plot$score_name, levels = score_keep_order)

if (nrow(score_plot) == 0) {
  stop_clear("No usable rows left for paired score panel after filtering score names.")
}

# Keep only paired patients.
pair_count <- aggregate(
  fraction_label ~ patient_id,
  data = unique(score_plot[, c("patient_id", "fraction_label")]),
  FUN = function(x) length(unique(x))
)

paired_patients <- pair_count$patient_id[pair_count$fraction_label >= 2]

score_plot <- score_plot[score_plot$patient_id %in% paired_patients, , drop = FALSE]

log_msg("[INFO] paired patients in score panel: ", length(unique(score_plot$patient_id)))

write_csv_safe(score_plot, "01_Figure3A_paired_score_plot_data.csv")
write_csv_safe(score_plot, "Figure3A_paired_score_plot_data.csv", out_dir = TABLE_DIR)

############################################################
# Step 4. Prepare BApos data
############################################################

log_msg("[STEP 4] Preparing BApos-like proportion panel data...")

bapos_plot <- data.frame(
  patient_id = as.character(bapos[[bapos_patient_col]]),
  fraction_label = clean_fraction_label(bapos[[bapos_fraction_col]]),
  bapos_like_proportion = as.numeric(bapos[[bapos_value_col]]),
  stringsAsFactors = FALSE
)

bapos_plot <- bapos_plot[
  !is.na(bapos_plot$fraction_label) &
    !is.na(bapos_plot$bapos_like_proportion),
  ,
  drop = FALSE
]

pair_count_ba <- aggregate(
  fraction_label ~ patient_id,
  data = unique(bapos_plot[, c("patient_id", "fraction_label")]),
  FUN = function(x) length(unique(x))
)

paired_ba_patients <- pair_count_ba$patient_id[pair_count_ba$fraction_label >= 2]

bapos_plot <- bapos_plot[bapos_plot$patient_id %in% paired_ba_patients, , drop = FALSE]

log_msg("[INFO] paired patients in BApos panel: ", length(unique(bapos_plot$patient_id)))

write_csv_safe(bapos_plot, "02_Figure3B_BApos_plot_data.csv")
write_csv_safe(bapos_plot, "Figure3B_BApos_plot_data.csv", out_dir = TABLE_DIR)

############################################################
# Step 5. Prepare cell-state heatmap data
############################################################

log_msg("[STEP 5] Preparing transferred cell-state composition heatmap data...")

state_plot <- data.frame(
  fraction_label = clean_fraction_label(state_heatmap[[state_fraction_col]]),
  cell_state = as.character(state_heatmap[[state_label_col]]),
  mean_proportion = as.numeric(state_heatmap[[state_value_col]]),
  stringsAsFactors = FALSE
)

state_plot <- state_plot[
  !is.na(state_plot$fraction_label) &
    !is.na(state_plot$cell_state) &
    !is.na(state_plot$mean_proportion),
  ,
  drop = FALSE
]

# Order states by enrichment in CD38- fraction when possible.
wide_state <- reshape(
  state_plot,
  idvar = "cell_state",
  timevar = "fraction_label",
  direction = "wide"
)

col_34 <- grep("Lin-/CD34\\+$", colnames(wide_state), value = TRUE)
col_38 <- grep("CD38", colnames(wide_state), value = TRUE)

if (length(col_34) > 0 && length(col_38) > 0) {
  wide_state$delta_38_minus_34 <- wide_state[[col_38[1]]] - wide_state[[col_34[1]]]
  state_levels <- wide_state$cell_state[order(wide_state$delta_38_minus_34, decreasing = TRUE)]
} else {
  state_levels <- unique(state_plot$cell_state)
}

state_plot$cell_state <- factor(state_plot$cell_state, levels = rev(state_levels))

write_csv_safe(state_plot, "03_Figure3C_cell_state_heatmap_plot_data.csv")
write_csv_safe(state_plot, "Figure3C_cell_state_heatmap_plot_data.csv", out_dir = TABLE_DIR)

############################################################
# Step 6. Plot panel A
############################################################

log_msg("[STEP 6] Making Figure 3A...")

p_a <- ggplot(
  score_plot,
  aes(x = fraction_label, y = score_value, group = patient_id)
) +
  geom_line(color = "grey55", linewidth = 0.45, alpha = 0.85) +
  geom_point(size = 1.9, color = "grey10", alpha = 0.95) +
  facet_wrap(~ score_name, scales = "free_y", ncol = 3) +
  theme_bw(base_size = 10) +
  labs(
    title = "a  Paired fraction-level ferroptosis/redox scores",
    subtitle = "GSE236233 pseudo-bulk scores; patient-paired fractions, no per-cell statistics",
    x = NULL,
    y = "Pseudo-bulk score"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 8.5),
    strip.text = element_text(face = "bold", size = 9),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

save_dual_plot(p_a, "Figure3A_final_paired_ferroptosis_redox_scores", width = 9.2, height = 6.2)

############################################################
# Step 7. Plot panel B
############################################################

log_msg("[STEP 7] Making Figure 3B...")

p_b <- ggplot(
  bapos_plot,
  aes(x = fraction_label, y = bapos_like_proportion, group = patient_id)
) +
  geom_line(color = "grey55", linewidth = 0.55, alpha = 0.85) +
  geom_point(size = 2.1, color = "grey10", alpha = 0.95) +
  theme_bw(base_size = 10) +
  labs(
    title = "b  Primitive BApos-like cell-state enrichment",
    subtitle = "Patient-paired fraction comparison",
    x = NULL,
    y = "BApos-like proportion"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.8),
    axis.text.y = element_text(size = 8.8),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

save_dual_plot(p_b, "Figure3B_final_BApos_like_fraction", width = 5.3, height = 4.7)

############################################################
# Step 8. Plot panel C
############################################################

log_msg("[STEP 8] Making Figure 3C...")

p_c <- ggplot(
  state_plot,
  aes(x = fraction_label, y = cell_state, fill = mean_proportion)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  scale_fill_gradient(
    low = "#F4F8FB",
    high = "#1B4F72",
    name = "Mean\nproportion"
  ) +
  theme_bw(base_size = 10) +
  labs(
    title = "c  Transferred cell-state composition",
    subtitle = "Mean sample-level proportions by fraction",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.8),
    axis.text.y = element_text(size = 8.8),
    panel.grid = element_blank(),
    legend.position = "right"
  )

save_dual_plot(p_c, "Figure3C_final_cell_state_composition_heatmap", width = 5.8, height = 4.7)

############################################################
# Step 9. Optional response overlay supplement
############################################################

log_msg("[STEP 9] Making optional supplementary response-overlay panel if possible...")

response_col <- find_col(bapos, c("response", "published.*class", "response_class"), required = FALSE, label = "response class column")

if (!is.na(response_col)) {
  bapos_resp <- bapos_plot
  bapos_resp$response_class <- as.character(bapos[[response_col]][match(
    paste(bapos_plot$patient_id, bapos_plot$fraction_label),
    paste(as.character(bapos[[bapos_patient_col]]), clean_fraction_label(bapos[[bapos_fraction_col]]))
  )])
  
  bapos_resp <- bapos_resp[
    !is.na(bapos_resp$response_class) &
      bapos_resp$response_class != "",
    ,
    drop = FALSE
  ]
  
  if (nrow(bapos_resp) > 0 && length(unique(bapos_resp$response_class)) >= 2) {
    bapos_resp$response_class <- factor(
      bapos_resp$response_class,
      levels = c("Optimal", "Warning", "Failure")
    )
    
    p_supp <- ggplot(
      bapos_resp,
      aes(x = response_class, y = bapos_like_proportion)
    ) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.35) +
      geom_point(aes(shape = fraction_label), size = 2.0, alpha = 0.9) +
      facet_wrap(~ fraction_label) +
      theme_bw(base_size = 10) +
      labs(
        title = "Supplementary exploratory response overlay",
        subtitle = "Published response map; hypothesis-generating only",
        x = "Published response class",
        y = "BApos-like proportion",
        shape = "Fraction"
      ) +
      theme(
        axis.text.x = element_text(angle = 30, hjust = 1),
        strip.text = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
    save_dual_plot(p_supp, "Figure3_supp_exploratory_response_overlay_BApos", width = 7.5, height = 5.0)
    write_csv_safe(bapos_resp, "04_Figure3_supp_response_overlay_BApos_data.csv")
  } else {
    log_msg("[INFO] Response overlay not plotted: response classes unavailable or insufficient.")
  }
} else {
  log_msg("[INFO] Response overlay not plotted: response column not detected.")
}

############################################################
# Step 10. Combined Figure 3
############################################################

log_msg("[STEP 10] Building combined Figure 3 layout...")

combined_status <- "not_combined_package_missing"

if (has_patchwork) {
  library(patchwork)
  
  bottom <- p_b + p_c + plot_layout(widths = c(0.95, 1.05))
  
  p_combined <- p_a / bottom +
    plot_layout(heights = c(1.25, 1.0)) +
    plot_annotation(
      title = "Figure 3. Single-cell fraction architecture of ferroptosis/redox remodeling in primitive CML compartments",
      subtitle = "GSE236233 patient-level pseudo-bulk and transferred cell-state analysis",
      theme = theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
      )
    )
  
  save_dual_plot(p_combined, "Figure3_final_main", width = 12.0, height = 11.0)
  combined_status <- "combined_with_patchwork"
  
} else if (has_cowplot) {
  library(cowplot)
  
  bottom <- cowplot::plot_grid(p_b, p_c, ncol = 2, rel_widths = c(0.95, 1.05), align = "h")
  p_combined <- cowplot::plot_grid(p_a, bottom, ncol = 1, rel_heights = c(1.25, 1.0), align = "v")
  
  save_dual_plot(p_combined, "Figure3_final_main", width = 12.0, height = 11.0)
  combined_status <- "combined_with_cowplot"
  
} else {
  log_msg("[WARN] Neither patchwork nor cowplot available. Individual panels only.")
}

############################################################
# Step 11. Caption and decision
############################################################

log_msg("[STEP 11] Writing Figure 3 caption and decision report...")

caption <- c(
  "Figure 3. Single-cell fraction architecture of ferroptosis/redox remodeling in primitive CML compartments.",
  "",
  "(a) Patient-level paired pseudo-bulk ferroptosis/redox scores in GSE236233 comparing Lin-/CD34+ and Lin-/CD34+/CD38- fractions. Lines connect paired fractions from the same patient. No per-cell statistical testing was used.",
  "",
  "(b) Paired primitive BApos-like cell-state proportions across the same fractions.",
  "",
  "(c) Mean transferred cell-state composition by fraction, summarized at the sample level.",
  "",
  "These analyses support fraction-level enrichment of primitive/cell-state architecture linked to ferroptosis-redox remodeling. The results are hypothesis-generating and do not constitute definitive LSC validation or response prediction."
)

writeLines(
  caption,
  file.path(OUT_DIR, "05_Figure3_caption_draft.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "05_Figure3_caption_draft.txt")))

decision <- data.frame(
  item = c(
    "source_dataset",
    "paired_patients_score_panel",
    "paired_patients_BApos_panel",
    "main_figure_panels",
    "supplementary_panels",
    "combined_figure_status",
    "claim_boundary",
    "next_step"
  ),
  value = c(
    "GSE236233",
    length(unique(score_plot$patient_id)),
    length(unique(bapos_plot$patient_id)),
    "A paired pseudo-bulk scores; B BApos-like proportions; C transferred cell-state composition",
    "exploratory response overlay only if available; GSE218184 supportive layer remains supplementary",
    combined_status,
    "Fraction-level primitive/cell-state architecture; no definitive LSC validation; no response-prediction claim.",
    "Inspect Figure3_final_main.png. If acceptable, lock Figure 3 and proceed to response/ML final figure or supplementary package."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision, "06_Figure3_final_layout_decision.csv")
write_csv_safe(decision, "Figure3_final_layout_decision.csv", out_dir = TABLE_DIR)

report_lines <- c(
  "FIGURE 3 FINAL LAYOUT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Final Figure 3 decision",
  "   - Main Figure 3 uses GSE236233 only.",
  "   - It emphasizes paired fraction-level architecture, not response prediction.",
  "   - GSE218184 remains supportive/supplementary because of small n and suspect-sample sensitivity.",
  "",
  "2) Main panels",
  "   - A: paired pseudo-bulk ferroptosis/redox scores",
  "   - B: paired primitive BApos-like proportions",
  "   - C: transferred cell-state composition heatmap",
  "",
  "3) Claim boundary",
  "   - Allowed: fraction-level primitive/cell-state architecture.",
  "   - Allowed: patient-level pseudo-bulk evidence.",
  "   - Forbidden: definitive LSC validation.",
  "   - Forbidden: response prediction from GSE236233.",
  "",
  "4) Send back only",
  "   - Console output",
  "   - Figure3_final_main.png preview",
  "   - 06_Figure3_final_layout_decision.csv only if something looks wrong",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "07_next_step_Figure3_final_layout_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "07_next_step_Figure3_final_layout_decision.txt")))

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
log_msg("FIGURE 3 FINAL LAYOUT COMPLETE")
log_msg("Combined status: ", combined_status)
log_msg("Paired score patients: ", length(unique(score_plot$patient_id)))
log_msg("Paired BApos patients: ", length(unique(bapos_plot$patient_id)))
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) PNG preview: ", file.path(FIG_DIR, "Figure3_final_main.png"), "\n", sep = "")
cat("3) If something looks wrong, also send: ", file.path(OUT_DIR, "06_Figure3_final_layout_decision.csv"), "\n\n", sep = "")