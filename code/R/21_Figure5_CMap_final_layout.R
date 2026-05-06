############################################################
# 39_Figure5_CMap_final_layout_v2.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Final manuscript-grade layout for Figure 5:
#   strict CMap/LINCS perturbational class coherence.
#
# Claim boundary:
#   - Perturbational connectivity support only
#   - Class-level mimicry/reversal consistency
#   - Hypothesis-generating perturbational layer
#   - No drug validation / no repurposing / no treatment claim
############################################################

options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

IN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_Figure5_strict_pruning_package"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure5_CMap_final_layout_v2"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure5_CMap_final_v2"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure5_CMap_final_v2"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

now_chr <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
make_line <- function(char = "-", n = 78) paste(rep(char, n), collapse = "")

log_msg <- function(...) message(paste0(...))

stop_clear <- function(msg) {
  stop(paste0("\n\n[FATAL] ", msg, "\n"), call. = FALSE)
}

rel_path <- function(path) {
  np <- normalizePath(path, winslash = "/", mustWork = FALSE)
  nr <- normalizePath(ROOT, winslash = "/", mustWork = FALSE)
  sub(paste0("^", gsub("([.|()\\^{}+$*?]|\\[|\\])", "\\\\\\1", nr), "/?"), "", np)
}

write_csv_safe <- function(df, path) {
  utils::write.csv(df, path, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path(path), " | rows: ", nrow(df))
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) stop_clear(paste0("Missing input file:\n", path))
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

save_plot_dual <- function(plot_obj, stem, width, height, dpi = 360) {
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height)
  
  log_msg("[WRITE] plot: ", rel_path(png_path))
  log_msg("[WRITE] plot: ", rel_path(pdf_path))
  
  invisible(list(png = png_path, pdf = pdf_path))
}

log_msg(make_line("="))
log_msg("FIGURE 5 FINAL LAYOUT V2: CMap/LINCS PERTURBATIONAL SUPPORT")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("IN_DIR: ", IN_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop_clear("ggplot2 is required.")
}
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop_clear("patchwork is required.")
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

############################################################
# Step 1. Load inputs
############################################################

log_msg("[STEP 1] Loading strict CMap Figure 5 package...")

selected_file <- file.path(IN_DIR, "03_CMap_main_figure_selected_classes.csv")
per_query_file <- file.path(IN_DIR, "05_CMap_selected_classes_per_query_evidence.csv")
decision_file <- file.path(IN_DIR, "08_CMap_Figure5_strict_pruning_decision_summary.csv")

selected <- safe_read_csv(selected_file)
per_query <- safe_read_csv(per_query_file)
decision <- safe_read_csv(decision_file)

log_msg("[INFO] selected classes: ", nrow(selected))
log_msg("[INFO] per-query rows: ", nrow(per_query))
log_msg("[INFO] decision rows: ", nrow(decision))

required_selected <- c(
  "manual_mechanistic_class",
  "mechanistic_bucket",
  "total_known_moa_compounds",
  "best_abs_score_across_queries",
  "final_strict_placement"
)

required_per_query <- c(
  "query_label",
  "manual_mechanistic_class",
  "n_compounds",
  "n_known_moa_compounds",
  "best_abs_score"
)

miss_selected <- setdiff(required_selected, colnames(selected))
miss_per_query <- setdiff(required_per_query, colnames(per_query))

if (length(miss_selected) > 0) {
  stop_clear(paste("Selected-class table missing:", paste(miss_selected, collapse = ", ")))
}
if (length(miss_per_query) > 0) {
  stop_clear(paste("Per-query table missing:", paste(miss_per_query, collapse = ", ")))
}

############################################################
# Step 2. Clean labels and order
############################################################

log_msg("[STEP 2] Cleaning labels and ordering classes...")

class_label_map <- c(
  ABL_SRC_TKI_related = "ABL/SRC–TKI related",
  redox_ferroptosis_iron = "Redox / ferroptosis / iron",
  mitochondrial_OXPHOS = "Mitochondrial OXPHOS",
  proteasome_proteostasis = "Proteasome / proteostasis",
  PI3K_AKT_mTOR = "PI3K–AKT–mTOR",
  MAPK_MEK_RAF_ERK = "MAPK–MEK–RAF–ERK",
  JAK_STAT = "JAK–STAT"
)

bucket_label_map <- c(
  kinase_signaling = "Kinase / survival signaling",
  redox_mitochondrial_metabolism = "Redox–metabolic stress",
  proteostasis_stress_adaptation = "Proteostasis stress"
)

class_order <- c(
  "ABL_SRC_TKI_related",
  "redox_ferroptosis_iron",
  "mitochondrial_OXPHOS",
  "proteasome_proteostasis",
  "PI3K_AKT_mTOR",
  "MAPK_MEK_RAF_ERK",
  "JAK_STAT"
)

query_order <- c(
  "Dx reversal",
  "12M TKI mimic",
  "1M imatinib mimic"
)

selected$class_label <- unname(class_label_map[selected$manual_mechanistic_class])
selected$class_label[is.na(selected$class_label)] <- selected$manual_mechanistic_class[is.na(selected$class_label)]

selected$bucket_label <- unname(bucket_label_map[selected$mechanistic_bucket])
selected$bucket_label[is.na(selected$bucket_label)] <- selected$mechanistic_bucket[is.na(selected$bucket_label)]

selected$total_known_moa_compounds <- suppressWarnings(as.numeric(selected$total_known_moa_compounds))
selected$best_abs_score_across_queries <- suppressWarnings(as.numeric(selected$best_abs_score_across_queries))

selected$manual_mechanistic_class <- factor(
  selected$manual_mechanistic_class,
  levels = class_order
)

selected <- selected[order(selected$manual_mechanistic_class), , drop = FALSE]

per_query <- per_query[
  per_query$manual_mechanistic_class %in% as.character(selected$manual_mechanistic_class),
  ,
  drop = FALSE
]

per_query$class_label <- unname(class_label_map[per_query$manual_mechanistic_class])
per_query$class_label[is.na(per_query$class_label)] <- per_query$manual_mechanistic_class[is.na(per_query$class_label)]

per_query$bucket_label <- selected$bucket_label[
  match(per_query$manual_mechanistic_class, as.character(selected$manual_mechanistic_class))
]

per_query$query_label <- factor(per_query$query_label, levels = query_order)
per_query$class_label <- factor(per_query$class_label, levels = rev(selected$class_label))

per_query$n_compounds <- suppressWarnings(as.numeric(per_query$n_compounds))
per_query$n_known_moa_compounds <- suppressWarnings(as.numeric(per_query$n_known_moa_compounds))
per_query$best_abs_score <- suppressWarnings(as.numeric(per_query$best_abs_score))

write_csv_safe(selected, file.path(OUT_DIR, "01_Figure5_selected_classes_clean.csv"))
write_csv_safe(per_query, file.path(OUT_DIR, "02_Figure5_per_query_plot_data_clean.csv"))

write_csv_safe(selected, file.path(TABLE_DIR, "Figure5_selected_classes_clean.csv"))
write_csv_safe(per_query, file.path(TABLE_DIR, "Figure5_per_query_plot_data_clean.csv"))

############################################################
# Step 3. Panel A: class coherence matrix
############################################################

log_msg("[STEP 3] Making Panel A: perturbational class coherence...")

p_a <- ggplot(
  per_query,
  aes(
    x = query_label,
    y = class_label,
    size = n_compounds,
    fill = best_abs_score
  )
) +
  geom_point(shape = 21, color = "#2F3A45", alpha = 0.92, stroke = 0.45) +
  scale_size_continuous(
    name = "Directionally\nrelevant\ncompounds",
    range = c(2.2, 9)
  ) +
  scale_fill_gradient(
    name = "Best absolute\nconnectivity",
    low = "#D9EEF7",
    high = "#1F6F9E"
  ) +
  labs(
    title = "a  Directionally relevant perturbational class coherence",
    subtitle = "Diagnosis reversal and TKI-signature mimicry; strict mechanism-oriented pruning",
    x = NULL,
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 25, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 9),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    plot.margin = margin(5, 6, 5, 5)
  )

save_plot_dual(p_a, "Figure5A_CMap_class_coherence_matrix", width = 7.8, height = 5.4)

############################################################
# Step 4. Panel B: annotation depth, explicitly not strength
############################################################

log_msg("[STEP 4] Making Panel B: known-MoA annotation depth...")

bar_df <- selected
bar_df$class_label <- factor(bar_df$class_label, levels = rev(selected$class_label))

p_b <- ggplot(
  bar_df,
  aes(
    x = total_known_moa_compounds,
    y = class_label
  )
) +
  geom_col(fill = "#6F7377", alpha = 0.88, width = 0.72) +
  labs(
    title = "b  Class annotation depth",
    subtitle = "Known-MoA compounds; not evidence strength",
    x = "Known-MoA compounds",
    y = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    plot.subtitle = element_text(size = 9),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(5, 5, 5, 6)
  )

save_plot_dual(p_b, "Figure5B_CMap_annotation_depth_not_strength", width = 5.2, height = 5.4)

############################################################
# Step 5. Combined Figure 5
############################################################

log_msg("[STEP 5] Combining Figure 5...")

footer <- ggplot() +
  annotate(
    "text",
    x = 0,
    y = 1,
    hjust = 0,
    vjust = 1,
    size = 3.1,
    label = "Interpretation boundary: CMap/LINCS provides class-level perturbational connectivity only; this is not drug validation or therapeutic repurposing evidence."
  ) +
  xlim(0, 1) +
  ylim(0, 1) +
  theme_void()

combined <- (p_a | p_b) / footer +
  plot_layout(widths = c(1.45, 1.0), heights = c(1, 0.09)) +
  plot_annotation(
    title = "Figure 5. Perturbational connectivity supports ferroptosis/redox treatment-remodeling architecture",
    subtitle = "Strictly pruned CMap/LINCS class-level analysis of diagnosis-reversal and TKI-mimicry signatures",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15),
      plot.subtitle = element_text(size = 10),
      plot.margin = margin(6, 6, 6, 6)
    )
  )

save_plot_dual(combined, "Figure5_final_main_v2", width = 12.6, height = 6.6)

############################################################
# Step 6. Caption and decision
############################################################

log_msg("[STEP 6] Writing caption and final decision...")

caption_lines <- c(
  "Figure 5. Perturbational connectivity supports ferroptosis/redox treatment-remodeling architecture.",
  "",
  "(a) Strictly pruned CMap/LINCS class-level connectivity analysis of three transcriptional signatures: diagnosis reversal, 12-month TKI mimicry, and 1-month imatinib mimicry. Dot size indicates the number of directionally relevant compounds within each curated mechanistic class, and fill denotes the strongest absolute connectivity score observed for that class within each query. Generic cytotoxic classes were excluded or demoted to supplementary material before figure construction.",
  "",
  "(b) Known mechanism-of-action annotation depth for the retained classes. This panel summarizes how many compounds in each retained class had known mechanism annotations and should not be interpreted as evidence strength.",
  "",
  "The analysis is intended as perturbational connectivity support only and does not constitute drug validation, therapeutic repurposing evidence, or a clinical treatment recommendation."
)

caption_file <- file.path(OUT_DIR, "04_Figure5_caption_draft_v2.txt")
writeLines(caption_lines, caption_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path(caption_file))

final_recommendation <- "LOCK_AS_FIGURE5_MAIN_SUPPORTIVE_PANEL_WITH_STRICT_LANGUAGE"

decision <- data.frame(
  item = c(
    "selected_classes",
    "main_classes",
    "has_ABL_SRC_TKI_related",
    "has_redox_ferroptosis_iron",
    "has_mitochondrial_OXPHOS",
    "has_proteasome_proteostasis",
    "has_PI3K_AKT_mTOR",
    "has_MAPK_MEK_RAF_ERK",
    "has_JAK_STAT",
    "right_panel_interpretation",
    "forbidden_claims",
    "final_recommendation"
  ),
  value = c(
    nrow(selected),
    paste(selected$class_label, collapse = "; "),
    "ABL_SRC_TKI_related" %in% as.character(selected$manual_mechanistic_class),
    "redox_ferroptosis_iron" %in% as.character(selected$manual_mechanistic_class),
    "mitochondrial_OXPHOS" %in% as.character(selected$manual_mechanistic_class),
    "proteasome_proteostasis" %in% as.character(selected$manual_mechanistic_class),
    "PI3K_AKT_mTOR" %in% as.character(selected$manual_mechanistic_class),
    "MAPK_MEK_RAF_ERK" %in% as.character(selected$manual_mechanistic_class),
    "JAK_STAT" %in% as.character(selected$manual_mechanistic_class),
    "Known-MoA annotation depth only; not evidence strength.",
    "No validated drug; no repurposing claim; no therapeutic validation; no clinical recommendation.",
    final_recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision, file.path(OUT_DIR, "05_Figure5_final_layout_decision.csv"))
write_csv_safe(decision, file.path(TABLE_DIR, "Figure5_final_layout_decision.csv"))

decision_txt <- c(
  "FIGURE 5 FINAL LAYOUT V2 DECISION",
  make_line("="),
  paste0("Generated: ", now_chr()),
  "",
  paste0("Final recommendation: ", final_recommendation),
  "",
  "Use this as Figure 5 only with strict language:",
  "- perturbational connectivity support",
  "- class-level mimicry/reversal consistency",
  "- hypothesis-generating perturbational layer",
  "",
  "Do not claim:",
  "- validated drug",
  "- therapeutic repurposing",
  "- causal validation",
  "- treatment recommendation",
  "",
  "Main figure file:",
  file.path(FIG_DIR, "Figure5_final_main_v2.png"),
  make_line("=")
)

decision_txt_file <- file.path(OUT_DIR, "06_next_step_Figure5_final_layout_v2_decision.txt")
writeLines(decision_txt, decision_txt_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path(decision_txt_file))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)
log_msg("[WRITE] ", rel_path(file.path(OUT_DIR, "98_session_info.txt")))

log_msg(make_line("-"))
log_msg("FIGURE 5 FINAL LAYOUT V2 COMPLETE")
log_msg("Selected classes: ", nrow(selected))
log_msg("Final recommendation: ", final_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) PNG preview: ", file.path(FIG_DIR, "Figure5_final_main_v2.png"), "\n", sep = "")
cat("3) If something looks wrong, also send: ", file.path(OUT_DIR, "05_Figure5_final_layout_decision.csv"), "\n\n", sep = "")