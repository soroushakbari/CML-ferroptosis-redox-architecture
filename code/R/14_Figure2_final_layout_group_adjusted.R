############################################################
# 21_Figure2_final_layout_group_adjusted.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build final manuscript-oriented Figure 2 layout using:
#   - locked treatment-axis program remodeling
#   - group-adjusted, de-overlapped program-module coupling
#
# Inputs:
#   Script 19 outputs:
#     Figure2_regulatory_final_package/
#   Script 20 outputs:
#     Figure2_group_adjusted_coupling_audit/
#
# Figure decision:
#   Main Figure 2:
#     A) Curated treatment-axis program remodeling
#     B) Group-adjusted de-overlapped program-module coupling
#
# Supplement:
#     selected score distributions
#     raw vs group-adjusted rho stress-test
#     within-group audit
#
# Claim boundary:
#   Allowed:
#     therapy-associated regulatory/program remodeling
#     de-overlapped and group-adjusted program-module coupling
#
#   Forbidden:
#     formal TF activity
#     causal regulatory control
#     therapeutic regulator claim
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

FIG2_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure2_regulatory_final_package"
)

GROUP_ADJ_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure2_group_adjusted_coupling_audit"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure2_final_layout_group_adjusted"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure2_final_group_adjusted"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure2_final_group_adjusted"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

############################################################
# Core curated programs for main Figure 2
############################################################

MAIN_PROGRAMS <- c(
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING"
)

MAIN_MODULES <- c(
  "CFVI_v1_75",
  "Iron_Metabolism_core",
  "Lipid_Peroxidation_core",
  "Antioxidant_GPX4_axis",
  "GSH_NADPH_axis"
)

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
  if (!file.exists(path)) {
    stop_clear(paste0("Missing input:\n", path))
  }
  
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

pretty_program <- function(x) {
  y <- as.character(x)
  y <- gsub("^HALLMARK_", "", y)
  y <- gsub("_", " ", y)
  y <- tools::toTitleCase(tolower(y))
  
  y <- gsub("Myc", "MYC", y)
  y <- gsub("E2f", "E2F", y)
  y <- gsub("G2m", "G2M", y)
  y <- gsub("Mtorc1", "mTORC1", y)
  y <- gsub("Il6 Jak Stat3", "IL6–JAK–STAT3", y)
  y <- gsub("Tnfa Signaling Via Nfkb", "TNFA–NFκB", y)
  
  y
}

pretty_module <- function(x) {
  y <- as.character(x)
  y <- gsub("_core$", "", y)
  y <- gsub("_axis$", "", y)
  y <- gsub("_", " ", y)
  y <- gsub("CFVI v1 75", "CFVI v1", y, fixed = TRUE)
  y <- gsub("GSH NADPH", "GSH/NADPH", y, fixed = TRUE)
  y <- gsub("Antioxidant GPX4", "GPX4 antioxidant", y, fixed = TRUE)
  y <- tools::toTitleCase(tolower(y))
  
  y <- gsub("Cfvi", "CFVI", y)
  y <- gsub("Gpx4", "GPX4", y)
  y <- gsub("Gsh/nadph", "GSH/NADPH", y)
  
  y
}

clip_num <- function(x, lo, hi) {
  pmax(pmin(x, hi), lo)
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

LOG_FILE <- file.path(OUT_DIR, "99_Figure2_final_layout_console_log.txt")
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
log_msg("FIGURE 2 FINAL LAYOUT: GROUP-ADJUSTED REGULATORY ARCHITECTURE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("FIG2_DIR: ", FIG2_DIR)
log_msg("GROUP_ADJ_DIR: ", GROUP_ADJ_DIR)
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
# Load inputs
############################################################

log_msg("[STEP 1] Loading inputs...")

diff <- safe_read_csv(file.path(
  FIG2_DIR,
  "03_Figure2_curated_treatment_axis_program_results.csv"
))

group_adj <- safe_read_csv(file.path(
  GROUP_ADJ_DIR,
  "01_group_adjusted_residual_coupling_results.csv"
))

group_summary <- safe_read_csv(file.path(
  GROUP_ADJ_DIR,
  "05_Figure2c_group_adjusted_coupling_summary.csv"
))

claim_text_path <- file.path(
  GROUP_ADJ_DIR,
  "06_Figure2c_group_adjusted_claim_text.txt"
)

if (!file.exists(claim_text_path)) {
  stop_clear("Missing Figure 2c claim text.")
}

recommendation <- group_summary$value[group_summary$item == "recommendation"]

if (length(recommendation) == 0) {
  stop_clear("Could not find recommendation in group-adjusted summary.")
}

if (!grepl("KEEP_FIGURE2C", recommendation)) {
  stop_clear(paste0(
    "Figure 2c did not pass main-figure gate. Recommendation: ",
    recommendation
  ))
}

log_msg("[OK] Figure 2c passed main-figure gate: ", recommendation)

############################################################
# Curate main data
############################################################

log_msg("[STEP 2] Curating main Figure 2 data...")

diff_main <- diff[
  diff$program %in% MAIN_PROGRAMS &
    diff$contrast %in% c("Dx_vs_CTRL", "TKI12M_vs_Dx", "IM1M_vs_Dx"),
  ,
  drop = FALSE
]

group_main <- group_adj[
  group_adj$program %in% MAIN_PROGRAMS &
    group_adj$module %in% MAIN_MODULES,
  ,
  drop = FALSE
]

if (nrow(diff_main) == 0) stop_clear("No rows left for Figure 2A.")
if (nrow(group_main) == 0) stop_clear("No rows left for Figure 2B.")

program_levels <- pretty_program(MAIN_PROGRAMS)
module_levels <- pretty_module(MAIN_MODULES)

diff_main$program_label_main <- pretty_program(diff_main$program)
diff_main$program_label_main <- factor(
  diff_main$program_label_main,
  levels = rev(program_levels)
)

diff_main$contrast_label_main <- diff_main$contrast
diff_main$contrast_label_main[diff_main$contrast == "Dx_vs_CTRL"] <- "Dx vs CTRL"
diff_main$contrast_label_main[diff_main$contrast == "TKI12M_vs_Dx"] <- "12M TKI vs Dx"
diff_main$contrast_label_main[diff_main$contrast == "IM1M_vs_Dx"] <- "1M IM vs Dx"

diff_main$contrast_label_main <- factor(
  diff_main$contrast_label_main,
  levels = c("Dx vs CTRL", "12M TKI vs Dx", "1M IM vs Dx")
)

diff_main$minus_log10_p <- -log10(diff_main$wilcoxon_p)
diff_main$minus_log10_p[!is.finite(diff_main$minus_log10_p)] <- NA_real_

diff_main$delta_for_plot <- clip_num(diff_main$median_delta_b_minus_a, -1.25, 1.25)

diff_main$evidence_tier_clean <- diff_main$significance_tier
diff_main$evidence_tier_clean[diff_main$significance_tier == "FDR<=0.05"] <- "FDR ≤ 0.05"
diff_main$evidence_tier_clean[diff_main$significance_tier == "FDR<=0.10"] <- "FDR ≤ 0.10"
diff_main$evidence_tier_clean[diff_main$significance_tier == "nominal_P<=0.10"] <- "Nominal P ≤ 0.10"
diff_main$evidence_tier_clean[diff_main$significance_tier == "not_nominal"] <- "Not nominal"

diff_main$evidence_tier_clean <- factor(
  diff_main$evidence_tier_clean,
  levels = c("FDR ≤ 0.05", "FDR ≤ 0.10", "Nominal P ≤ 0.10", "Not nominal")
)

group_main$program_label_main <- pretty_program(group_main$program)
group_main$program_label_main <- factor(
  group_main$program_label_main,
  levels = rev(program_levels)
)

group_main$module_label_main <- pretty_module(group_main$module)
group_main$module_label_main <- factor(
  group_main$module_label_main,
  levels = module_levels
)

group_main$minus_log10_p <- -log10(group_main$group_adjusted_p)
group_main$minus_log10_p[!is.finite(group_main$minus_log10_p)] <- NA_real_

group_main$rho_for_plot <- clip_num(group_main$group_adjusted_rho, -1, 1)

group_main$claim_gate_clean <- group_main$claim_gate
group_main$claim_gate_clean[group_main$claim_gate == "strong_group_adjusted_coupling"] <- "Strong group-adjusted"
group_main$claim_gate_clean[group_main$claim_gate == "nominal_group_adjusted_coupling"] <- "Nominal group-adjusted"
group_main$claim_gate_clean[group_main$claim_gate == "raw_deoverlapped_only_state_driven_possible"] <- "Raw-only possible"
group_main$claim_gate_clean[group_main$claim_gate == "weak_or_no_coupling"] <- "Weak / none"

group_main$claim_gate_clean <- factor(
  group_main$claim_gate_clean,
  levels = c("Strong group-adjusted", "Nominal group-adjusted", "Raw-only possible", "Weak / none")
)

write_csv_safe(diff_main, "01_Figure2A_final_plot_data.csv")
write_csv_safe(group_main, "02_Figure2B_final_plot_data.csv")
write_csv_safe(diff_main, "Figure2A_final_plot_data.csv", out_dir = TABLE_DIR)
write_csv_safe(group_main, "Figure2B_final_plot_data.csv", out_dir = TABLE_DIR)

############################################################
# Panel A: treatment-axis remodeling
############################################################

log_msg("[STEP 3] Making Figure 2A...")

p_a <- ggplot(
  diff_main,
  aes(x = contrast_label_main, y = program_label_main)
) +
  geom_point(
    aes(
      size = minus_log10_p,
      fill = delta_for_plot,
      shape = evidence_tier_clean
    ),
    color = "grey20",
    alpha = 0.92,
    stroke = 0.35
  ) +
  scale_shape_manual(
    values = c(
      "FDR ≤ 0.05" = 21,
      "FDR ≤ 0.10" = 22,
      "Nominal P ≤ 0.10" = 24,
      "Not nominal" = 1
    ),
    drop = FALSE
  ) +
  scale_size_continuous(
    range = c(1.2, 6.0),
    name = expression(-log[10](P))
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D6604D",
    midpoint = 0,
    limits = c(-1.25, 1.25),
    name = "Median shift\n(group B − A)"
  ) +
  facet_wrap(~ cohort, scales = "free_x") +
  theme_bw(base_size = 10) +
  labs(
    title = "a  Therapy-associated regulatory/program remodeling",
    subtitle = "Locked cohort labels; Hallmark single-sample program scores",
    x = NULL,
    y = NULL,
    shape = "Evidence tier"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 35, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8),
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_a, "Figure2A_final_treatment_axis_program_remodeling", width = 10.5, height = 6.7)

############################################################
# Panel B: group-adjusted coupling
############################################################

log_msg("[STEP 4] Making Figure 2B...")

p_b <- ggplot(
  group_main,
  aes(x = module_label_main, y = program_label_main)
) +
  geom_point(
    aes(
      size = minus_log10_p,
      fill = rho_for_plot,
      shape = claim_gate_clean
    ),
    color = "grey20",
    alpha = 0.92,
    stroke = 0.35
  ) +
  scale_shape_manual(
    values = c(
      "Strong group-adjusted" = 21,
      "Nominal group-adjusted" = 22,
      "Raw-only possible" = 24,
      "Weak / none" = 1
    ),
    drop = FALSE
  ) +
  scale_size_continuous(
    range = c(1.0, 6.0),
    name = expression(-log[10](P))
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D6604D",
    midpoint = 0,
    limits = c(-1, 1),
    name = "Group-adjusted\nSpearman ρ"
  ) +
  facet_wrap(~ cohort) +
  theme_bw(base_size = 10) +
  labs(
    title = "b  Group-adjusted coupling to ferroptosis/redox modules",
    subtitle = "Program scores de-overlapped from module genes and residualized for locked group",
    x = NULL,
    y = NULL,
    shape = "Claim gate"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 9),
    strip.text = element_text(face = "bold"),
    legend.position = "right",
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8),
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_b, "Figure2B_final_group_adjusted_program_module_coupling", width = 10.5, height = 6.7)

############################################################
# Optional supplement: compact raw-vs-adjusted stress-test
############################################################

log_msg("[STEP 5] Making optional supplementary robustness panel...")

p_supp <- ggplot(
  group_main,
  aes(x = raw_deoverlapped_rho, y = group_adjusted_rho)
) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", linewidth = 0.45) +
  geom_point(
    aes(shape = claim_gate_clean),
    alpha = 0.75,
    size = 2.2
  ) +
  facet_wrap(~ cohort) +
  theme_bw(base_size = 10) +
  labs(
    title = "Supplementary robustness: raw de-overlapped versus group-adjusted coupling",
    subtitle = "Large drops after group adjustment indicate state-driven coupling",
    x = "Raw de-overlapped Spearman ρ",
    y = "Group-adjusted residual Spearman ρ",
    shape = "Claim gate"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_supp, "Figure2_supp_raw_vs_group_adjusted_coupling", width = 9.5, height = 5.5)

############################################################
# Combined Figure 2
############################################################

log_msg("[STEP 6] Building combined Figure 2 layout...")

combined_status <- "not_combined_package_missing"

if (has_patchwork) {
  library(patchwork)
  
  p_combined <- p_a / p_b +
    plot_layout(heights = c(1, 1)) +
    plot_annotation(
      title = "Figure 2. Regulatory-program architecture of ferroptosis/redox remodeling in CML",
      subtitle = "Treatment-axis remodeling and group-adjusted program-module coupling",
      theme = theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
      )
    )
  
  save_dual_plot(p_combined, "Figure2_final_main", width = 12.5, height = 13.5)
  combined_status <- "combined_with_patchwork"
  
} else if (has_cowplot) {
  library(cowplot)
  
  p_combined <- cowplot::plot_grid(
    p_a,
    p_b,
    ncol = 1,
    rel_heights = c(1, 1),
    align = "v"
  )
  
  save_dual_plot(p_combined, "Figure2_final_main", width = 12.5, height = 13.5)
  combined_status <- "combined_with_cowplot"
  
} else {
  log_msg("[WARN] Neither patchwork nor cowplot available. Individual panels only.")
}

############################################################
# Manuscript caption draft
############################################################

log_msg("[STEP 7] Writing Figure 2 caption and decision report...")

caption <- c(
  "Figure 2. Regulatory-program architecture accompanying ferroptosis/redox remodeling in CML.",
  "",
  "(a) Curated MSigDB Hallmark single-sample program scores across locked bulk treatment-axis contrasts in GSE279135 and GSE33075. Point size denotes −log10 Wilcoxon P value, fill denotes the median score shift between the indicated groups, and point shape denotes evidence tier.",
  "",
  "(b) Group-adjusted coupling between curated regulatory/metabolic programs and ferroptosis/redox modules. For each program-module pair, direct module genes were removed from the Hallmark program score before correlation, and both program and module scores were residualized for locked disease/treatment group. Point size denotes −log10 P value and fill denotes group-adjusted Spearman rho.",
  "",
  "These analyses support coordinated treatment-associated regulatory/program remodeling and de-overlapped, group-adjusted program-module coupling. They do not infer formal transcription-factor activity or causal regulatory control."
)

writeLines(
  caption,
  file.path(OUT_DIR, "03_Figure2_caption_draft.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "03_Figure2_caption_draft.txt")))

decision <- data.frame(
  item = c(
    "main_programs_used",
    "main_modules_used",
    "figure2c_recommendation",
    "combined_figure_status",
    "main_figure_panels",
    "supplementary_panels",
    "claim_boundary",
    "next_step"
  ),
  value = c(
    paste(pretty_program(MAIN_PROGRAMS), collapse = "; "),
    paste(pretty_module(MAIN_MODULES), collapse = "; "),
    recommendation,
    combined_status,
    "Figure 2A treatment-axis remodeling; Figure 2B group-adjusted de-overlapped coupling",
    "score distributions; raw-vs-adjusted stress-test; within-group audit",
    "Program proxy only; no TF activity, no causal regulator claim.",
    "Inspect Figure2_final_main.png. If visually acceptable, lock Figure 2 and proceed to Figure 3 final layout."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision, "04_Figure2_final_layout_decision.csv")
write_csv_safe(decision, "Figure2_final_layout_decision.csv", out_dir = TABLE_DIR)

report_lines <- c(
  "FIGURE 2 FINAL LAYOUT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Final Figure 2 decision",
  "   - Main Figure 2 uses two panels:",
  "     A) locked treatment-axis regulatory/program remodeling",
  "     B) de-overlapped and group-adjusted program-module coupling",
  "",
  "2) Removed from main",
  "   - Program score distribution panel: too busy for main; supplement only.",
  "   - Within-group audit: useful QC but visually unsuitable for main.",
  "   - Raw vs group-adjusted scatter: supplementary robustness panel.",
  "",
  "3) Claim boundary",
  "   - Allowed: treatment-associated regulatory/program remodeling.",
  "   - Allowed: de-overlapped and group-adjusted program-module coupling.",
  "   - Forbidden: formal TF activity.",
  "   - Forbidden: causal regulator claims.",
  "",
  "4) Send back only",
  "   - Console output",
  "   - Figure2_final_main.png preview",
  "   - 04_Figure2_final_layout_decision.csv only if something looks wrong",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "05_next_step_Figure2_final_layout_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "05_next_step_Figure2_final_layout_decision.txt")))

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
log_msg("FIGURE 2 FINAL LAYOUT COMPLETE")
log_msg("Combined status: ", combined_status)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) PNG preview: ", file.path(FIG_DIR, "Figure2_final_main.png"), "\n", sep = "")
cat("3) If something looks wrong, also send: ", file.path(OUT_DIR, "04_Figure2_final_layout_decision.csv"), "\n\n", sep = "")