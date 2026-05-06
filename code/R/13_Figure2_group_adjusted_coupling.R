############################################################
# 20_Figure2_group_adjusted_coupling_audit.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Stress-test Figure 2c:
#   Are de-overlapped program-module correlations still present
#   after adjusting for locked disease/treatment group?
#
# Core logic:
#   1) Load locked program/module scores.
#   2) Use selected Figure 2 programs and modules.
#   3) Compare:
#        - raw de-overlapped correlations from script 18
#        - group-adjusted residual correlations:
#             residual(program ~ locked_group)
#             residual(module  ~ locked_group)
#             Spearman(residuals)
#        - within-group correlations where sample size allows
#
# Interpretation gate:
#   If group-adjusted coupling persists:
#       Figure 2c can stay in main as group-adjusted coupling.
#   If it collapses:
#       Figure 2c becomes state-level co-remodeling or supplement.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

LOCKED_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "bulk_regulatory_program_locked_reanalysis"
)

FIG2_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure2_regulatory_final_package"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure2_group_adjusted_coupling_audit"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure2_group_adjusted_coupling"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure2_group_adjusted_coupling"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

SELECTED_MODULES <- c(
  "CFVI_v1_75",
  "Iron_Metabolism_core",
  "Lipid_Peroxidation_core",
  "Antioxidant_GPX4_axis",
  "GSH_NADPH_axis"
)

MIN_N_FOR_RESIDUAL_COR <- 12
MIN_N_FOR_WITHIN_GROUP_COR <- 8

############################################################
# Helpers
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
  tools::toTitleCase(tolower(y))
}

pretty_module <- function(x) {
  y <- as.character(x)
  y <- gsub("_core$", "", y)
  y <- gsub("_axis$", "", y)
  y <- gsub("_", " ", y)
  y <- gsub("CFVI v1 75", "CFVI v1", y, fixed = TRUE)
  y <- gsub("GSH NADPH", "GSH/NADPH", y, fixed = TRUE)
  y <- gsub("Antioxidant GPX4", "GPX4 antioxidant", y, fixed = TRUE)
  tools::toTitleCase(tolower(y))
}

safe_spearman <- function(x, y) {
  keep <- !is.na(x) & !is.na(y)
  x <- as.numeric(x[keep])
  y <- as.numeric(y[keep])
  
  if (length(x) < 5) {
    return(data.frame(
      n = length(x),
      rho = NA_real_,
      p = NA_real_,
      status = "too_few_samples",
      stringsAsFactors = FALSE
    ))
  }
  
  if (stats::sd(x, na.rm = TRUE) == 0 || stats::sd(y, na.rm = TRUE) == 0) {
    return(data.frame(
      n = length(x),
      rho = NA_real_,
      p = NA_real_,
      status = "zero_variance",
      stringsAsFactors = FALSE
    ))
  }
  
  ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  
  data.frame(
    n = length(x),
    rho = unname(ct$estimate),
    p = ct$p.value,
    status = "ok",
    stringsAsFactors = FALSE
  )
}

safe_residualize_by_group <- function(x, group) {
  x <- as.numeric(x)
  group <- as.factor(group)
  
  keep <- !is.na(x) & !is.na(group)
  
  out <- rep(NA_real_, length(x))
  
  if (sum(keep) < MIN_N_FOR_RESIDUAL_COR || length(unique(group[keep])) < 2) {
    return(out)
  }
  
  if (stats::sd(x[keep], na.rm = TRUE) == 0) {
    return(out)
  }
  
  fit <- tryCatch(
    stats::lm(x[keep] ~ group[keep]),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(out)
  }
  
  out[keep] <- stats::residuals(fit)
  
  out
}

save_dual_plot <- function(plot_obj, stem, width = 9, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    log_msg("[SKIP PLOT] ggplot2 not available.")
    return(invisible(FALSE))
  }
  
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = 320)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height)
  
  log_msg("[WRITE] plot: ", rel_path_safe(png_path))
  log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  
  invisible(TRUE)
}

############################################################
# Logging
############################################################

LOG_FILE <- file.path(OUT_DIR, "99_Figure2_group_adjusted_coupling_console_log.txt")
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
log_msg("FIGURE 2 GROUP-ADJUSTED COUPLING AUDIT")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("LOCKED_DIR: ", LOCKED_DIR)
log_msg("FIG2_DIR: ", FIG2_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Step 1. Inputs
############################################################

log_msg("[STEP 1] Loading Figure 2 and locked regulatory inputs...")

program_scores <- safe_read_csv(file.path(LOCKED_DIR, "07_program_scores_by_sample_locked.csv"))
module_scores <- safe_read_csv(file.path(LOCKED_DIR, "08_module_scores_by_sample_locked.csv"))
deoverlap <- safe_read_csv(file.path(LOCKED_DIR, "12_deoverlapped_program_module_correlation_results.csv"))
selected_programs <- safe_read_csv(file.path(FIG2_DIR, "02_Figure2_selected_programs.csv"))

required_cols_program <- c("cohort", "sample_id", "locked_group", "group_source")
required_cols_module <- c("cohort", "sample_id", "locked_group", "group_source")

if (!all(required_cols_program %in% colnames(program_scores))) {
  stop_clear("program_scores is missing required metadata columns.")
}

if (!all(required_cols_module %in% colnames(module_scores))) {
  stop_clear("module_scores is missing required metadata columns.")
}

if (!"program" %in% colnames(selected_programs)) {
  stop_clear("selected_programs file lacks 'program' column.")
}

selected_program_vec <- selected_programs$program
selected_program_vec <- selected_program_vec[selected_program_vec %in% colnames(program_scores)]

selected_module_vec <- SELECTED_MODULES[SELECTED_MODULES %in% colnames(module_scores)]

if (length(selected_program_vec) == 0) {
  stop_clear("No selected Figure 2 programs found in program score matrix.")
}

if (length(selected_module_vec) == 0) {
  stop_clear("No selected modules found in module score matrix.")
}

merged <- merge(
  program_scores,
  module_scores,
  by = c("cohort", "sample_id", "locked_group", "group_source"),
  all = FALSE,
  sort = FALSE
)

log_msg("[INFO] Merged score rows: ", nrow(merged))
log_msg("[INFO] Selected programs: ", length(selected_program_vec))
log_msg("[INFO] Selected modules: ", length(selected_module_vec))
log_msg("[INFO] Cohorts: ", collapse_vec(unique(merged$cohort)))

############################################################
# Step 2. Group-adjusted residual correlations
############################################################

log_msg("[STEP 2] Running group-adjusted residual coupling tests...")

resid_rows <- list()

for (co in unique(merged$cohort)) {
  d <- merged[merged$cohort == co, , drop = FALSE]
  
  for (pg in selected_program_vec) {
    for (mod in selected_module_vec) {
      x <- as.numeric(d[[pg]])
      y <- as.numeric(d[[mod]])
      g <- d$locked_group
      
      x_res <- safe_residualize_by_group(x, g)
      y_res <- safe_residualize_by_group(y, g)
      
      ct <- safe_spearman(x_res, y_res)
      
      raw_row <- deoverlap[
        deoverlap$cohort == co &
          deoverlap$program == pg &
          deoverlap$module == mod,
        ,
        drop = FALSE
      ]
      
      raw_rho <- ifelse(nrow(raw_row) > 0, raw_row$deoverlapped_spearman_rho[1], NA_real_)
      raw_p <- ifelse(nrow(raw_row) > 0, raw_row$deoverlapped_spearman_p[1], NA_real_)
      raw_fdr <- ifelse(nrow(raw_row) > 0, raw_row$deoverlapped_fdr_within_cohort[1], NA_real_)
      
      n_overlap_removed <- ifelse(
        nrow(raw_row) > 0 && "n_overlap_genes_removed" %in% colnames(raw_row),
        raw_row$n_overlap_genes_removed[1],
        NA_real_
      )
      
      resid_rows[[length(resid_rows) + 1]] <- data.frame(
        cohort = co,
        program = pg,
        program_label = pretty_program(pg),
        module = mod,
        module_label = pretty_module(mod),
        n_total = nrow(d),
        n_groups = length(unique(g)),
        raw_deoverlapped_rho = raw_rho,
        raw_deoverlapped_p = raw_p,
        raw_deoverlapped_fdr = raw_fdr,
        n_overlap_genes_removed = n_overlap_removed,
        group_adjusted_n = ct$n,
        group_adjusted_rho = ct$rho,
        group_adjusted_p = ct$p,
        group_adjusted_status = ct$status,
        stringsAsFactors = FALSE
      )
    }
  }
}

resid_results <- do.call(rbind, resid_rows)

resid_results$group_adjusted_fdr_within_cohort <- ave(
  resid_results$group_adjusted_p,
  resid_results$cohort,
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

resid_results$rho_retention_fraction <- with(
  resid_results,
  ifelse(
    !is.na(raw_deoverlapped_rho) &
      raw_deoverlapped_rho != 0 &
      !is.na(group_adjusted_rho),
    group_adjusted_rho / raw_deoverlapped_rho,
    NA_real_
  )
)

resid_results$claim_gate <- ifelse(
  !is.na(resid_results$group_adjusted_fdr_within_cohort) &
    resid_results$group_adjusted_fdr_within_cohort <= 0.05 &
    abs(resid_results$group_adjusted_rho) >= 0.30,
  "strong_group_adjusted_coupling",
  ifelse(
    !is.na(resid_results$group_adjusted_p) &
      resid_results$group_adjusted_p <= 0.05 &
      abs(resid_results$group_adjusted_rho) >= 0.30,
    "nominal_group_adjusted_coupling",
    ifelse(
      !is.na(resid_results$raw_deoverlapped_p) &
        resid_results$raw_deoverlapped_p <= 0.01 &
        abs(resid_results$raw_deoverlapped_rho) >= 0.40,
      "raw_deoverlapped_only_state_driven_possible",
      "weak_or_no_coupling"
    )
  )
)

write_csv_safe(resid_results, "01_group_adjusted_residual_coupling_results.csv")
write_csv_safe(resid_results, "Figure2_group_adjusted_residual_coupling_results.csv", out_dir = TABLE_DIR)

############################################################
# Step 3. Within-group correlations
############################################################

log_msg("[STEP 3] Running within-group coupling tests where sample size allows...")

within_rows <- list()

for (co in unique(merged$cohort)) {
  d_co <- merged[merged$cohort == co, , drop = FALSE]
  
  for (grp in unique(d_co$locked_group)) {
    d <- d_co[d_co$locked_group == grp, , drop = FALSE]
    
    for (pg in selected_program_vec) {
      for (mod in selected_module_vec) {
        x <- as.numeric(d[[pg]])
        y <- as.numeric(d[[mod]])
        
        if (nrow(d) < MIN_N_FOR_WITHIN_GROUP_COR) {
          ct <- data.frame(
            n = nrow(d),
            rho = NA_real_,
            p = NA_real_,
            status = "too_few_samples_for_within_group_test",
            stringsAsFactors = FALSE
          )
        } else {
          ct <- safe_spearman(x, y)
        }
        
        within_rows[[length(within_rows) + 1]] <- data.frame(
          cohort = co,
          locked_group = grp,
          program = pg,
          program_label = pretty_program(pg),
          module = mod,
          module_label = pretty_module(mod),
          within_group_n = ct$n,
          within_group_rho = ct$rho,
          within_group_p = ct$p,
          within_group_status = ct$status,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}

within_results <- do.call(rbind, within_rows)

within_results$within_group_fdr_by_cohort_group <- ave(
  within_results$within_group_p,
  paste(within_results$cohort, within_results$locked_group),
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

within_results$within_group_gate <- ifelse(
  !is.na(within_results$within_group_fdr_by_cohort_group) &
    within_results$within_group_fdr_by_cohort_group <= 0.10 &
    abs(within_results$within_group_rho) >= 0.30,
  "within_group_fdr_supported",
  ifelse(
    !is.na(within_results$within_group_p) &
      within_results$within_group_p <= 0.05 &
      abs(within_results$within_group_rho) >= 0.30,
    "within_group_nominal_supported",
    "not_supported_or_not_testable"
  )
)

write_csv_safe(within_results, "02_within_group_coupling_results.csv")
write_csv_safe(within_results, "Figure2_within_group_coupling_results.csv", out_dir = TABLE_DIR)

############################################################
# Step 4. Claim gate summary
############################################################

log_msg("[STEP 4] Building claim-gate summary...")

claim_summary <- aggregate(
  claim_gate ~ cohort,
  data = resid_results,
  FUN = function(x) {
    paste(
      names(sort(table(x), decreasing = TRUE)),
      sort(table(x), decreasing = TRUE),
      sep = "=",
      collapse = "; "
    )
  }
)

strong_n <- aggregate(
  claim_gate ~ cohort,
  data = resid_results,
  FUN = function(x) sum(x == "strong_group_adjusted_coupling", na.rm = TRUE)
)
colnames(strong_n)[2] <- "n_strong_group_adjusted"

nominal_n <- aggregate(
  claim_gate ~ cohort,
  data = resid_results,
  FUN = function(x) sum(x == "nominal_group_adjusted_coupling", na.rm = TRUE)
)
colnames(nominal_n)[2] <- "n_nominal_group_adjusted"

raw_only_n <- aggregate(
  claim_gate ~ cohort,
  data = resid_results,
  FUN = function(x) sum(x == "raw_deoverlapped_only_state_driven_possible", na.rm = TRUE)
)
colnames(raw_only_n)[2] <- "n_raw_only_state_driven_possible"

claim_gate_by_cohort <- Reduce(
  function(x, y) merge(x, y, by = "cohort", all = TRUE),
  list(claim_summary, strong_n, nominal_n, raw_only_n)
)

within_gate_summary <- aggregate(
  within_group_gate ~ cohort + locked_group,
  data = within_results,
  FUN = function(x) {
    paste(
      names(sort(table(x), decreasing = TRUE)),
      sort(table(x), decreasing = TRUE),
      sep = "=",
      collapse = "; "
    )
  }
)

write_csv_safe(claim_gate_by_cohort, "03_group_adjusted_claim_gate_by_cohort.csv")
write_csv_safe(within_gate_summary, "04_within_group_claim_gate_summary.csv")

write_csv_safe(claim_gate_by_cohort, "Figure2_group_adjusted_claim_gate_by_cohort.csv", out_dir = TABLE_DIR)
write_csv_safe(within_gate_summary, "Figure2_within_group_claim_gate_summary.csv", out_dir = TABLE_DIR)

n_strong_total <- sum(resid_results$claim_gate == "strong_group_adjusted_coupling", na.rm = TRUE)
n_nominal_total <- sum(resid_results$claim_gate == "nominal_group_adjusted_coupling", na.rm = TRUE)
n_raw_only_total <- sum(resid_results$claim_gate == "raw_deoverlapped_only_state_driven_possible", na.rm = TRUE)
n_weak_total <- sum(resid_results$claim_gate == "weak_or_no_coupling", na.rm = TRUE)
n_tested_total <- nrow(resid_results)

############################################################
# Step 5. Plots
############################################################

log_msg("[STEP 5] Making group-adjusted coupling plots...")

if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop_clear("ggplot2 is required.")
}

library(ggplot2)

selected_program_order <- selected_programs$program_label[
  selected_programs$program %in% selected_program_vec
]

if (length(selected_program_order) == 0) {
  selected_program_order <- pretty_program(selected_program_vec)
}

plot_resid <- resid_results

plot_resid$program_label <- factor(
  plot_resid$program_label,
  levels = rev(selected_program_order)
)

plot_resid$module_label <- factor(
  plot_resid$module_label,
  levels = pretty_module(selected_module_vec)
)

plot_resid$minus_log10_p <- -log10(plot_resid$group_adjusted_p)
plot_resid$minus_log10_p[!is.finite(plot_resid$minus_log10_p)] <- NA_real_

p1 <- ggplot(
  plot_resid,
  aes(x = module_label, y = program_label)
) +
  geom_point(
    aes(
      size = minus_log10_p,
      fill = group_adjusted_rho,
      shape = claim_gate
    ),
    color = "grey20",
    alpha = 0.90
  ) +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D6604D",
    midpoint = 0,
    name = "Group-adjusted\nSpearman rho"
  ) +
  scale_shape_manual(
    values = c(
      "strong_group_adjusted_coupling" = 21,
      "nominal_group_adjusted_coupling" = 22,
      "raw_deoverlapped_only_state_driven_possible" = 24,
      "weak_or_no_coupling" = 1
    ),
    drop = FALSE
  ) +
  facet_wrap(~ cohort) +
  theme_bw(base_size = 9) +
  labs(
    title = "Figure 2c stress-test: group-adjusted program-module coupling",
    subtitle = "Correlations use residuals after regressing each score on locked treatment/disease group",
    x = NULL,
    y = NULL,
    size = "-log10(P)",
    shape = "Claim gate"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

save_dual_plot(p1, "Figure2c_group_adjusted_residual_coupling_bubble", width = 11, height = 7.5)

p2 <- ggplot(
  resid_results,
  aes(x = raw_deoverlapped_rho, y = group_adjusted_rho)
) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  geom_point(aes(shape = claim_gate), alpha = 0.75, size = 2.2) +
  facet_wrap(~ cohort) +
  theme_bw(base_size = 10) +
  labs(
    title = "Raw de-overlapped versus group-adjusted coupling",
    subtitle = "Large drops after group adjustment indicate state-driven coupling",
    x = "Raw de-overlapped Spearman rho",
    y = "Group-adjusted residual Spearman rho",
    shape = "Claim gate"
  ) +
  theme(
    strip.text = element_text(face = "bold"),
    legend.position = "bottom"
  )

save_dual_plot(p2, "Figure2c_raw_vs_group_adjusted_rho", width = 9.5, height = 5.5)

within_plot <- within_results[
  within_results$within_group_status == "ok",
  ,
  drop = FALSE
]

if (nrow(within_plot) > 0) {
  within_plot$program_label <- factor(
    within_plot$program_label,
    levels = rev(selected_program_order)
  )
  
  within_plot$module_label <- factor(
    within_plot$module_label,
    levels = pretty_module(selected_module_vec)
  )
  
  within_plot$minus_log10_p <- -log10(within_plot$within_group_p)
  within_plot$minus_log10_p[!is.finite(within_plot$minus_log10_p)] <- NA_real_
  
  p3 <- ggplot(
    within_plot,
    aes(x = module_label, y = program_label)
  ) +
    geom_point(
      aes(
        size = minus_log10_p,
        fill = within_group_rho,
        shape = within_group_gate
      ),
      color = "grey20",
      alpha = 0.85
    ) +
    scale_fill_gradient2(
      low = "#3B6FB6",
      mid = "white",
      high = "#D6604D",
      midpoint = 0,
      name = "Within-group\nSpearman rho"
    ) +
    facet_grid(locked_group ~ cohort) +
    theme_bw(base_size = 8) +
    labs(
      title = "Within-group program-module coupling audit",
      subtitle = "Shown only for groups with sufficient sample size",
      x = NULL,
      y = NULL,
      size = "-log10(P)",
      shape = "Within-group gate"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    )
  
  save_dual_plot(p3, "Figure2c_within_group_coupling_audit", width = 12, height = 9)
} else {
  log_msg("[INFO] No within-group correlations had sufficient sample size/status='ok' for plotting.")
}

############################################################
# Step 6. Recommendation
############################################################

log_msg("[STEP 6] Writing final Figure 2c claim decision...")

if (n_strong_total >= 10) {
  recommendation <- "KEEP_FIGURE2C_AS_MAIN_GROUP_ADJUSTED_COUPLING_PANEL"
  reason <- paste(
    "A substantial number of curated program-module pairs retain group-adjusted coupling.",
    "Figure 2c can claim de-overlapped and group-adjusted coupling."
  )
  allowed_claim <- "de-overlapped and group-adjusted program-module coupling"
} else if ((n_strong_total + n_nominal_total) >= 10) {
  recommendation <- "KEEP_FIGURE2C_AS_MAIN_WITH_SOFTENED_GROUP_ADJUSTED_LANGUAGE"
  reason <- paste(
    "Some group-adjusted coupling remains, but strict support is limited.",
    "Figure 2c can stay if wording is softened and raw/state-driven limitations are explicit."
  )
  allowed_claim <- "partly group-adjusted program-module coupling; exploratory"
} else if (n_raw_only_total >= 10) {
  recommendation <- "DOWNGRADE_FIGURE2C_TO_STATE_LEVEL_OR_SUPPLEMENT"
  reason <- paste(
    "Most coupling appears raw de-overlapped only and may be driven by treatment/disease state.",
    "Do not present this as independent within-state regulatory coupling."
  )
  allowed_claim <- "state-level program-module co-remodeling, not independent coupling"
} else {
  recommendation <- "REMOVE_OR_SUPPLEMENT_FIGURE2C"
  reason <- paste(
    "Group-adjusted and raw de-overlapped coupling support is too weak for a main figure.",
    "Keep treatment-axis remodeling only."
  )
  allowed_claim <- "no main Figure 2c claim"
}

summary_df <- data.frame(
  item = c(
    "curated_pairs_tested",
    "strong_group_adjusted_coupling_rows",
    "nominal_group_adjusted_coupling_rows",
    "raw_deoverlapped_only_state_driven_possible_rows",
    "weak_or_no_coupling_rows",
    "recommendation",
    "allowed_claim"
  ),
  value = c(
    n_tested_total,
    n_strong_total,
    n_nominal_total,
    n_raw_only_total,
    n_weak_total,
    recommendation,
    allowed_claim
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "05_Figure2c_group_adjusted_coupling_summary.csv")
write_csv_safe(summary_df, "Figure2c_group_adjusted_coupling_summary.csv", out_dir = TABLE_DIR)

manuscript_text <- c(
  "FIGURE 2C GROUP-ADJUSTED COUPLING CLAIM DECISION",
  make_line("="),
  paste0("Recommendation: ", recommendation),
  paste0("Reason: ", reason),
  "",
  "Allowed claim:",
  paste0("- ", allowed_claim),
  "",
  "If Figure 2c is kept in main:",
  "- State explicitly that direct program-module gene overlap was removed.",
  "- State explicitly whether group-adjusted residual coupling persisted.",
  "- Do not call this TF activity.",
  "- Do not call this causality.",
  "",
  "Forbidden wording:",
  "- independent regulatory mechanism was validated",
  "- causal regulatory control",
  "- TF activity explains CFVI",
  "- therapeutic regulator identified",
  "",
  "Suggested cautious wording if group-adjusted coupling persists:",
  paste(
    "After removing direct module genes from each Hallmark program and adjusting scores for locked treatment/disease group,",
    "selected regulatory/metabolic programs retained residual coupling with ferroptosis-redox modules,",
    "supporting coordinated transcriptional architecture rather than a simple gene-overlap artifact."
  ),
  "",
  "Suggested cautious wording if group-adjusted coupling collapses:",
  paste(
    "De-overlapped program-module correlations were largely attenuated after treatment/disease-group adjustment,",
    "indicating that this layer primarily reflects state-level co-remodeling rather than independent within-state coupling."
  ),
  make_line("=")
)

writeLines(
  manuscript_text,
  file.path(OUT_DIR, "06_Figure2c_group_adjusted_claim_text.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "06_Figure2c_group_adjusted_claim_text.txt")))

report_lines <- c(
  "FIGURE 2 GROUP-ADJUSTED COUPLING AUDIT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Why this was run",
  "   - De-overlapped correlations remove gene overlap but not group-state confounding.",
  "   - This audit tests residual coupling after adjusting both scores for locked group.",
  "",
  "2) Output status",
  paste0("   - curated pairs tested: ", n_tested_total),
  paste0("   - strong group-adjusted rows: ", n_strong_total),
  paste0("   - nominal group-adjusted rows: ", n_nominal_total),
  paste0("   - raw-only/state-driven possible rows: ", n_raw_only_total),
  paste0("   - weak/no coupling rows: ", n_weak_total),
  "",
  "3) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "4) Files to send back",
  "   - Full console output",
  "   - 05_Figure2c_group_adjusted_coupling_summary.csv",
  "   - 06_Figure2c_group_adjusted_claim_text.txt",
  "   - 01_group_adjusted_residual_coupling_results.csv",
  "   - 02_within_group_coupling_results.csv",
  "   - 03_group_adjusted_claim_gate_by_cohort.csv",
  "   - PNG previews from results/manuscript_figures/Figure2_group_adjusted_coupling/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "07_next_step_Figure2_group_adjusted_coupling_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "07_next_step_Figure2_group_adjusted_coupling_decision.txt")))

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
log_msg("FIGURE 2 GROUP-ADJUSTED COUPLING AUDIT COMPLETE")
log_msg("Curated pairs tested: ", n_tested_total)
log_msg("Strong group-adjusted rows: ", n_strong_total)
log_msg("Nominal group-adjusted rows: ", n_nominal_total)
log_msg("Raw-only/state-driven possible rows: ", n_raw_only_total)
log_msg("Weak/no coupling rows: ", n_weak_total)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "05_Figure2c_group_adjusted_coupling_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "06_Figure2c_group_adjusted_claim_text.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "07_next_step_Figure2_group_adjusted_coupling_decision.txt"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "01_group_adjusted_residual_coupling_results.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "02_within_group_coupling_results.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "03_group_adjusted_claim_gate_by_cohort.csv"), "\n", sep = "")
cat("7) PNG previews from: ", FIG_DIR, "\n\n", sep = "")