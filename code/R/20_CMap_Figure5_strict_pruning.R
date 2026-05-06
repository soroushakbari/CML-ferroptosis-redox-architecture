############################################################
# 38_CMap_Figure5_strict_pruning_package.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Convert broad CMap/LINCS class-level synthesis into a strict,
#   manuscript-usable Figure 5 candidate package.
#
# Why:
#   Script 37 showed strong class-level coherence, but 17 "main"
#   candidate classes are too broad. A high-impact manuscript needs
#   a compact, biologically disciplined perturbational layer, not a
#   giant list of anti-cancer drug classes.
#
# Output:
#   - strict class-pruning table
#   - main Figure 5 selected classes
#   - supplement-only / excluded class table
#   - per-query evidence table for selected classes
#   - compact Figure 5 draft
#   - caption draft and final decision
#
# Claim boundary:
#   Perturbational connectivity support only.
#   No drug validation. No repurposing claim. No therapeutic advice.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

IN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_CLUE_class_level_synthesis"
)

PLACEMENT_FILE <- file.path(IN_DIR, "08_CMap_candidate_main_or_supplement_table.csv")
COHERENCE_FILE <- file.path(IN_DIR, "06_cross_signature_class_coherence_table.csv")
PER_QUERY_FILE <- file.path(IN_DIR, "05_per_query_mechanistic_class_summary.csv")
CANDIDATE_FILE <- file.path(IN_DIR, "04_directionally_relevant_compound_candidates.csv")

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_Figure5_strict_pruning_package"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "CMap_Figure5_strict_pruning_package"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "CMap_Figure5_strict_pruning"
)

PROCESSED_DIR <- file.path(
  ROOT,
  "data_processed",
  "CMap_LINCS",
  "Figure5_strict_pruning"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)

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

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) {
    stop_clear(paste0("Missing input file:\n", path))
  }
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

collapse_limited <- function(x, n = 12, max_chars = 500) {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & x != "" & x != "NA" & x != "-666"]
  if (length(x) == 0) return(NA_character_)
  y <- paste(head(x, n), collapse = "; ")
  if (nchar(y) > max_chars) y <- paste0(substr(y, 1, max_chars), "...")
  y
}

LOG_FILE <- file.path(OUT_DIR, "99_CMap_Figure5_strict_pruning_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

log_msg(make_line("="))
log_msg("CMap FIGURE 5 STRICT PRUNING PACKAGE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("IN_DIR: ", IN_DIR)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Step 1. Load inputs
############################################################

log_msg("[STEP 1] Loading CMap class-level synthesis outputs...")

placement <- safe_read_csv(PLACEMENT_FILE)
coherence <- safe_read_csv(COHERENCE_FILE)
per_query <- safe_read_csv(PER_QUERY_FILE)
candidates <- safe_read_csv(CANDIDATE_FILE)

log_msg("[INFO] placement rows: ", nrow(placement))
log_msg("[INFO] coherence rows: ", nrow(coherence))
log_msg("[INFO] per-query class rows: ", nrow(per_query))
log_msg("[INFO] directionally relevant candidate rows: ", nrow(candidates))

required_placement <- c(
  "manual_mechanistic_class",
  "mechanistic_bucket",
  "coherence_tier",
  "n_queries_present",
  "total_compounds_across_queries",
  "total_known_moa_compounds",
  "best_abs_score_across_queries",
  "recommended_placement"
)

missing_cols <- setdiff(required_placement, colnames(placement))
if (length(missing_cols) > 0) {
  stop_clear(paste0("Placement table missing columns: ", paste(missing_cols, collapse = ", ")))
}

############################################################
# Step 2. Manual strict curation map
############################################################

log_msg("[STEP 2] Applying strict biological curation map...")

curation <- data.frame(
  manual_mechanistic_class = c(
    "ABL_SRC_TKI_related",
    "redox_ferroptosis_iron",
    "mitochondrial_OXPHOS",
    "proteasome_proteostasis",
    "HSP90_chaperone",
    "PI3K_AKT_mTOR",
    "MAPK_MEK_RAF_ERK",
    "JAK_STAT",
    "HDAC_epigenetic",
    "epigenetic_DNMT_BET",
    "RTK_multikinase",
    "apoptosis_BCL_family",
    "autophagy_lysosome",
    "glucocorticoid_NR3C1",
    "EGFR_ERBB",
    "cell_cycle_CDK_AURK_PLK",
    "DNA_damage_topoisomerase",
    "microtubule_spindle"
  ),
  strict_relevance_tier = c(
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "primary_keep",
    "secondary_keep",
    "secondary_keep",
    "secondary_keep",
    "supplement_only",
    "supplement_only",
    "supplement_only",
    "supplement_only",
    "generic_cytotoxic_demote",
    "generic_cytotoxic_demote",
    "generic_cytotoxic_demote"
  ),
  rationale = c(
    "Directly anchors CML/TKI biology and validates that the perturbational layer can recover kinase pressure relevant to BCR-ABL/SRC signaling.",
    "Directly aligned with ferroptosis-redox manuscript premise.",
    "Supports redox-metabolic and mitochondrial stress remodeling linked to ferroptosis sensitivity.",
    "Mechanistically relevant stress-adaptation axis; plausible with treatment/remodeling biology.",
    "Relevant chaperone/proteostasis axis in CML kinase stress and TKI response biology.",
    "Relevant survival/metabolic kinase pathway; plausible mediator of redox remodeling.",
    "Relevant kinase signaling axis downstream/parallel to oncogenic stress and treatment remodeling.",
    "Relevant inflammatory/cytokine kinase signaling axis in myeloid leukemia biology.",
    "Chromatin/stress-state modifier; useful but not central enough for hero status.",
    "Chromatin/DNMT/BET class; biologically interesting but secondary.",
    "Contains relevant multikinase/TKI biology but less specific than ABL/SRC class.",
    "Survival/apoptosis support, but not core ferroptosis-redox architecture.",
    "Stress-adaptation support, but class annotation is broad and noisy.",
    "Lineage/survival signal; clinically familiar but not central to ferroptosis-redox story.",
    "Generic RTK oncology class; not CML-specific enough for main panel.",
    "Generic anti-proliferative/cell-cycle toxicity; demote to avoid association-only cytotoxicity narrative.",
    "Generic DNA-damage cytotoxicity; demote from main because it weakens mechanism-specific framing.",
    "Generic cytoskeletal cytotoxicity; demote from main."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(curation, "01_manual_CMap_class_curation_map.csv")
write_csv_safe(curation, "manual_CMap_class_curation_map.csv", out_dir = TABLE_DIR)

placement2 <- merge(
  placement,
  curation,
  by = "manual_mechanistic_class",
  all.x = TRUE,
  sort = FALSE
)

placement2$strict_relevance_tier[is.na(placement2$strict_relevance_tier)] <- "unmapped_review_required"
placement2$rationale[is.na(placement2$rationale)] <- "No manual curation rule assigned; do not use in main figure without review."

############################################################
# Step 3. Strict scoring and placement
############################################################

log_msg("[STEP 3] Computing strict manuscript placement score...")

placement2$total_compounds_across_queries <- suppressWarnings(as.numeric(placement2$total_compounds_across_queries))
placement2$total_known_moa_compounds <- suppressWarnings(as.numeric(placement2$total_known_moa_compounds))
placement2$best_abs_score_across_queries <- suppressWarnings(as.numeric(placement2$best_abs_score_across_queries))
placement2$n_queries_present <- suppressWarnings(as.numeric(placement2$n_queries_present))

tier_score <- c(
  primary_keep = 4,
  secondary_keep = 3,
  supplement_only = 2,
  generic_cytotoxic_demote = 0,
  unmapped_review_required = 0
)

coherence_score <- c(
  Tier1_three_signature_coherent = 3,
  Tier2_primary_pair_coherent = 2,
  Tier3_supportive_pair_only = 1,
  Tier4_single_signature_only = 0
)

placement2$strict_tier_score <- unname(tier_score[placement2$strict_relevance_tier])
placement2$strict_tier_score[is.na(placement2$strict_tier_score)] <- 0

placement2$coherence_score <- unname(coherence_score[placement2$coherence_tier])
placement2$coherence_score[is.na(placement2$coherence_score)] <- 0

placement2$known_moa_score <- ifelse(
  placement2$total_known_moa_compounds >= 20, 2,
  ifelse(placement2$total_known_moa_compounds >= 5, 1, 0)
)

placement2$score_strength_score <- ifelse(
  placement2$best_abs_score_across_queries >= 1.8, 2,
  ifelse(placement2$best_abs_score_across_queries >= 1.5, 1, 0)
)

placement2$strict_main_score <- placement2$strict_tier_score +
  placement2$coherence_score +
  placement2$known_moa_score +
  placement2$score_strength_score

placement2$final_strict_placement <- ifelse(
  placement2$strict_relevance_tier == "primary_keep" &
    placement2$coherence_tier == "Tier1_three_signature_coherent" &
    placement2$total_known_moa_compounds >= 5,
  "main_Figure5_selected",
  ifelse(
    placement2$strict_relevance_tier %in% c("secondary_keep", "supplement_only") &
      placement2$n_queries_present >= 2,
    "supplement_or_minor_text",
    "demote_or_exclude"
  )
)

placement2 <- placement2[
  order(
    -placement2$strict_main_score,
    placement2$final_strict_placement,
    -placement2$total_known_moa_compounds
  ),
  ,
  drop = FALSE
]

write_csv_safe(placement2, "02_CMap_strict_class_pruning_full_table.csv")
write_csv_safe(placement2, "CMap_strict_class_pruning_full_table.csv", out_dir = TABLE_DIR)

############################################################
# Step 4. Main selected classes
############################################################

log_msg("[STEP 4] Selecting compact main Figure 5 classes...")

main_selected <- placement2[
  placement2$final_strict_placement == "main_Figure5_selected",
  ,
  drop = FALSE
]

# Cap main panel to avoid an ugly omnibus figure.
# Keep the best 8, but force ABL/redox/mito/proteostasis if present.
force_keep <- c(
  "ABL_SRC_TKI_related",
  "redox_ferroptosis_iron",
  "mitochondrial_OXPHOS",
  "proteasome_proteostasis",
  "HSP90_chaperone"
)

forced <- main_selected[main_selected$manual_mechanistic_class %in% force_keep, , drop = FALSE]
remaining <- main_selected[!main_selected$manual_mechanistic_class %in% force_keep, , drop = FALSE]
remaining <- remaining[order(-remaining$strict_main_score, -remaining$total_known_moa_compounds), , drop = FALSE]

main_selected_compact <- unique(rbind(
  forced,
  head(remaining, max(0, 8 - nrow(forced)))
))

main_selected_compact <- main_selected_compact[
  order(
    match(main_selected_compact$manual_mechanistic_class, c(
      "ABL_SRC_TKI_related",
      "redox_ferroptosis_iron",
      "mitochondrial_OXPHOS",
      "proteasome_proteostasis",
      "HSP90_chaperone",
      "PI3K_AKT_mTOR",
      "MAPK_MEK_RAF_ERK",
      "JAK_STAT",
      "HDAC_epigenetic",
      "epigenetic_DNMT_BET",
      "RTK_multikinase"
    ))
  ),
  ,
  drop = FALSE
]

write_csv_safe(main_selected_compact, "03_CMap_main_figure_selected_classes.csv")
write_csv_safe(main_selected_compact, "CMap_main_figure_selected_classes.csv", out_dir = TABLE_DIR)

supp_or_excluded <- placement2[
  !placement2$manual_mechanistic_class %in% main_selected_compact$manual_mechanistic_class,
  ,
  drop = FALSE
]

write_csv_safe(supp_or_excluded, "04_CMap_supplement_or_excluded_classes.csv")
write_csv_safe(supp_or_excluded, "CMap_supplement_or_excluded_classes.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Main selected classes: ", paste(main_selected_compact$manual_mechanistic_class, collapse = "; "))

############################################################
# Step 5. Per-query evidence for selected classes
############################################################

log_msg("[STEP 5] Building per-query evidence for selected classes...")

per_query_selected <- per_query[
  per_query$manual_mechanistic_class %in% main_selected_compact$manual_mechanistic_class,
  ,
  drop = FALSE
]

per_query_selected$query_label <- as.character(per_query_selected$query_label)

# Keep useful columns if present.
keep_cols <- intersect(
  c(
    "query_name",
    "query_label",
    "signature_id",
    "signature_role",
    "desired_direction",
    "manual_mechanistic_class",
    "mechanistic_bucket",
    "n_compounds",
    "n_known_moa_compounds",
    "best_abs_score",
    "median_abs_score",
    "best_signed_score",
    "top_compounds",
    "top_moa_or_target",
    "evidence_quality_mix"
  ),
  colnames(per_query_selected)
)

per_query_selected <- per_query_selected[, keep_cols, drop = FALSE]

write_csv_safe(per_query_selected, "05_CMap_selected_classes_per_query_evidence.csv")
write_csv_safe(per_query_selected, "CMap_selected_classes_per_query_evidence.csv", out_dir = TABLE_DIR)

############################################################
# Step 6. Candidate top compounds for supplement
############################################################

log_msg("[STEP 6] Building selected-class top compound supplement table...")

candidates_selected <- candidates[
  candidates$manual_mechanistic_class %in% main_selected_compact$manual_mechanistic_class,
  ,
  drop = FALSE
]

candidates_selected$strongest_abs_score <- suppressWarnings(as.numeric(candidates_selected$strongest_abs_score))

candidates_selected <- candidates_selected[
  order(
    candidates_selected$manual_mechanistic_class,
    candidates_selected$query_name,
    -candidates_selected$strongest_abs_score
  ),
  ,
  drop = FALSE
]

top_compounds_selected <- do.call(
  rbind,
  lapply(
    split(candidates_selected, paste(candidates_selected$manual_mechanistic_class, candidates_selected$query_name, sep = "||")),
    function(d) head(d, 20)
  )
)

write_csv_safe(top_compounds_selected, "06_CMap_selected_classes_top_compounds_supplement.csv")
write_csv_safe(top_compounds_selected, "CMap_selected_classes_top_compounds_supplement.csv", out_dir = TABLE_DIR)

############################################################
# Step 7. Plot compact Figure 5 candidate
############################################################

log_msg("[STEP 7] Making compact CMap Figure 5 candidate plot...")

plot_status <- "not_attempted"

if (requireNamespace("ggplot2", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
  
  plot_df <- per_query_selected
  
  if (nrow(plot_df) > 0) {
    plot_df$query_label <- factor(
      plot_df$query_label,
      levels = c("12M TKI mimic", "Dx reversal", "1M imatinib mimic")
    )
    
    plot_df$manual_mechanistic_class <- factor(
      plot_df$manual_mechanistic_class,
      levels = rev(main_selected_compact$manual_mechanistic_class)
    )
    
    plot_df$n_compounds <- suppressWarnings(as.numeric(plot_df$n_compounds))
    plot_df$best_abs_score <- suppressWarnings(as.numeric(plot_df$best_abs_score))
    
    p1 <- ggplot(
      plot_df,
      aes(
        x = query_label,
        y = manual_mechanistic_class,
        size = n_compounds,
        fill = best_abs_score
      )
    ) +
      geom_point(shape = 21, alpha = 0.9, color = "grey25") +
      theme_bw(base_size = 10) +
      labs(
        title = "Perturbational class coherence",
        subtitle = "Directionally relevant CMap/LINCS connectivity; strict mechanism-oriented pruning",
        x = NULL,
        y = NULL,
        size = "Compounds",
        fill = "Best |score|"
      ) +
      theme(
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1),
        legend.position = "right"
      )
    
    # Small companion barplot: total known-MoA compounds across selected classes.
    bar_df <- main_selected_compact
    bar_df$manual_mechanistic_class <- factor(
      bar_df$manual_mechanistic_class,
      levels = rev(main_selected_compact$manual_mechanistic_class)
    )
    bar_df$total_known_moa_compounds <- suppressWarnings(as.numeric(bar_df$total_known_moa_compounds))
    
    p2 <- ggplot(
      bar_df,
      aes(
        x = total_known_moa_compounds,
        y = manual_mechanistic_class
      )
    ) +
      geom_col(alpha = 0.85) +
      theme_bw(base_size = 10) +
      labs(
        title = "Known-MoA support",
        x = "Known-MoA compounds",
        y = NULL
      ) +
      theme(
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank()
      )
    
    combined <- p1 | p2
    
    png_path <- file.path(FIG_DIR, "Figure5_CMap_strict_class_coherence.png")
    pdf_path <- file.path(FIG_DIR, "Figure5_CMap_strict_class_coherence.pdf")
    
    ggplot2::ggsave(png_path, combined, width = 12, height = 5.8, dpi = 360)
    ggplot2::ggsave(pdf_path, combined, width = 12, height = 5.8, device = cairo_pdf)
    
    log_msg("[WRITE] plot: ", rel_path_safe(png_path))
    log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
    
    plot_status <- "plot_written"
  } else {
    plot_status <- "no_plot_data"
  }
} else {
  plot_status <- "ggplot2_or_patchwork_missing"
}

############################################################
# Step 8. Decision and caption
############################################################

log_msg("[STEP 8] Writing Figure 5 decision and caption...")

has_abl <- "ABL_SRC_TKI_related" %in% main_selected_compact$manual_mechanistic_class
has_redox <- "redox_ferroptosis_iron" %in% main_selected_compact$manual_mechanistic_class
has_mito <- "mitochondrial_OXPHOS" %in% main_selected_compact$manual_mechanistic_class
has_proteostasis <- any(main_selected_compact$manual_mechanistic_class %in% c("proteasome_proteostasis", "HSP90_chaperone"))
has_survival_kinase <- any(main_selected_compact$manual_mechanistic_class %in% c("PI3K_AKT_mTOR", "MAPK_MEK_RAF_ERK", "JAK_STAT"))

if (nrow(main_selected_compact) >= 5 && has_abl && has_redox && (has_mito || has_proteostasis)) {
  final_recommendation <- "USE_AS_COMPACT_FIGURE5_OR_MAIN_SUPPORTIVE_PANEL"
} else if (nrow(main_selected_compact) >= 3 && has_redox) {
  final_recommendation <- "USE_AS_SUPPLEMENT_WITH_SMALL_TEXT_MENTION"
} else {
  final_recommendation <- "DO_NOT_USE_CMAP_AS_MAIN_EVIDENCE"
}

decision_summary <- data.frame(
  item = c(
    "strict_main_selected_classes",
    "supplement_or_excluded_classes",
    "has_ABL_SRC_TKI_related",
    "has_redox_ferroptosis_iron",
    "has_mitochondrial_OXPHOS",
    "has_proteostasis_axis",
    "has_survival_kinase_axis",
    "plot_status",
    "final_recommendation"
  ),
  value = c(
    nrow(main_selected_compact),
    nrow(supp_or_excluded),
    has_abl,
    has_redox,
    has_mito,
    has_proteostasis,
    has_survival_kinase,
    plot_status,
    final_recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision_summary, "08_CMap_Figure5_strict_pruning_decision_summary.csv")
write_csv_safe(decision_summary, "CMap_Figure5_strict_pruning_decision_summary.csv", out_dir = TABLE_DIR)

caption_lines <- c(
  "Figure 5 draft caption - CMap/LINCS strict class-level perturbational connectivity",
  "",
  "CMap/LINCS individual-query analysis was performed using top-ranked genes from the diagnosis and TKI-remodeling signatures.",
  "For the diagnosis signature, negative connectivity was interpreted as candidate disease-signature reversal.",
  "For the 12-month nilotinib and 1-month imatinib treatment signatures, positive connectivity was interpreted as candidate treatment-remodeling mimicry.",
  "Only directionally relevant compound perturbagens were retained for class-level summarization.",
  "Generic cytotoxic classes were demoted from the main panel to avoid overinterpreting non-specific anti-proliferative connectivity.",
  "The final panel highlights mechanism-oriented classes with cross-signature coherence, including kinase/TKI-related, redox/ferroptosis, mitochondrial, proteostasis/chaperone, and survival-signaling axes.",
  "These data provide perturbational connectivity support only and should be interpreted as hypothesis-generating rather than therapeutic validation."
)

caption_file <- file.path(OUT_DIR, "07_Figure5_CMap_caption_draft.txt")
writeLines(caption_lines, caption_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path_safe(caption_file))

decision_lines <- c(
  "CMap FIGURE 5 STRICT PRUNING DECISION",
  make_line("="),
  paste0("Generated: ", now_chr()),
  "",
  paste0("Final recommendation: ", final_recommendation),
  "",
  "Hard interpretation:",
  if (final_recommendation == "USE_AS_COMPACT_FIGURE5_OR_MAIN_SUPPORTIVE_PANEL") {
    c(
      "CMap/LINCS is strong enough for a compact Figure 5 or a main supportive perturbational panel.",
      "Do not show all 17 classes from the broad synthesis.",
      "Use only the strict pruned classes.",
      "Generic cytotoxic classes should remain supplementary or excluded from the main story."
    )
  } else if (final_recommendation == "USE_AS_SUPPLEMENT_WITH_SMALL_TEXT_MENTION") {
    c(
      "CMap/LINCS is usable, but not strong enough for a full main figure.",
      "Use in supplement with a small Results paragraph."
    )
  } else {
    c(
      "CMap/LINCS should not be used as main evidence.",
      "Mention only if necessary in supplement or omit."
    )
  },
  "",
  "Allowed language:",
  "- perturbational connectivity support",
  "- class-level mimicry/reversal consistency",
  "- hypothesis-generating perturbational layer",
  "",
  "Forbidden language:",
  "- validated drug",
  "- repurposing evidence",
  "- therapeutic validation",
  "- causal proof",
  "- clinical recommendation",
  "",
  "Next step:",
  "Inspect Figure5_CMap_strict_class_coherence.png and the selected-class table.",
  "If visually acceptable, lock CMap as Figure 5 candidate.",
  make_line("=")
)

decision_file <- file.path(OUT_DIR, "09_next_step_CMap_Figure5_decision.txt")
writeLines(decision_lines, decision_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path_safe(decision_file))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)
log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

saveRDS(main_selected_compact, file.path(PROCESSED_DIR, "CMap_main_figure_selected_classes.rds"))
saveRDS(per_query_selected, file.path(PROCESSED_DIR, "CMap_selected_classes_per_query_evidence.rds"))
saveRDS(top_compounds_selected, file.path(PROCESSED_DIR, "CMap_selected_classes_top_compounds_supplement.rds"))

log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "CMap_main_figure_selected_classes.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "CMap_selected_classes_per_query_evidence.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "CMap_selected_classes_top_compounds_supplement.rds")))

log_msg(make_line("-"))
log_msg("CMap FIGURE 5 STRICT PRUNING PACKAGE COMPLETE")
log_msg("Main selected classes: ", nrow(main_selected_compact))
log_msg("Selected classes: ", paste(main_selected_compact$manual_mechanistic_class, collapse = "; "))
log_msg("Plot status: ", plot_status)
log_msg("Final recommendation: ", final_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) ", file.path(OUT_DIR, "08_CMap_Figure5_strict_pruning_decision_summary.csv"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "09_next_step_CMap_Figure5_decision.txt"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "03_CMap_main_figure_selected_classes.csv"), "\n", sep = "")
cat("5) PNG preview: ", file.path(FIG_DIR, "Figure5_CMap_strict_class_coherence.png"), "\n\n", sep = "")