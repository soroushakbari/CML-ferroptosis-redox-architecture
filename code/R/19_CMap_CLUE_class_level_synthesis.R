############################################################
# 37_CMap_CLUE_class_level_synthesis.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Strict class-level synthesis of CLUE/CMap perturbational
#   connectivity results after successful fast GCT parsing.
#
# Why:
#   Script 36b passed the parser gate, but its preliminary keyword
#   class summary was intentionally crude and had a vectorization bug.
#   This script performs real class-level gating.
#
# Interpretation logic:
#   - GSE279135_12M_TKI_vs_Dx:
#       positive connectivity = treatment-remodeling mimic
#   - GSE279135_Dx_vs_CTRL:
#       negative connectivity = disease-signature reversal
#   - GSE33075_1M_IM_vs_Dx:
#       positive connectivity = short-term imatinib mimic
#
# Claim boundary:
#   CMap can support perturbational coherence only.
#   It cannot prove treatment mechanism, drug repurposing, or causality.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

FAST_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_CLUE_GCT_fast_topk_decision_gate"
)

INPUT_FILE <- file.path(
  FAST_DIR,
  "05_fast_perturbagen_level_summary_top_subset.csv"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_CLUE_class_level_synthesis"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "CMap_CLUE_class_level_synthesis"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "CMap_CLUE_class_level_synthesis"
)

PROCESSED_DIR <- file.path(
  ROOT,
  "data_processed",
  "CMap_LINCS",
  "CLUE_class_level_synthesis"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)

TOP_N_PER_QUERY_FOR_CLASS <- 500
MIN_CLASS_PERTURBAGENS_PER_QUERY <- 2
MIN_TOP_SIGNATURES_FOR_TIER1 <- 3
MIN_TOP_SIGNATURES_FOR_TIER2 <- 2

QUERY_KEEP <- c(
  "CMapGSE279135TKI150",
  "CMapGSE279135Dx150",
  "CMapGSE33075IM150"
)

QUERY_LABELS <- c(
  CMapGSE279135TKI150 = "12M TKI mimic",
  CMapGSE279135Dx150  = "Dx reversal",
  CMapGSE33075IM150   = "1M imatinib mimic"
)

QUERY_ORDER <- c(
  "CMapGSE279135TKI150",
  "CMapGSE279135Dx150",
  "CMapGSE33075IM150"
)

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

collapse_limited <- function(x, n = 10, max_chars = 400) {
  x <- unique(trimws(as.character(x)))
  x <- x[!is.na(x) & x != "" & x != "NA" & x != "-666"]
  if (length(x) == 0) return(NA_character_)
  y <- paste(head(sort(x), n), collapse = "; ")
  if (nchar(y) > max_chars) y <- paste0(substr(y, 1, max_chars), "...")
  y
}

clean_unknown <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "-666", "nan", "NaN", "NULL")] <- NA_character_
  x
}

detect_perturbation_family <- function(pert_type) {
  x <- tolower(as.character(pert_type))
  out <- rep("unknown", length(x))
  
  out[grepl("trt_cp", x)] <- "compound"
  out[grepl("trt_xpr|trt_oe|trt_sh|trt_sh.cgs|trt_sh.css|trt_lig", x)] <- "genetic_or_biologic"
  out[grepl("ctl|control", x)] <- "control"
  
  out
}

# Vectorized class annotation. Keep this conservative.
classify_moa_vectorized <- function(perturbagen, moa) {
  pert <- tolower(as.character(perturbagen))
  moa2 <- tolower(as.character(moa))
  txt <- paste(pert, moa2, sep = " | ")
  
  out <- rep("other_or_unclassified", length(txt))
  
  out[grepl("imatinib|nilotinib|dasatinib|bosutinib|ponatinib|bcr.?abl|\\babl\\b|src inhibitor|abl inhibitor", txt)] <-
    "ABL_SRC_TKI_related"
  
  out[grepl("jak inhibitor|stat inhibitor|ruxolitinib|tofacitinib|baricitinib|fedratinib|jak\\b|stat\\b", txt)] <-
    "JAK_STAT"
  
  out[grepl("pi3k|akt inhibitor|mtor|rapamycin|sirolimus|everolimus|temsirolimus|wortmannin|ly294002", txt)] <-
    "PI3K_AKT_mTOR"
  
  out[grepl("mek inhibitor|raf inhibitor|erk inhibitor|mapk|trametinib|selumetinib|cobimetinib|binimetinib|vemurafenib|dabrafenib", txt)] <-
    "MAPK_MEK_RAF_ERK"
  
  out[grepl("proteasome|bortezomib|carfilzomib|ixazomib|mg-132|proteostasis|ubiquitin", txt)] <-
    "proteasome_proteostasis"
  
  out[grepl("hsp90|heat shock protein|geldanamycin|tanespimycin|alvespimycin|radicicol", txt)] <-
    "HSP90_chaperone"
  
  out[grepl("hdac|histone deacetylase|vorinostat|panobinostat|entinostat|trichostatin|romidepsin", txt)] <-
    "HDAC_epigenetic"
  
  out[grepl("dnmt|dna methyltransferase|azacitidine|decitabine|bromodomain|bet inhibitor|jq1", txt)] <-
    "epigenetic_DNMT_BET"
  
  out[grepl("topoisomerase|camptothecin|irinotecan|etoposide|doxorubicin|daunorubicin|mitoxantrone|dna damage|alkylating", txt)] <-
    "DNA_damage_topoisomerase"
  
  out[grepl("cdk|palbociclib|ribociclib|abemaciclib|dinaciclib|flavopiridol|aurora kinase|plk", txt)] <-
    "cell_cycle_CDK_AURK_PLK"
  
  out[grepl("tubulin|microtubule|paclitaxel|docetaxel|vincristine|vinblastine|nocodazole|colchicine", txt)] <-
    "microtubule_spindle"
  
  out[grepl("mitochond|oxidative phosphorylation|oxphos|complex i|complex iii|electron transport|rotenone|antimycin|oligomycin", txt)] <-
    "mitochondrial_OXPHOS"
  
  out[grepl("ros|reactive oxygen|redox|glutathione|gsh|nrf2|keap1|ferropt|iron|erastin|rsl3|xanthine oxidase|oxypurinol", txt)] <-
    "redox_ferroptosis_iron"
  
  out[grepl("glucocorticoid|dexamethasone|prednisolone|prednisone|nr3c1", txt)] <-
    "glucocorticoid_NR3C1"
  
  out[grepl("egfr|erbb|lapatinib|gefitinib|erlotinib|afatinib|neratinib|canertinib", txt)] <-
    "EGFR_ERBB"
  
  out[grepl("vegfr|pdgfr|fgfr|sorafenib|sunitinib|pazopanib|axitinib|cediranib", txt)] <-
    "RTK_multikinase"
  
  out[grepl("bcl|navitoclax|venetoclax|abt-737|apoptosis", txt)] <-
    "apoptosis_BCL_family"
  
  out[grepl("autophagy|chloroquine|hydroxychloroquine|lysosome|protease inhibitor", txt)] <-
    "autophagy_lysosome"
  
  out
}

class_to_mechanistic_bucket <- function(class_name) {
  x <- as.character(class_name)
  out <- rep("other_or_unclassified", length(x))
  
  out[x %in% c("ABL_SRC_TKI_related", "RTK_multikinase", "EGFR_ERBB", "MAPK_MEK_RAF_ERK", "JAK_STAT", "PI3K_AKT_mTOR")] <-
    "kinase_signaling"
  
  out[x %in% c("proteasome_proteostasis", "HSP90_chaperone", "autophagy_lysosome")] <-
    "proteostasis_stress_adaptation"
  
  out[x %in% c("redox_ferroptosis_iron", "mitochondrial_OXPHOS")] <-
    "redox_mitochondrial_metabolism"
  
  out[x %in% c("DNA_damage_topoisomerase", "cell_cycle_CDK_AURK_PLK", "microtubule_spindle")] <-
    "proliferation_DNA_damage"
  
  out[x %in% c("HDAC_epigenetic", "epigenetic_DNMT_BET")] <-
    "chromatin_epigenetic"
  
  out[x %in% c("glucocorticoid_NR3C1", "apoptosis_BCL_family")] <-
    "lineage_survival_apoptosis"
  
  out
}

LOG_FILE <- file.path(OUT_DIR, "99_CMap_class_level_synthesis_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

log_msg(make_line("="))
log_msg("CMap/CLUE CLASS-LEVEL SYNTHESIS")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("INPUT_FILE: ", INPUT_FILE)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Step 1. Load fast perturbagen table
############################################################

log_msg("[STEP 1] Loading fast perturbagen-level table...")

if (!file.exists(INPUT_FILE)) {
  stop_clear(paste0("Missing input:\n", INPUT_FILE))
}

df <- utils::read.csv(INPUT_FILE, stringsAsFactors = FALSE, check.names = FALSE)

required_cols <- c(
  "query_name",
  "perturbagen",
  "signature_id",
  "signature_role",
  "query_size",
  "desired_direction",
  "moa_or_target_collapsed",
  "perturbagen_type_collapsed",
  "n_top_subset_rows",
  "n_cell_contexts_top_subset",
  "median_connectivity_score_top_subset",
  "strongest_abs_connectivity_score",
  "strongest_abs_score",
  "direction_of_strongest",
  "directionally_relevant_strongest",
  "interpretation_strongest"
)

missing_cols <- setdiff(required_cols, colnames(df))
if (length(missing_cols) > 0) {
  stop_clear(paste0("Missing required columns: ", paste(missing_cols, collapse = ", ")))
}

df$query_name <- as.character(df$query_name)
df$perturbagen <- as.character(df$perturbagen)
df$signature_id <- as.character(df$signature_id)
df$signature_role <- as.character(df$signature_role)
df$query_size <- as.integer(df$query_size)
df$desired_direction <- as.character(df$desired_direction)
df$moa_or_target_collapsed <- clean_unknown(df$moa_or_target_collapsed)
df$perturbagen_type_collapsed <- clean_unknown(df$perturbagen_type_collapsed)
df$n_top_subset_rows <- suppressWarnings(as.numeric(df$n_top_subset_rows))
df$n_cell_contexts_top_subset <- suppressWarnings(as.numeric(df$n_cell_contexts_top_subset))
df$median_connectivity_score_top_subset <- suppressWarnings(as.numeric(df$median_connectivity_score_top_subset))
df$strongest_abs_connectivity_score <- suppressWarnings(as.numeric(df$strongest_abs_connectivity_score))
df$strongest_abs_score <- suppressWarnings(as.numeric(df$strongest_abs_score))
df$directionally_relevant_strongest <- as.logical(df$directionally_relevant_strongest)

df <- df[
  df$query_name %in% QUERY_KEEP &
    df$query_size == 150 &
    !is.na(df$perturbagen) &
    df$perturbagen != "" &
    is.finite(df$strongest_abs_score),
  ,
  drop = FALSE
]

df$query_label <- unname(QUERY_LABELS[df$query_name])
df$query_label <- factor(df$query_label, levels = unname(QUERY_LABELS[QUERY_ORDER]))

write_csv_safe(df, "01_loaded_top150_perturbagen_table.csv")
write_csv_safe(df, "loaded_top150_perturbagen_table.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Top150 perturbagen rows loaded: ", nrow(df))
log_msg("[INFO] Queries represented: ", paste(unique(df$query_name), collapse = "; "))

############################################################
# Step 2. Annotate perturbation family and class
############################################################

log_msg("[STEP 2] Annotating perturbagen family and mechanistic class...")

df$perturbation_family <- detect_perturbation_family(df$perturbagen_type_collapsed)
df$manual_mechanistic_class <- classify_moa_vectorized(
  perturbagen = df$perturbagen,
  moa = df$moa_or_target_collapsed
)
df$mechanistic_bucket <- class_to_mechanistic_bucket(df$manual_mechanistic_class)

df$has_known_moa <- !is.na(df$moa_or_target_collapsed)
df$is_compound <- df$perturbation_family == "compound"
df$is_directionally_relevant <- df$directionally_relevant_strongest == TRUE

df$is_unknown_or_weak_class <- df$manual_mechanistic_class == "other_or_unclassified"

write_csv_safe(df, "02_annotated_top150_perturbagen_table.csv")
write_csv_safe(df, "annotated_top150_perturbagen_table.csv", out_dir = TABLE_DIR)

class_audit <- aggregate(
  perturbagen ~ query_name + perturbation_family + manual_mechanistic_class + mechanistic_bucket,
  data = df,
  FUN = length
)
names(class_audit)[names(class_audit) == "perturbagen"] <- "n_rows"

write_csv_safe(class_audit, "03_class_annotation_audit_all_rows.csv")

############################################################
# Step 3. Build strict directionally relevant candidate table
############################################################

log_msg("[STEP 3] Building strict directionally relevant candidate table...")

candidate <- df[
  df$is_directionally_relevant &
    df$is_compound,
  ,
  drop = FALSE
]

# Keep known MoA rows as stronger; unknown compounds can remain but will be downgraded.
candidate$evidence_quality_flag <- ifelse(
  candidate$has_known_moa & !candidate$is_unknown_or_weak_class,
  "compound_known_moa_classified",
  ifelse(
    candidate$has_known_moa,
    "compound_known_moa_unclassified",
    "compound_unknown_moa"
  )
)

candidate <- candidate[
  order(
    candidate$query_name,
    candidate$is_unknown_or_weak_class,
    -candidate$strongest_abs_score
  ),
  ,
  drop = FALSE
]

write_csv_safe(candidate, "04_directionally_relevant_compound_candidates.csv")
write_csv_safe(candidate, "directionally_relevant_compound_candidates.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Directionally relevant compound candidates: ", nrow(candidate))

############################################################
# Step 4. Per-query class summary
############################################################

log_msg("[STEP 4] Building per-query class summary...")

if (nrow(candidate) > 0) {
  split_key <- paste(candidate$query_name, candidate$manual_mechanistic_class, sep = "||")
  
  per_query_class <- do.call(
    rbind,
    lapply(split(candidate, split_key), function(d) {
      data.frame(
        query_name = unique(d$query_name)[1],
        query_label = as.character(unique(d$query_label)[1]),
        signature_id = unique(d$signature_id)[1],
        signature_role = unique(d$signature_role)[1],
        desired_direction = unique(d$desired_direction)[1],
        manual_mechanistic_class = unique(d$manual_mechanistic_class)[1],
        mechanistic_bucket = unique(d$mechanistic_bucket)[1],
        n_compounds = length(unique(d$perturbagen)),
        n_known_moa_compounds = length(unique(d$perturbagen[d$has_known_moa])),
        n_cell_contexts_total_top_subset = sum(d$n_cell_contexts_top_subset, na.rm = TRUE),
        best_abs_score = max(d$strongest_abs_score, na.rm = TRUE),
        median_abs_score = median(d$strongest_abs_score, na.rm = TRUE),
        best_signed_score = d$strongest_abs_connectivity_score[which.max(d$strongest_abs_score)],
        top_compounds = collapse_limited(d$perturbagen[order(-d$strongest_abs_score)], n = 15),
        top_moa_or_target = collapse_limited(d$moa_or_target_collapsed, n = 12),
        evidence_quality_mix = collapse_limited(d$evidence_quality_flag, n = 5),
        stringsAsFactors = FALSE
      )
    })
  )
  
  per_query_class <- per_query_class[
    order(
      per_query_class$query_name,
      per_query_class$manual_mechanistic_class == "other_or_unclassified",
      -per_query_class$best_abs_score
    ),
    ,
    drop = FALSE
  ]
} else {
  per_query_class <- data.frame()
}

write_csv_safe(per_query_class, "05_per_query_mechanistic_class_summary.csv")
write_csv_safe(per_query_class, "per_query_mechanistic_class_summary.csv", out_dir = TABLE_DIR)

############################################################
# Step 5. Cross-signature class coherence
############################################################

log_msg("[STEP 5] Building cross-signature class coherence table...")

valid_class_rows <- per_query_class[
  per_query_class$manual_mechanistic_class != "other_or_unclassified" &
    per_query_class$n_compounds >= MIN_CLASS_PERTURBAGENS_PER_QUERY,
  ,
  drop = FALSE
]

if (nrow(valid_class_rows) > 0) {
  class_names <- sort(unique(valid_class_rows$manual_mechanistic_class))
  
  coherence_rows <- lapply(class_names, function(cls) {
    d <- valid_class_rows[valid_class_rows$manual_mechanistic_class == cls, , drop = FALSE]
    
    present_queries <- unique(d$query_name)
    present_labels <- unique(d$query_label)
    
    has_TKI <- "CMapGSE279135TKI150" %in% present_queries
    has_Dx <- "CMapGSE279135Dx150" %in% present_queries
    has_IM <- "CMapGSE33075IM150" %in% present_queries
    
    tier <- if (has_TKI && has_Dx && has_IM) {
      "Tier1_three_signature_coherent"
    } else if ((has_TKI && has_Dx) || (has_TKI && has_IM)) {
      "Tier2_primary_pair_coherent"
    } else if (has_Dx && has_IM) {
      "Tier3_supportive_pair_only"
    } else {
      "Tier4_single_signature_only"
    }
    
    data.frame(
      manual_mechanistic_class = cls,
      mechanistic_bucket = collapse_limited(d$mechanistic_bucket, n = 3),
      coherence_tier = tier,
      n_queries_present = length(present_queries),
      present_query_labels = paste(present_labels, collapse = "; "),
      present_TKI_mimic = has_TKI,
      present_Dx_reversal = has_Dx,
      present_IM_mimic = has_IM,
      total_compounds_across_queries = sum(d$n_compounds, na.rm = TRUE),
      total_known_moa_compounds = sum(d$n_known_moa_compounds, na.rm = TRUE),
      best_abs_score_across_queries = max(d$best_abs_score, na.rm = TRUE),
      median_abs_score_across_queries = median(d$median_abs_score, na.rm = TRUE),
      top_compounds_across_queries = collapse_limited(unlist(strsplit(paste(d$top_compounds, collapse = "; "), ";\\s*")), n = 20),
      top_moa_or_target_across_queries = collapse_limited(unlist(strsplit(paste(d$top_moa_or_target, collapse = "; "), ";\\s*")), n = 18),
      stringsAsFactors = FALSE
    )
  })
  
  coherence <- do.call(rbind, coherence_rows)
  
  tier_order <- c(
    Tier1_three_signature_coherent = 1,
    Tier2_primary_pair_coherent = 2,
    Tier3_supportive_pair_only = 3,
    Tier4_single_signature_only = 4
  )
  
  coherence$tier_order <- unname(tier_order[coherence$coherence_tier])
  
  coherence <- coherence[
    order(
      coherence$tier_order,
      -coherence$total_known_moa_compounds,
      -coherence$best_abs_score_across_queries
    ),
    ,
    drop = FALSE
  ]
} else {
  coherence <- data.frame()
}

write_csv_safe(coherence, "06_cross_signature_class_coherence_table.csv")
write_csv_safe(coherence, "cross_signature_class_coherence_table.csv", out_dir = TABLE_DIR)

############################################################
# Step 6. Candidate placement table
############################################################

log_msg("[STEP 6] Building CMap placement candidate table...")

if (nrow(coherence) > 0) {
  placement <- coherence
  
  placement$recommended_placement <- ifelse(
    placement$coherence_tier %in% c("Tier1_three_signature_coherent", "Tier2_primary_pair_coherent") &
      placement$total_known_moa_compounds >= 5 &
      placement$manual_mechanistic_class != "other_or_unclassified",
    "main_or_compact_main_panel_candidate",
    ifelse(
      placement$coherence_tier %in% c("Tier1_three_signature_coherent", "Tier2_primary_pair_coherent", "Tier3_supportive_pair_only"),
      "supplementary_candidate",
      "do_not_highlight"
    )
  )
  
  placement$allowed_claim_language <- ifelse(
    placement$recommended_placement == "main_or_compact_main_panel_candidate",
    "Class-level perturbational connectivity supports therapy-remodeling/reversal consistency; hypothesis-generating only.",
    ifelse(
      placement$recommended_placement == "supplementary_candidate",
      "Supportive perturbational class signal; supplement only; no therapeutic claim.",
      "Do not interpret as a manuscript claim."
    )
  )
} else {
  placement <- data.frame()
}

write_csv_safe(placement, "08_CMap_candidate_main_or_supplement_table.csv")
write_csv_safe(placement, "CMap_candidate_main_or_supplement_table.csv", out_dir = TABLE_DIR)

############################################################
# Step 7. Optional simple plots
############################################################

log_msg("[STEP 7] Making lightweight class-level plots if ggplot2 is available...")

if (requireNamespace("ggplot2", quietly = TRUE) && nrow(per_query_class) > 0) {
  library(ggplot2)
  
  plot_df <- per_query_class[
    per_query_class$manual_mechanistic_class != "other_or_unclassified" &
      per_query_class$n_compounds >= MIN_CLASS_PERTURBAGENS_PER_QUERY,
    ,
    drop = FALSE
  ]
  
  if (nrow(plot_df) > 0) {
    plot_df$query_label <- factor(plot_df$query_label, levels = unname(QUERY_LABELS[QUERY_ORDER]))
    
    # Keep top classes by cross-signature presence and score.
    top_classes <- unique(head(coherence$manual_mechanistic_class, 12))
    plot_df <- plot_df[plot_df$manual_mechanistic_class %in% top_classes, , drop = FALSE]
    
    p <- ggplot(
      plot_df,
      aes(
        x = query_label,
        y = reorder(manual_mechanistic_class, best_abs_score),
        size = n_compounds,
        fill = best_abs_score
      )
    ) +
      geom_point(shape = 21, alpha = 0.85) +
      theme_bw(base_size = 10) +
      labs(
        title = "CMap/LINCS class-level perturbational connectivity",
        subtitle = "Directionally relevant compound classes; main interpretation requires cross-signature coherence",
        x = NULL,
        y = NULL,
        size = "Compounds",
        fill = "Best |score|"
      ) +
      theme(
        plot.title = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 25, hjust = 1)
      )
    
    png_path <- file.path(FIG_DIR, "CMap_class_level_coherence_bubble.png")
    pdf_path <- file.path(FIG_DIR, "CMap_class_level_coherence_bubble.pdf")
    
    ggplot2::ggsave(png_path, p, width = 8.5, height = 5.4, dpi = 360)
    ggplot2::ggsave(pdf_path, p, width = 8.5, height = 5.4, device = cairo_pdf)
    
    log_msg("[WRITE] plot: ", rel_path_safe(png_path))
    log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  }
}

############################################################
# Step 8. Decision summary
############################################################

log_msg("[STEP 8] Writing final CMap class-level decision...")

n_tier1 <- if (nrow(coherence) > 0) sum(coherence$coherence_tier == "Tier1_three_signature_coherent") else 0
n_tier2 <- if (nrow(coherence) > 0) sum(coherence$coherence_tier == "Tier2_primary_pair_coherent") else 0
n_main_candidates <- if (nrow(placement) > 0) sum(placement$recommended_placement == "main_or_compact_main_panel_candidate") else 0
n_supp_candidates <- if (nrow(placement) > 0) sum(placement$recommended_placement == "supplementary_candidate") else 0

unknown_fraction <- if (nrow(candidate) > 0) {
  mean(candidate$manual_mechanistic_class == "other_or_unclassified")
} else {
  NA_real_
}

# Hard final gate.
if (nrow(candidate) == 0) {
  final_recommendation <- "NO_GO_CMAP_NO_DIRECTIONALLY_RELEVANT_COMPOUND_LAYER"
} else if (n_main_candidates >= 2) {
  final_recommendation <- "GO_CMAP_COMPACT_MAIN_OR_FIGURE5_CANDIDATE"
} else if ((n_tier1 + n_tier2) >= 1 && (n_main_candidates + n_supp_candidates) >= 2) {
  final_recommendation <- "GO_CMAP_SUPPLEMENT_WITH_OPTIONAL_SMALL_MAIN_PANEL"
} else if (n_supp_candidates >= 1) {
  final_recommendation <- "SUPPLEMENT_ONLY_CMAP_WEAK_CLASS_COHERENCE"
} else {
  final_recommendation <- "NO_GO_CMAP_RANDOM_OR_UNCLASSIFIED_OUTPUT"
}

decision_summary <- data.frame(
  item = c(
    "top150_queries_loaded",
    "directionally_relevant_compound_candidates",
    "known_moa_candidate_fraction",
    "unknown_or_unclassified_candidate_fraction",
    "mechanistic_classes_with_cross_signature_rows",
    "tier1_three_signature_classes",
    "tier2_primary_pair_classes",
    "main_or_compact_main_panel_candidates",
    "supplementary_candidates",
    "final_recommendation"
  ),
  value = c(
    length(unique(df$query_name)),
    nrow(candidate),
    round(mean(candidate$has_known_moa, na.rm = TRUE), 4),
    round(unknown_fraction, 4),
    nrow(coherence),
    n_tier1,
    n_tier2,
    n_main_candidates,
    n_supp_candidates,
    final_recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision_summary, "09_CMap_class_level_synthesis_decision_summary.csv")
write_csv_safe(decision_summary, "CMap_class_level_synthesis_decision_summary.csv", out_dir = TABLE_DIR)

decision_lines <- c(
  "CMap/CLUE CLASS-LEVEL SYNTHESIS DECISION",
  make_line("="),
  paste0("Generated: ", now_chr()),
  "",
  paste0("Final recommendation: ", final_recommendation),
  "",
  "Hard interpretation:",
  if (final_recommendation == "GO_CMAP_COMPACT_MAIN_OR_FIGURE5_CANDIDATE") {
    c(
      "CMap/LINCS shows enough class-level coherence to support a compact main figure or Figure 5 candidate.",
      "This is still perturbational support only. It is not drug validation."
    )
  } else if (final_recommendation == "GO_CMAP_SUPPLEMENT_WITH_OPTIONAL_SMALL_MAIN_PANEL") {
    c(
      "CMap/LINCS has some coherent class-level signal but is not strong enough to be a hero figure.",
      "Use as supplement or a small supportive panel only."
    )
  } else if (final_recommendation == "SUPPLEMENT_ONLY_CMAP_WEAK_CLASS_COHERENCE") {
    c(
      "CMap/LINCS has weak or partial class-level coherence.",
      "Keep it in supplementary material only, if it reduces association-only criticism."
    )
  } else {
    c(
      "CMap/LINCS does not provide a clean class-level story.",
      "Do not force it into the manuscript."
    )
  },
  "",
  "Allowed language:",
  "- perturbational connectivity analysis",
  "- class-level perturbational consistency",
  "- hypothesis-generating mimicry/reversal support",
  "",
  "Forbidden language:",
  "- validated drug",
  "- therapeutic repurposing",
  "- causal perturbational validation",
  "- treatment recommendation",
  "",
  "Files to inspect next:",
  "06_cross_signature_class_coherence_table.csv",
  "08_CMap_candidate_main_or_supplement_table.csv",
  make_line("=")
)

decision_file <- file.path(OUT_DIR, "10_next_step_CMap_class_level_synthesis_decision.txt")
writeLines(decision_lines, decision_file, useBytes = TRUE)
log_msg("[WRITE] ", rel_path_safe(decision_file))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)
log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

saveRDS(df, file.path(PROCESSED_DIR, "annotated_top150_perturbagen_table.rds"))
saveRDS(candidate, file.path(PROCESSED_DIR, "directionally_relevant_compound_candidates.rds"))
saveRDS(coherence, file.path(PROCESSED_DIR, "cross_signature_class_coherence_table.rds"))
saveRDS(placement, file.path(PROCESSED_DIR, "CMap_candidate_main_or_supplement_table.rds"))

log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "annotated_top150_perturbagen_table.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "directionally_relevant_compound_candidates.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "cross_signature_class_coherence_table.rds")))
log_msg("[WRITE] ", rel_path_safe(file.path(PROCESSED_DIR, "CMap_candidate_main_or_supplement_table.rds")))

log_msg(make_line("-"))
log_msg("CMap/CLUE CLASS-LEVEL SYNTHESIS COMPLETE")
log_msg("Directionally relevant compound candidates: ", nrow(candidate))
log_msg("Cross-signature class rows: ", nrow(coherence))
log_msg("Tier1 classes: ", n_tier1)
log_msg("Tier2 classes: ", n_tier2)
log_msg("Main candidates: ", n_main_candidates)
log_msg("Supplement candidates: ", n_supp_candidates)
log_msg("Final recommendation: ", final_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) ", file.path(OUT_DIR, "09_CMap_class_level_synthesis_decision_summary.csv"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "10_next_step_CMap_class_level_synthesis_decision.txt"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "06_cross_signature_class_coherence_table.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "08_CMap_candidate_main_or_supplement_table.csv"), "\n", sep = "")
cat("\n")