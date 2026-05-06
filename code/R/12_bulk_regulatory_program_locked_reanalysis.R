############################################################
# 18_bulk_regulatory_program_locked_reanalysis.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Corrected regulatory/program reanalysis after pilot issue:
#   - lock treatment-state group labels column-wise
#   - enforce expected group counts
#   - audit Hallmark-vs-module gene overlap
#   - compute de-overlapped program-module correlations
#
# Why:
#   Previous pilot produced a visually broken GSE279135 treatment
#   panel and potentially inflated program-module correlations.
#
# Guardrails:
#   - Hallmark scores are program proxies, not TF activity.
#   - No causal regulator claim.
#   - Raw correlations with high gene overlap are not manuscript-grade.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "bulk_regulatory_program_locked_reanalysis"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "regulatory_program_locked"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "regulatory_program_locked"
)

GSE279135_SE <- file.path(ROOT, "data_processed", "bulk", "GSE279135_SE.rds")
GSE33075_SE  <- file.path(ROOT, "data_processed", "bulk", "GSE33075_SE.rds")

GENE_REQUIREMENTS_CSV <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "scRNA_feasibility",
  "01_cfvi_module_gene_requirements.csv"
)

CORE_MODULES <- c(
  "CFVI_v1_75",
  "FRG_Driver_core",
  "FRG_Suppressor_core",
  "Iron_Metabolism_core",
  "Antioxidant_GPX4_axis",
  "Lipid_Peroxidation_core",
  "GSH_NADPH_axis"
)

HALLMARK_KEEP <- c(
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
  "HALLMARK_HYPOXIA",
  "HALLMARK_MYC_TARGETS_V1",
  "HALLMARK_MYC_TARGETS_V2",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_MTORC1_SIGNALING",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_P53_PATHWAY",
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_APOPTOSIS",
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT"
)

EXPECTED_COUNTS <- list(
  GSE279135 = c(CTRL = 10, CML_Dx = 79, CML_12M_TKI = 79),
  GSE33075  = c(CTRL = 9,  CML_Dx = 9,  CML_1M_IM = 9)
)

MIN_GENES_PROGRAM_SCORE <- 10
MIN_GENES_MODULE_SCORE <- 3

############################################################
# Helpers
############################################################

now_chr <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
make_line <- function(char = "-", n = 78) paste(rep(char, n), collapse = "")

stop_clear <- function(msg) {
  stop(paste0("\n\n[FATAL] ", msg, "\n"), call. = FALSE)
}

normalize_path_safe <- function(path) normalizePath(path, winslash = "/", mustWork = FALSE)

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

standardize_gene <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub('"', "", x, fixed = TRUE)
  x <- sub("\\s*///.*$", "", x)
  x <- sub("\\s*;.*$", "", x)
  toupper(x)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) stop_clear(paste0("Missing input:\n", path))
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

pretty_program <- function(x) {
  y <- gsub("^HALLMARK_", "", x)
  y <- gsub("_", " ", y)
  tools::toTitleCase(tolower(y))
}

axis_map <- c(
  HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY = "redox/ROS stress",
  HALLMARK_OXIDATIVE_PHOSPHORYLATION = "mitochondrial/OXPHOS",
  HALLMARK_HYPOXIA = "hypoxia/HIF-like",
  HALLMARK_MYC_TARGETS_V1 = "MYC transcriptional output",
  HALLMARK_MYC_TARGETS_V2 = "MYC transcriptional output",
  HALLMARK_UNFOLDED_PROTEIN_RESPONSE = "UPR/proteostasis/ATF4-XBP1-like",
  HALLMARK_MTORC1_SIGNALING = "mTORC1 nutrient-growth signaling",
  HALLMARK_IL6_JAK_STAT3_SIGNALING = "inflammatory JAK-STAT3-like",
  HALLMARK_P53_PATHWAY = "p53 stress program",
  HALLMARK_FATTY_ACID_METABOLISM = "fatty-acid metabolism",
  HALLMARK_GLYCOLYSIS = "glycolytic metabolism",
  HALLMARK_APOPTOSIS = "apoptotic stress response",
  HALLMARK_TNFA_SIGNALING_VIA_NFKB = "NF-kB inflammatory signaling",
  HALLMARK_E2F_TARGETS = "cell-cycle/E2F",
  HALLMARK_G2M_CHECKPOINT = "cell-cycle/G2M"
)

get_expr_meta <- function(path) {
  obj <- readRDS(path)
  
  if (!inherits(obj, "SummarizedExperiment")) {
    stop_clear(paste0("Object is not SummarizedExperiment:\n", path))
  }
  
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop_clear("SummarizedExperiment package is required.")
  }
  
  assay_names <- SummarizedExperiment::assayNames(obj)
  
  if (length(assay_names) == 0) {
    expr <- SummarizedExperiment::assay(obj)
    assay_name <- "assay_1"
  } else {
    preferred <- assay_names[
      grepl("log|expr|norm|cpm|tpm|vst|rlog", assay_names, ignore.case = TRUE)
    ]
    assay_name <- ifelse(length(preferred) > 0, preferred[1], assay_names[1])
    expr <- SummarizedExperiment::assay(obj, assay_name)
  }
  
  expr <- as.matrix(expr)
  storage.mode(expr) <- "numeric"
  
  meta <- as.data.frame(SummarizedExperiment::colData(obj))
  
  if (nrow(meta) == ncol(expr)) {
    rownames(meta) <- colnames(expr)
  }
  
  list(expr = expr, meta = meta, assay_name = assay_name)
}

collapse_duplicate_genes <- function(expr) {
  gene <- standardize_gene(rownames(expr))
  keep <- !is.na(gene) & gene != ""
  
  expr <- expr[keep, , drop = FALSE]
  gene <- gene[keep]
  
  split_idx <- split(seq_along(gene), gene)
  
  collapsed <- matrix(
    NA_real_,
    nrow = length(split_idx),
    ncol = ncol(expr),
    dimnames = list(names(split_idx), colnames(expr))
  )
  
  for (g in names(split_idx)) {
    idx <- split_idx[[g]]
    if (length(idx) == 1) {
      collapsed[g, ] <- expr[idx, ]
    } else {
      collapsed[g, ] <- colMeans(expr[idx, , drop = FALSE], na.rm = TRUE)
    }
  }
  
  collapsed
}

scale_rows_clean <- function(mat) {
  mat <- as.matrix(mat)
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- apply(mat, 1, stats::sd, na.rm = TRUE)
  keep <- !is.na(sdv) & sdv > 0
  
  z <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = ncol(mat),
    dimnames = dimnames(mat)
  )
  
  z[keep, ] <- sweep(mat[keep, , drop = FALSE], 1, mu[keep], "-")
  z[keep, ] <- sweep(z[keep, , drop = FALSE], 1, sdv[keep], "/")
  attr(z, "variable_gene_keep") <- keep
  
  z
}

map_values_to_group <- function(vals, cohort) {
  v <- tolower(as.character(vals))
  v <- gsub("_", " ", v)
  v <- gsub("-", " ", v)
  
  out <- rep(NA_character_, length(v))
  
  # Controls first.
  out[grepl("\\bctrl\\b|control|healthy|normal", v)] <- "CTRL"
  
  if (cohort == "GSE279135") {
    # 12M/TKI/nilotinib must override generic CML/disease.
    out[grepl("12\\s*m|12\\s*month|month\\s*12|nilotinib|tki|treated|after", v)] <- "CML_12M_TKI"
    
    dx_hit <- grepl("diagnosis|diagnosed|baseline|untreated|\\bdx\\b|newly", v)
    out[dx_hit & is.na(out)] <- "CML_Dx"
    
    # If value says CML but not treated/12M, treat as Dx only as fallback.
    cml_generic <- grepl("\\bcml\\b", v) & !grepl("12\\s*m|12\\s*month|nilotinib|tki|treated|after", v)
    out[cml_generic & is.na(out)] <- "CML_Dx"
  }
  
  if (cohort == "GSE33075") {
    out[grepl("1\\s*m|1\\s*month|one\\s*month|imatinib|treated|after", v)] <- "CML_1M_IM"
    
    dx_hit <- grepl("diagnosis|diagnosed|baseline|untreated|\\bdx\\b|newly", v)
    out[dx_hit & is.na(out)] <- "CML_Dx"
    
    cml_generic <- grepl("\\bcml\\b", v) & !grepl("1\\s*m|1\\s*month|one\\s*month|imatinib|treated|after", v)
    out[cml_generic & is.na(out)] <- "CML_Dx"
  }
  
  out
}

score_group_candidate <- function(mapped, expected) {
  obs <- table(factor(mapped, levels = names(expected)))
  obs_num <- as.numeric(obs)
  names(obs_num) <- names(expected)
  
  n_expected_present <- sum(obs_num > 0)
  total_abs_distance <- sum(abs(obs_num - expected))
  exact_match <- identical(as.integer(obs_num), as.integer(expected))
  coverage <- sum(!is.na(mapped))
  
  data.frame(
    exact_match = exact_match,
    n_expected_groups_present = n_expected_present,
    coverage = coverage,
    total_abs_distance_from_expected = total_abs_distance,
    observed_counts = paste(paste(names(obs_num), obs_num, sep = "="), collapse = ";"),
    stringsAsFactors = FALSE
  )
}

lock_groups_columnwise <- function(meta, cohort) {
  expected <- EXPECTED_COUNTS[[cohort]]
  cn <- colnames(meta)
  
  candidates <- list()
  
  # Single-column candidates.
  for (cc in cn) {
    vals <- as.character(meta[[cc]])
    mapped <- map_values_to_group(vals, cohort)
    sc <- score_group_candidate(mapped, expected)
    
    candidates[[length(candidates) + 1]] <- cbind(
      data.frame(
        cohort = cohort,
        source_type = "single_column",
        source_column = cc,
        source_preview = collapse_vec(unique(vals), n = 12),
        stringsAsFactors = FALSE
      ),
      sc
    )
    
    if (isTRUE(sc$exact_match)) {
      return(list(
        group = mapped,
        lock_status = "LOCKED_EXACT_SINGLE_COLUMN",
        chosen_source = cc,
        candidate_table = rbind_fill(candidates)
      ))
    }
  }
  
  # Pairwise concatenation candidates, but only among useful columns.
  useful_cols <- cn[grepl(
    "group|condition|diagnosis|treat|time|state|phenotype|disease|source|title|characteristics",
    cn,
    ignore.case = TRUE
  )]
  
  if (length(useful_cols) > 1) {
    pairs <- combn(useful_cols, 2, simplify = FALSE)
    
    for (pp in pairs) {
      vals <- paste(as.character(meta[[pp[1]]]), as.character(meta[[pp[2]]]), sep = " | ")
      mapped <- map_values_to_group(vals, cohort)
      sc <- score_group_candidate(mapped, expected)
      
      candidates[[length(candidates) + 1]] <- cbind(
        data.frame(
          cohort = cohort,
          source_type = "two_column_concat",
          source_column = paste(pp, collapse = " + "),
          source_preview = collapse_vec(unique(vals), n = 8),
          stringsAsFactors = FALSE
        ),
        sc
      )
      
      if (isTRUE(sc$exact_match)) {
        return(list(
          group = mapped,
          lock_status = "LOCKED_EXACT_TWO_COLUMN",
          chosen_source = paste(pp, collapse = " + "),
          candidate_table = rbind_fill(candidates)
        ))
      }
    }
  }
  
  cand <- rbind_fill(candidates)
  cand <- cand[order(
    -cand$n_expected_groups_present,
    cand$total_abs_distance_from_expected,
    -cand$coverage
  ), ]
  
  best <- cand[1, , drop = FALSE]
  
  # Allow near-perfect only if all expected groups are present and distance is tiny.
  chosen_col <- best$source_column[1]
  
  if (best$source_type[1] == "single_column") {
    mapped <- map_values_to_group(as.character(meta[[chosen_col]]), cohort)
  } else {
    parts <- strsplit(chosen_col, " \\+ ")[[1]]
    mapped <- map_values_to_group(
      paste(as.character(meta[[parts[1]]]), as.character(meta[[parts[2]]]), sep = " | "),
      cohort
    )
  }
  
  list(
    group = mapped,
    lock_status = "NOT_EXACT_BEST_CANDIDATE_ONLY",
    chosen_source = chosen_col,
    candidate_table = cand
  )
}

score_gene_sets <- function(z, gene_sets, min_genes = 5) {
  variable_keep <- attr(z, "variable_gene_keep")
  z_genes <- rownames(z)[variable_keep]
  
  score_mat <- matrix(
    NA_real_,
    nrow = length(gene_sets),
    ncol = ncol(z),
    dimnames = list(names(gene_sets), colnames(z))
  )
  
  usage <- list()
  
  for (nm in names(gene_sets)) {
    genes <- standardize_gene(gene_sets[[nm]])
    genes <- unique(genes[!is.na(genes) & genes != ""])
    ov <- intersect(genes, z_genes)
    
    usage[[length(usage) + 1]] <- data.frame(
      gene_set = nm,
      n_required = length(genes),
      n_used = length(ov),
      pct_used = ifelse(length(genes) > 0, round(100 * length(ov) / length(genes), 2), NA_real_),
      score_computed = length(ov) >= min_genes,
      genes_used_preview = collapse_vec(ov, n = 40),
      stringsAsFactors = FALSE
    )
    
    if (length(ov) >= min_genes) {
      score_mat[nm, ] <- colMeans(z[ov, , drop = FALSE], na.rm = TRUE)
    }
  }
  
  list(scores = score_mat, usage = rbind_fill(usage))
}

score_single_gene_set <- function(z, genes, min_genes = 5) {
  variable_keep <- attr(z, "variable_gene_keep")
  z_genes <- rownames(z)[variable_keep]
  genes <- standardize_gene(genes)
  genes <- unique(genes[!is.na(genes) & genes != ""])
  ov <- intersect(genes, z_genes)
  
  if (length(ov) < min_genes) {
    return(list(score = rep(NA_real_, ncol(z)), n_used = length(ov), genes_used = ov))
  }
  
  list(
    score = colMeans(z[ov, , drop = FALSE], na.rm = TRUE),
    n_used = length(ov),
    genes_used = ov
  )
}

safe_wilcox <- function(x, g, a, b) {
  keep <- !is.na(x) & !is.na(g) & g %in% c(a, b)
  x <- as.numeric(x[keep])
  g <- as.character(g[keep])
  
  if (length(unique(g)) < 2) return(NA_real_)
  if (sum(g == a) < 2 || sum(g == b) < 2) return(NA_real_)
  
  tryCatch(
    stats::wilcox.test(x[g == b], x[g == a], exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

save_dual_plot <- function(plot_obj, stem, width = 9, height = 6) {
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
# Preconditions
############################################################

if (!dir.exists(ROOT)) stop_clear("Project root does not exist.")

for (p in c(GSE279135_SE, GSE33075_SE, GENE_REQUIREMENTS_CSV)) {
  if (!file.exists(p)) stop_clear(paste0("Missing required file:\n", p))
}

required_packages <- c("SummarizedExperiment", "msigdbr", "ggplot2")

pkg_status <- data.frame(
  package = required_packages,
  available = vapply(required_packages, requireNamespace, logical(1), quietly = TRUE),
  stringsAsFactors = FALSE
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_bulk_regulatory_program_locked_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

write_csv_safe(pkg_status, "00_package_status.csv")

if (!all(pkg_status$available)) {
  missing <- pkg_status$package[!pkg_status$available]
  stop_clear(paste0("Missing package(s): ", paste(missing, collapse = ", ")))
}

############################################################
# Start
############################################################

log_msg(make_line("="))
log_msg("BULK REGULATORY / PROGRAM LOCKED REANALYSIS")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Load MSigDB Hallmark
############################################################

log_msg("[STEP 1] Loading MSigDB Hallmark programs...")

msig <- tryCatch(
  msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
  error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H")
)

msig <- msig[msig$gs_name %in% HALLMARK_KEEP, c("gs_name", "gene_symbol")]
msig$gene_symbol <- standardize_gene(msig$gene_symbol)

hallmark_sets <- split(msig$gene_symbol, msig$gs_name)
hallmark_sets <- hallmark_sets[HALLMARK_KEEP[HALLMARK_KEEP %in% names(hallmark_sets)]]

program_annotation <- data.frame(
  program = names(hallmark_sets),
  program_label = pretty_program(names(hallmark_sets)),
  mechanistic_axis = unname(axis_map[names(hallmark_sets)]),
  interpretation_guardrail = "Hallmark single-sample score; regulatory/program proxy, not formal TF activity.",
  stringsAsFactors = FALSE
)

write_csv_safe(program_annotation, "01_program_annotation.csv")
write_csv_safe(program_annotation, "program_annotation.csv", out_dir = TABLE_DIR)

############################################################
# Load modules
############################################################

log_msg("[STEP 2] Loading ferroptosis/redox modules...")

gene_req <- safe_read_csv(GENE_REQUIREMENTS_CSV)
gene_req$gene <- standardize_gene(gene_req$gene)
gene_req$module <- as.character(gene_req$module)

gene_req <- unique(gene_req[
  gene_req$module %in% CORE_MODULES &
    !is.na(gene_req$gene) &
    gene_req$gene != "",
  c("module", "gene")
])

module_sets <- split(gene_req$gene, gene_req$module)

############################################################
# Process cohorts with locked labels
############################################################

log_msg("[STEP 3] Processing cohorts with locked group labels...")

cohort_paths <- data.frame(
  cohort = c("GSE279135", "GSE33075"),
  path = c(GSE279135_SE, GSE33075_SE),
  stringsAsFactors = FALSE
)

sample_rows <- list()
object_rows <- list()
group_lock_candidate_rows <- list()
program_score_rows <- list()
module_score_rows <- list()
program_usage_rows <- list()
module_usage_rows <- list()
z_store <- list()

for (i in seq_len(nrow(cohort_paths))) {
  cohort <- cohort_paths$cohort[i]
  path <- cohort_paths$path[i]
  
  log_msg("[COHORT] ", cohort)
  
  dat <- get_expr_meta(path)
  expr0 <- dat$expr
  meta <- dat$meta
  
  expr <- collapse_duplicate_genes(expr0)
  z <- scale_rows_clean(expr)
  z_store[[cohort]] <- z
  
  lock <- lock_groups_columnwise(meta, cohort)
  group <- lock$group
  
  lock_candidates <- lock$candidate_table
  group_lock_candidate_rows[[length(group_lock_candidate_rows) + 1]] <- lock_candidates
  
  expected <- EXPECTED_COUNTS[[cohort]]
  obs <- table(factor(group, levels = names(expected)))
  
  lock_exact <- identical(as.integer(obs), as.integer(expected))
  
  object_rows[[length(object_rows) + 1]] <- data.frame(
    cohort = cohort,
    assay_name = dat$assay_name,
    original_genes = nrow(expr0),
    collapsed_genes = nrow(expr),
    samples = ncol(expr),
    group_lock_status = lock$lock_status,
    chosen_group_source = lock$chosen_source,
    observed_group_counts = paste(paste(names(obs), as.integer(obs), sep = "="), collapse = ";"),
    expected_group_counts = paste(paste(names(expected), as.integer(expected), sep = "="), collapse = ";"),
    exact_expected_count_match = lock_exact,
    stringsAsFactors = FALSE
  )
  
  if (!lock_exact) {
    write_csv_safe(lock_candidates, paste0("00_GROUP_LOCK_CANDIDATES_", cohort, ".csv"))
    stop_clear(paste0(
      "Group label lock failed for ", cohort,
      ". Expected counts not matched. Inspect 00_GROUP_LOCK_CANDIDATES_", cohort, ".csv"
    ))
  }
  
  sample_info <- data.frame(
    cohort = cohort,
    sample_id = colnames(expr),
    locked_group = group,
    group_source = lock$chosen_source,
    stringsAsFactors = FALSE
  )
  
  prog <- score_gene_sets(z, hallmark_sets, MIN_GENES_PROGRAM_SCORE)
  mod <- score_gene_sets(z, module_sets, MIN_GENES_MODULE_SCORE)
  
  prog_df <- cbind(sample_info, as.data.frame(t(prog$scores), check.names = FALSE))
  mod_df <- cbind(sample_info, as.data.frame(t(mod$scores), check.names = FALSE))
  
  sample_rows[[length(sample_rows) + 1]] <- sample_info
  program_score_rows[[length(program_score_rows) + 1]] <- prog_df
  module_score_rows[[length(module_score_rows) + 1]] <- mod_df
  
  pu <- prog$usage
  pu$cohort <- cohort
  program_usage_rows[[length(program_usage_rows) + 1]] <- pu
  
  mu <- mod$usage
  mu$cohort <- cohort
  module_usage_rows[[length(module_usage_rows) + 1]] <- mu
}

object_summary <- rbind_fill(object_rows)
group_lock_candidates <- rbind_fill(group_lock_candidate_rows)
sample_info_all <- rbind_fill(sample_rows)
program_scores <- rbind_fill(program_score_rows)
module_scores <- rbind_fill(module_score_rows)
program_usage <- rbind_fill(program_usage_rows)
module_usage <- rbind_fill(module_usage_rows)

write_csv_safe(object_summary, "02_locked_bulk_cohort_object_summary.csv")
write_csv_safe(group_lock_candidates, "03_group_lock_candidate_audit.csv")
write_csv_safe(sample_info_all, "04_locked_bulk_sample_group_map.csv")
write_csv_safe(program_usage, "05_program_gene_usage.csv")
write_csv_safe(module_usage, "06_module_gene_usage.csv")
write_csv_safe(program_scores, "07_program_scores_by_sample_locked.csv")
write_csv_safe(module_scores, "08_module_scores_by_sample_locked.csv")

write_csv_safe(object_summary, "locked_bulk_cohort_object_summary.csv", out_dir = TABLE_DIR)
write_csv_safe(sample_info_all, "locked_bulk_sample_group_map.csv", out_dir = TABLE_DIR)
write_csv_safe(program_scores, "program_scores_by_sample_locked.csv", out_dir = TABLE_DIR)
write_csv_safe(module_scores, "module_scores_by_sample_locked.csv", out_dir = TABLE_DIR)

############################################################
# Treatment-axis differential analysis
############################################################

log_msg("[STEP 4] Running locked treatment-axis program remodeling...")

comparison_plan <- data.frame(
  cohort = c(
    "GSE279135", "GSE279135", "GSE279135",
    "GSE33075", "GSE33075", "GSE33075"
  ),
  contrast = c(
    "Dx_vs_CTRL",
    "TKI12M_vs_Dx",
    "TKI12M_vs_CTRL",
    "Dx_vs_CTRL",
    "IM1M_vs_Dx",
    "IM1M_vs_CTRL"
  ),
  group_a = c(
    "CTRL",
    "CML_Dx",
    "CTRL",
    "CTRL",
    "CML_Dx",
    "CTRL"
  ),
  group_b = c(
    "CML_Dx",
    "CML_12M_TKI",
    "CML_12M_TKI",
    "CML_Dx",
    "CML_1M_IM",
    "CML_1M_IM"
  ),
  stringsAsFactors = FALSE
)

program_long <- reshape(
  program_scores,
  varying = names(hallmark_sets),
  v.names = "score_value",
  timevar = "program",
  times = names(hallmark_sets),
  idvar = c("cohort", "sample_id", "locked_group", "group_source"),
  direction = "long"
)

rownames(program_long) <- NULL

diff_rows <- list()

for (i in seq_len(nrow(comparison_plan))) {
  cp <- comparison_plan[i, ]
  
  d <- program_long[
    program_long$cohort == cp$cohort &
      program_long$locked_group %in% c(cp$group_a, cp$group_b),
    ,
    drop = FALSE
  ]
  
  for (pg in unique(d$program)) {
    sub <- d[d$program == pg, , drop = FALSE]
    
    a <- sub$score_value[sub$locked_group == cp$group_a]
    b <- sub$score_value[sub$locked_group == cp$group_b]
    
    diff_rows[[length(diff_rows) + 1]] <- data.frame(
      cohort = cp$cohort,
      contrast = cp$contrast,
      group_a = cp$group_a,
      group_b = cp$group_b,
      program = pg,
      program_label = pretty_program(pg),
      n_group_a = sum(!is.na(a)),
      n_group_b = sum(!is.na(b)),
      mean_group_a = mean(a, na.rm = TRUE),
      mean_group_b = mean(b, na.rm = TRUE),
      median_group_a = stats::median(a, na.rm = TRUE),
      median_group_b = stats::median(b, na.rm = TRUE),
      mean_delta_b_minus_a = mean(b, na.rm = TRUE) - mean(a, na.rm = TRUE),
      median_delta_b_minus_a = stats::median(b, na.rm = TRUE) - stats::median(a, na.rm = TRUE),
      wilcoxon_p = safe_wilcox(sub$score_value, sub$locked_group, cp$group_a, cp$group_b),
      stringsAsFactors = FALSE
    )
  }
}

diff_results <- rbind_fill(diff_rows)

diff_results$wilcoxon_fdr_within_contrast <- ave(
  diff_results$wilcoxon_p,
  paste(diff_results$cohort, diff_results$contrast),
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

diff_results <- merge(
  diff_results,
  program_annotation,
  by = c("program", "program_label"),
  all.x = TRUE,
  sort = FALSE
)

write_csv_safe(diff_results, "09_locked_program_treatment_axis_differential_results.csv")
write_csv_safe(diff_results, "locked_program_treatment_axis_differential_results.csv", out_dir = TABLE_DIR)

############################################################
# Gene-overlap audit and de-overlapped correlations
############################################################

log_msg("[STEP 5] Auditing gene-set overlap and de-overlapped correlations...")

overlap_rows <- list()

for (pg in names(hallmark_sets)) {
  pg_genes <- unique(standardize_gene(hallmark_sets[[pg]]))
  
  for (mod in names(module_sets)) {
    mod_genes <- unique(standardize_gene(module_sets[[mod]]))
    ov <- intersect(pg_genes, mod_genes)
    
    overlap_rows[[length(overlap_rows) + 1]] <- data.frame(
      program = pg,
      program_label = pretty_program(pg),
      module = mod,
      n_program_genes = length(pg_genes),
      n_module_genes = length(mod_genes),
      n_overlap_genes = length(ov),
      pct_program_overlap = round(100 * length(ov) / length(pg_genes), 2),
      pct_module_overlap = round(100 * length(ov) / length(mod_genes), 2),
      overlap_genes = collapse_vec(ov, n = 80),
      stringsAsFactors = FALSE
    )
  }
}

overlap_audit <- rbind_fill(overlap_rows)

write_csv_safe(overlap_audit, "10_program_module_gene_overlap_audit.csv")
write_csv_safe(overlap_audit, "program_module_gene_overlap_audit.csv", out_dir = TABLE_DIR)

merged_scores <- merge(
  program_scores,
  module_scores,
  by = c("cohort", "sample_id", "locked_group", "group_source"),
  all = FALSE,
  sort = FALSE
)

cor_rows <- list()
deoverlap_cor_rows <- list()

for (cohort in unique(merged_scores$cohort)) {
  d <- merged_scores[merged_scores$cohort == cohort, , drop = FALSE]
  z <- z_store[[cohort]]
  
  for (pg in names(hallmark_sets)) {
    for (mod in names(module_sets)) {
      x_raw <- as.numeric(d[[pg]])
      y <- as.numeric(d[[mod]])
      keep <- !is.na(x_raw) & !is.na(y)
      
      raw_rho <- NA_real_
      raw_p <- NA_real_
      
      if (sum(keep) >= 5) {
        ct <- suppressWarnings(stats::cor.test(x_raw[keep], y[keep], method = "spearman", exact = FALSE))
        raw_rho <- unname(ct$estimate)
        raw_p <- ct$p.value
      }
      
      cor_rows[[length(cor_rows) + 1]] <- data.frame(
        cohort = cohort,
        program = pg,
        program_label = pretty_program(pg),
        module = mod,
        n = sum(keep),
        spearman_rho = raw_rho,
        spearman_p = raw_p,
        correlation_type = "raw_program_score",
        stringsAsFactors = FALSE
      )
      
      mod_genes <- unique(standardize_gene(module_sets[[mod]]))
      pg_genes <- unique(standardize_gene(hallmark_sets[[pg]]))
      pg_deoverlap <- setdiff(pg_genes, mod_genes)
      
      scored_de <- score_single_gene_set(
        z = z,
        genes = pg_deoverlap,
        min_genes = MIN_GENES_PROGRAM_SCORE
      )
      
      x_de <- as.numeric(scored_de$score)
      keep2 <- !is.na(x_de) & !is.na(y)
      
      de_rho <- NA_real_
      de_p <- NA_real_
      
      if (sum(keep2) >= 5) {
        ct2 <- suppressWarnings(stats::cor.test(x_de[keep2], y[keep2], method = "spearman", exact = FALSE))
        de_rho <- unname(ct2$estimate)
        de_p <- ct2$p.value
      }
      
      ov_n <- length(intersect(pg_genes, mod_genes))
      
      deoverlap_cor_rows[[length(deoverlap_cor_rows) + 1]] <- data.frame(
        cohort = cohort,
        program = pg,
        program_label = pretty_program(pg),
        module = mod,
        n = sum(keep2),
        n_program_genes_original = length(pg_genes),
        n_program_genes_after_removing_module = length(pg_deoverlap),
        n_overlap_genes_removed = ov_n,
        deoverlapped_spearman_rho = de_rho,
        deoverlapped_spearman_p = de_p,
        correlation_type = "program_score_after_removing_module_genes",
        stringsAsFactors = FALSE
      )
    }
  }
}

raw_cor <- rbind_fill(cor_rows)
de_cor <- rbind_fill(deoverlap_cor_rows)

raw_cor$spearman_fdr_within_cohort <- ave(
  raw_cor$spearman_p,
  raw_cor$cohort,
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

de_cor$deoverlapped_fdr_within_cohort <- ave(
  de_cor$deoverlapped_spearman_p,
  de_cor$cohort,
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

raw_cor <- merge(
  raw_cor,
  program_annotation,
  by = c("program", "program_label"),
  all.x = TRUE,
  sort = FALSE
)

de_cor <- merge(
  de_cor,
  program_annotation,
  by = c("program", "program_label"),
  all.x = TRUE,
  sort = FALSE
)

raw_cor <- merge(
  raw_cor,
  overlap_audit[, c("program", "module", "n_overlap_genes", "pct_program_overlap", "pct_module_overlap")],
  by = c("program", "module"),
  all.x = TRUE,
  sort = FALSE
)

de_cor <- merge(
  de_cor,
  overlap_audit[, c("program", "module", "n_overlap_genes", "pct_program_overlap", "pct_module_overlap")],
  by = c("program", "module"),
  all.x = TRUE,
  sort = FALSE
)

write_csv_safe(raw_cor, "11_raw_program_module_correlation_results.csv")
write_csv_safe(de_cor, "12_deoverlapped_program_module_correlation_results.csv")

write_csv_safe(raw_cor, "raw_program_module_correlation_results.csv", out_dir = TABLE_DIR)
write_csv_safe(de_cor, "deoverlapped_program_module_correlation_results.csv", out_dir = TABLE_DIR)

############################################################
# Candidate axes
############################################################

log_msg("[STEP 6] Building locked candidate mechanistic-axis summary...")

treatment_hits <- diff_results[
  diff_results$contrast %in% c("TKI12M_vs_Dx", "IM1M_vs_Dx") &
    !is.na(diff_results$wilcoxon_p) &
    diff_results$wilcoxon_p <= 0.10,
  ,
  drop = FALSE
]

de_cor_hits <- de_cor[
  !is.na(de_cor$deoverlapped_spearman_p) &
    de_cor$deoverlapped_spearman_p <= 0.01 &
    abs(de_cor$deoverlapped_spearman_rho) >= 0.40,
  ,
  drop = FALSE
]

candidate_summary <- rbind_fill(list(
  if (nrow(treatment_hits) > 0) {
    data.frame(
      evidence_type = "locked_treatment_axis_shift",
      cohort = treatment_hits$cohort,
      feature = treatment_hits$program_label,
      mechanistic_axis = treatment_hits$mechanistic_axis,
      statistic = "median_delta_b_minus_a",
      estimate = treatment_hits$median_delta_b_minus_a,
      p_value = treatment_hits$wilcoxon_p,
      fdr = treatment_hits$wilcoxon_fdr_within_contrast,
      overlap_guardrail = "Not applicable to treatment-shift program score.",
      interpretation = "Program shifts along locked treatment axis; regulatory proxy, not formal TF activity.",
      stringsAsFactors = FALSE
    )
  },
  if (nrow(de_cor_hits) > 0) {
    data.frame(
      evidence_type = "deoverlapped_program_module_correlation",
      cohort = de_cor_hits$cohort,
      feature = paste(de_cor_hits$program_label, "vs", de_cor_hits$module),
      mechanistic_axis = de_cor_hits$mechanistic_axis,
      statistic = "deoverlapped_spearman_rho",
      estimate = de_cor_hits$deoverlapped_spearman_rho,
      p_value = de_cor_hits$deoverlapped_spearman_p,
      fdr = de_cor_hits$deoverlapped_fdr_within_cohort,
      overlap_guardrail = paste0(
        "Program score recomputed after removing module genes; removed overlap genes = ",
        de_cor_hits$n_overlap_genes_removed
      ),
      interpretation = "Program remains coupled to module after direct gene-overlap removal.",
      stringsAsFactors = FALSE
    )
  }
))

if (nrow(candidate_summary) > 0) {
  candidate_summary <- candidate_summary[order(candidate_summary$evidence_type, candidate_summary$p_value), ]
}

write_csv_safe(candidate_summary, "13_locked_candidate_mechanistic_axes_summary.csv")
write_csv_safe(candidate_summary, "locked_candidate_mechanistic_axes_summary.csv", out_dir = TABLE_DIR)

############################################################
# Plots
############################################################

log_msg("[STEP 7] Making corrected regulatory-program figures...")

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  
  plot_diff <- diff_results[
    diff_results$contrast %in% c("Dx_vs_CTRL", "TKI12M_vs_Dx", "IM1M_vs_Dx"),
    ,
    drop = FALSE
  ]
  
  plot_diff$program_label <- factor(
    plot_diff$program_label,
    levels = rev(unique(plot_diff$program_label))
  )
  
  plot_diff$contrast <- factor(
    plot_diff$contrast,
    levels = c("Dx_vs_CTRL", "TKI12M_vs_Dx", "IM1M_vs_Dx")
  )
  
  p1 <- ggplot(
    plot_diff,
    aes(x = contrast, y = program_label)
  ) +
    geom_point(aes(size = -log10(wilcoxon_p), shape = mean_delta_b_minus_a > 0)) +
    facet_wrap(~ cohort, scales = "free_x") +
    theme_bw(base_size = 10) +
    labs(
      title = "Locked regulatory/program remodeling along the CML treatment axis",
      subtitle = "MSigDB Hallmark single-sample scores; shape indicates direction of mean shift",
      x = NULL,
      y = NULL,
      size = "-log10(P)",
      shape = "Higher in group B"
    ) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      strip.text = element_text(face = "bold"),
      legend.position = "right"
    )
  
  save_dual_plot(p1, "Figure_locked_regulatory_program_treatment_axis_bubble", width = 10.5, height = 7)
  
  key_programs <- c(
    "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "HALLMARK_MYC_TARGETS_V1",
    "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
    "HALLMARK_MTORC1_SIGNALING",
    "HALLMARK_HYPOXIA"
  )
  key_programs <- key_programs[key_programs %in% names(hallmark_sets)]
  
  plot_scores <- program_long[
    program_long$program %in% key_programs,
    ,
    drop = FALSE
  ]
  
  plot_scores$program_label <- factor(
    pretty_program(plot_scores$program),
    levels = pretty_program(key_programs)
  )
  
  plot_scores$locked_group <- factor(
    plot_scores$locked_group,
    levels = c("CTRL", "CML_Dx", "CML_1M_IM", "CML_12M_TKI")
  )
  
  p2 <- ggplot(
    plot_scores,
    aes(x = locked_group, y = score_value)
  ) +
    geom_boxplot(outlier.shape = NA) +
    geom_point(position = position_jitter(width = 0.10, height = 0), alpha = 0.65, size = 1.4) +
    facet_grid(program_label ~ cohort, scales = "free_x") +
    theme_bw(base_size = 9) +
    labs(
      title = "Locked single-sample regulatory/program scores across treatment states",
      subtitle = "Program scores are within-cohort row-z mean scores",
      x = NULL,
      y = "Program score"
    ) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      strip.text = element_text(face = "bold")
    )
  
  save_dual_plot(p2, "Figure_locked_regulatory_program_scores_key_axes", width = 11, height = 8)
  
  cor_plot <- de_cor[
    de_cor$module %in% c("CFVI_v1_75", "Iron_Metabolism_core", "Lipid_Peroxidation_core", "Antioxidant_GPX4_axis", "GSH_NADPH_axis"),
    ,
    drop = FALSE
  ]
  
  cor_plot$program_label <- factor(
    cor_plot$program_label,
    levels = rev(unique(cor_plot$program_label))
  )
  
  cor_plot$module <- factor(
    cor_plot$module,
    levels = c("CFVI_v1_75", "Iron_Metabolism_core", "Lipid_Peroxidation_core", "Antioxidant_GPX4_axis", "GSH_NADPH_axis")
  )
  
  p3 <- ggplot(
    cor_plot,
    aes(x = module, y = program_label)
  ) +
    geom_point(aes(size = -log10(deoverlapped_spearman_p), shape = deoverlapped_spearman_rho > 0)) +
    facet_wrap(~ cohort) +
    theme_bw(base_size = 9) +
    labs(
      title = "De-overlapped regulatory/program coupling to ferroptosis-redox modules",
      subtitle = "Program scores recomputed after removing module genes before correlation",
      x = NULL,
      y = NULL,
      size = "-log10(P)",
      shape = "Positive rho"
    ) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold")
    )
  
  save_dual_plot(p3, "Figure_deoverlapped_regulatory_program_module_correlation_bubble", width = 11, height = 7.5)
}

############################################################
# Decision report
############################################################

log_msg("[STEP 8] Writing locked reanalysis decision...")

n_exact_group_locks <- sum(object_summary$exact_expected_count_match)
n_treatment_hits <- nrow(treatment_hits)
n_de_cor_hits <- nrow(de_cor_hits)
n_candidate_axes <- nrow(candidate_summary)

if (n_exact_group_locks == 2 && n_treatment_hits >= 3 && n_de_cor_hits >= 10) {
  recommendation <- "GO_LOCKED_REGULATORY_LAYER_FOR_MAIN_FIGURE"
  reason <- "Both cohorts have exact locked group counts, treatment-axis shifts exist, and de-overlapped program-module coupling remains substantial."
} else if (n_exact_group_locks == 2 && (n_treatment_hits >= 1 || n_de_cor_hits >= 5)) {
  recommendation <- "GO_LOCKED_REGULATORY_LAYER_AS_SUPPORTIVE_PANEL"
  reason <- "Locked analysis is technically valid, but signal strength should be used conservatively."
} else {
  recommendation <- "DOWNGRADE_REGULATORY_LAYER_TO_SUPPLEMENT_OR_TEXT"
  reason <- "Locked analysis did not preserve enough robust mechanistic-program evidence."
}

summary_df <- data.frame(
  item = c(
    "programs_scored",
    "cohorts_with_exact_group_lock",
    "locked_treatment_axis_hits_p_le_0.10",
    "deoverlapped_program_module_correlation_hits_p_le_0.01_absrho_ge_0.40",
    "candidate_mechanistic_axes_total",
    "recommendation"
  ),
  value = c(
    length(hallmark_sets),
    n_exact_group_locks,
    n_treatment_hits,
    n_de_cor_hits,
    n_candidate_axes,
    recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "14_locked_regulatory_program_summary.csv")
write_csv_safe(summary_df, "locked_regulatory_program_summary.csv", out_dir = TABLE_DIR)

report_lines <- c(
  "BULK REGULATORY / PROGRAM LOCKED REANALYSIS REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Why this reanalysis was required",
  "   - The previous pilot had a broken GSE279135 treatment-axis panel.",
  "   - Group labels are now locked column-wise against expected sample counts.",
  "   - Program-module correlations are now audited for gene overlap.",
  "   - De-overlapped correlations recompute each program score after removing module genes.",
  "",
  "2) Output status",
  paste0("   - programs scored: ", length(hallmark_sets)),
  paste0("   - cohorts with exact group lock: ", n_exact_group_locks, "/2"),
  paste0("   - locked treatment-axis hits: ", n_treatment_hits),
  paste0("   - de-overlapped correlation hits: ", n_de_cor_hits),
  paste0("   - candidate mechanistic axes total: ", n_candidate_axes),
  "",
  "3) Recommendation",
  paste0("   - ", recommendation),
  paste0("   - ", reason),
  "",
  "4) Claim boundary",
  "   - Allowed: therapy-associated regulatory/program remodeling.",
  "   - Allowed: de-overlapped coupling between Hallmark programs and ferroptosis/redox modules.",
  "   - Still forbidden: formal TF activity claims.",
  "   - Still forbidden: causal regulator claims.",
  "",
  "5) Files to send back",
  "   - Full console output",
  "   - 14_locked_regulatory_program_summary.csv",
  "   - 15_next_step_locked_regulatory_program_decision.txt",
  "   - 02_locked_bulk_cohort_object_summary.csv",
  "   - 09_locked_program_treatment_axis_differential_results.csv",
  "   - 10_program_module_gene_overlap_audit.csv",
  "   - 12_deoverlapped_program_module_correlation_results.csv",
  "   - 13_locked_candidate_mechanistic_axes_summary.csv",
  "   - PNG previews from results/manuscript_figures/regulatory_program_locked/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "15_next_step_locked_regulatory_program_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "15_next_step_locked_regulatory_program_decision.txt")))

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
log_msg("BULK REGULATORY / PROGRAM LOCKED REANALYSIS COMPLETE")
log_msg("Programs scored: ", length(hallmark_sets))
log_msg("Cohorts with exact group lock: ", n_exact_group_locks, "/2")
log_msg("Locked treatment-axis hits: ", n_treatment_hits)
log_msg("De-overlapped correlation hits: ", n_de_cor_hits)
log_msg("Candidate mechanistic axes: ", n_candidate_axes)
log_msg("Recommendation: ", recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "14_locked_regulatory_program_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "15_next_step_locked_regulatory_program_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "02_locked_bulk_cohort_object_summary.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "09_locked_program_treatment_axis_differential_results.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "10_program_module_gene_overlap_audit.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "12_deoverlapped_program_module_correlation_results.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "13_locked_candidate_mechanistic_axes_summary.csv"), "\n", sep = "")
cat("8) PNG previews from: ", FIG_DIR, "\n\n", sep = "")