############################################################
# 28_CMap_LINCS_signature_input_package.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build controlled input signatures for CMap/LINCS/CLUE pilot.
#
# Signatures:
#   1) GSE279135: CML_Dx vs CTRL
#   2) GSE279135: CML_12M_TKI vs CML_Dx
#   3) GSE33075:  CML_1M_IM vs CML_Dx
#
# Outputs:
#   manuscript_review/upgrade_audit/CMap_LINCS_signature_input_package/
#     01_bulk_signature_input_sample_map.csv
#     02_bulk_signature_gene_coverage.csv
#     03_signature_differential_results_all.csv
#     04_CMap_query_genesets_top_bottom.csv
#     05_signature_overlap_summary.csv
#     06_CMap_query_UP_DOWN_gene_lists.txt
#     07_signature_diagnostic_plots_summary.csv
#     08_CMap_signature_package_summary.csv
#     09_next_step_CMap_signature_package_decision.txt
#
# Guardrails:
#   - This does NOT claim perturbational validation.
#   - It only prepares queryable signatures.
#   - CMap/LINCS proceeds only if signatures are coherent.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

SE_FILES <- c(
  GSE279135 = file.path(ROOT, "data_processed", "bulk", "GSE279135_SE.rds"),
  GSE33075  = file.path(ROOT, "data_processed", "bulk", "GSE33075_SE.rds")
)

LOCKED_GROUP_MAP <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "bulk_regulatory_program_locked_reanalysis",
  "04_locked_bulk_sample_group_map.csv"
)

GENE_MODULE_PROVENANCE <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "gene_module_provenance_upgrade",
  "04_TableS3_gene_module_provenance_DRAFT.csv"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_LINCS_signature_input_package"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "CMap_LINCS_signature_input_package"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "CMap_LINCS_signature_input_package"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

SIGNATURES <- data.frame(
  signature_id = c(
    "GSE279135_Dx_vs_CTRL",
    "GSE279135_12M_TKI_vs_Dx",
    "GSE33075_1M_IM_vs_Dx"
  ),
  cohort = c("GSE279135", "GSE279135", "GSE33075"),
  group_a = c("CTRL", "CML_Dx", "CML_Dx"),
  group_b = c("CML_Dx", "CML_12M_TKI", "CML_1M_IM"),
  contrast_label = c(
    "Diagnosis vs control",
    "12-month TKI vs diagnosis",
    "1-month imatinib vs diagnosis"
  ),
  biological_question = c(
    "Disease-associated signature; candidate for reversal query",
    "Long-term treatment-associated remodeling; candidate for mimic query",
    "Short-term imatinib-associated remodeling; candidate for mimic query"
  ),
  stringsAsFactors = FALSE
)

TOP_N_CMAP <- 150
MIN_SIGNATURE_GENES_PER_DIRECTION <- 50
MIN_NOMINAL_GENES_PER_DIRECTION <- 25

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

safe_read_rds <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop_clear(paste0("Missing input:\n", path))
    return(NULL)
  }
  
  readRDS(path)
}

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

collapse_vec <- function(x, n = 20) {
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

clean_gene <- function(x) {
  toupper(trimws(as.character(x)))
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

extract_expr_cd_rd <- function(obj, cohort) {
  expr <- NULL
  cd <- NULL
  rd <- NULL
  assay_used <- NA_character_
  
  if (inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop_clear("SummarizedExperiment package is needed.")
    }
    
    assay_names <- SummarizedExperiment::assayNames(obj)
    preferred <- c("logcounts", "logCPM", "vst", "exprs", "expression", "counts")
    chosen <- assay_names[1]
    
    for (p in preferred) {
      hit <- assay_names[tolower(assay_names) == tolower(p)]
      if (length(hit) > 0) {
        chosen <- hit[1]
        break
      }
    }
    
    expr <- SummarizedExperiment::assay(obj, chosen)
    cd <- as.data.frame(SummarizedExperiment::colData(obj))
    rd <- as.data.frame(SummarizedExperiment::rowData(obj))
    assay_used <- chosen
    
  } else if (inherits(obj, "ExpressionSet")) {
    if (!requireNamespace("Biobase", quietly = TRUE)) {
      stop_clear("Biobase package is needed.")
    }
    
    expr <- Biobase::exprs(obj)
    cd <- as.data.frame(Biobase::pData(obj))
    rd <- as.data.frame(Biobase::fData(obj))
    assay_used <- "exprs"
    
  } else if (is.list(obj)) {
    possible_expr <- c("expr", "exprs", "expression", "counts", "logcounts", "assay")
    for (nm in possible_expr) {
      if (!is.null(obj[[nm]])) {
        expr <- obj[[nm]]
        assay_used <- nm
        break
      }
    }
    
    possible_cd <- c("colData", "pData", "pheno", "metadata", "sample_info")
    for (nm in possible_cd) {
      if (!is.null(obj[[nm]])) {
        cd <- as.data.frame(obj[[nm]])
        break
      }
    }
    
    possible_rd <- c("rowData", "fData", "feature_data", "features")
    for (nm in possible_rd) {
      if (!is.null(obj[[nm]])) {
        rd <- as.data.frame(obj[[nm]])
        break
      }
    }
    
  } else {
    stop_clear(paste0("Unsupported object type for ", cohort, ": ", class(obj)[1]))
  }
  
  expr <- as.matrix(expr)
  
  if (is.null(colnames(expr))) {
    colnames(expr) <- paste0(cohort, "_sample_", seq_len(ncol(expr)))
  }
  
  if (is.null(rownames(expr))) {
    rownames(expr) <- paste0(cohort, "_gene_", seq_len(nrow(expr)))
  }
  
  if (is.null(cd) || nrow(cd) != ncol(expr)) {
    cd <- data.frame(row.names = colnames(expr))
  }
  
  if (is.null(rownames(cd))) {
    rownames(cd) <- colnames(expr)
  }
  
  if (is.null(rd) || nrow(rd) != nrow(expr)) {
    rd <- data.frame(row.names = rownames(expr))
  }
  
  list(expr = expr, coldata = cd, rowdata = rd, assay_used = assay_used)
}

choose_gene_symbols <- function(expr, rd) {
  gene_symbols <- rownames(expr)
  
  if (!is.null(rd) && nrow(rd) == nrow(expr)) {
    candidate_cols <- c(
      "gene_symbol", "Gene Symbol", "symbol", "SYMBOL",
      "hgnc_symbol", "HGNC.symbol", "external_gene_name",
      "gene_name", "GeneName", "feature_name"
    )
    
    for (cc in candidate_cols) {
      if (cc %in% colnames(rd)) {
        vals <- trimws(as.character(rd[[cc]]))
        if (sum(!is.na(vals) & vals != "") > 0.5 * length(vals)) {
          gene_symbols <- vals
          break
        }
      }
    }
  }
  
  gene_symbols <- clean_gene(gene_symbols)
  bad <- is.na(gene_symbols) | gene_symbols == ""
  gene_symbols[bad] <- clean_gene(rownames(expr))[bad]
  
  gene_symbols
}

collapse_by_gene <- function(expr, genes) {
  expr <- as.matrix(expr)
  genes <- clean_gene(genes)
  
  keep <- !is.na(genes) & genes != ""
  expr <- expr[keep, , drop = FALSE]
  genes <- genes[keep]
  
  rs <- rowsum(expr, group = genes, reorder = FALSE)
  counts <- as.numeric(table(genes)[rownames(rs)])
  rs <- sweep(rs, 1, counts, "/")
  rs
}

rank_inverse_normal <- function(x) {
  x <- as.numeric(x)
  r <- rank(x, ties.method = "average", na.last = "keep")
  n <- sum(!is.na(r))
  out <- rep(NA_real_, length(x))
  out[!is.na(r)] <- stats::qnorm((r[!is.na(r)] - 0.5) / n)
  out
}

safe_wilcox_gene <- function(x, g, group_a, group_b) {
  keep <- !is.na(x) & !is.na(g) & g %in% c(group_a, group_b)
  x <- as.numeric(x[keep])
  g <- as.character(g[keep])
  
  if (length(unique(g)) != 2) return(NA_real_)
  if (min(table(g)) < 2) return(NA_real_)
  
  tryCatch(
    stats::wilcox.test(x ~ factor(g, levels = c(group_a, group_b)), exact = FALSE)$p.value,
    error = function(e) NA_real_
  )
}

cohens_d <- function(x, g, group_a, group_b) {
  keep <- !is.na(x) & !is.na(g) & g %in% c(group_a, group_b)
  x <- as.numeric(x[keep])
  g <- as.character(g[keep])
  
  xa <- x[g == group_a]
  xb <- x[g == group_b]
  
  if (length(xa) < 2 || length(xb) < 2) return(NA_real_)
  
  s_pooled <- sqrt(((length(xa) - 1) * stats::var(xa) + (length(xb) - 1) * stats::var(xb)) /
                     (length(xa) + length(xb) - 2))
  
  if (is.na(s_pooled) || s_pooled == 0) return(NA_real_)
  
  (mean(xb) - mean(xa)) / s_pooled
}

standardize_group_from_locked_map <- function(cohort, sample_ids, locked_map) {
  cohort_col <- find_col(locked_map, c("^cohort$", "dataset", "gse"), TRUE, "cohort column")
  sample_col <- find_col(locked_map, c("sample_id", "sample", "geo_accession", "gsm", "id"), TRUE, "sample column")
  group_col <- find_col(locked_map, c("locked_group", "^group$", "condition", "state"), TRUE, "group column")
  
  lm <- locked_map[as.character(locked_map[[cohort_col]]) == cohort, , drop = FALSE]
  
  if (nrow(lm) == 0) {
    stop_clear(paste0("No locked group rows found for ", cohort))
  }
  
  map <- setNames(as.character(lm[[group_col]]), as.character(lm[[sample_col]]))
  group <- unname(map[sample_ids])
  
  if (any(is.na(group))) {
    bad <- sample_ids[is.na(group)]
    stop_clear(paste0(
      "Locked group map missing samples for ", cohort, ":\n",
      paste(bad, collapse = "; ")
    ))
  }
  
  group
}

save_dual_plot <- function(plot_obj, stem, width = 8, height = 6) {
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

LOG_FILE <- file.path(OUT_DIR, "99_CMap_signature_input_console_log.txt")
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
log_msg("CMap/LINCS SIGNATURE INPUT PACKAGE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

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

library(ggplot2)

############################################################
# Step 1. Load sample maps and optional provenance
############################################################

log_msg("[STEP 1] Loading locked sample map and provenance table...")

locked_map <- safe_read_csv(LOCKED_GROUP_MAP, required = TRUE)

provenance <- safe_read_csv(GENE_MODULE_PROVENANCE, required = FALSE)

if (!is.null(provenance)) {
  ferro_genes <- unique(clean_gene(provenance$gene))
  ferro_genes <- ferro_genes[!is.na(ferro_genes) & ferro_genes != ""]
} else {
  ferro_genes <- character(0)
}

log_msg("[INFO] Ferroptosis/redox provenance genes available: ", length(ferro_genes))

############################################################
# Step 2. Load cohorts and build expression matrices
############################################################

log_msg("[STEP 2] Loading bulk cohorts and building gene-level matrices...")

expr_list <- list()
sample_map_rows <- list()
coverage_rows <- list()

for (cohort in names(SE_FILES)) {
  log_msg("[COHORT] ", cohort)
  
  obj <- safe_read_rds(SE_FILES[[cohort]])
  ex <- extract_expr_cd_rd(obj, cohort)
  
  expr <- ex$expr
  rd <- ex$rowdata
  
  genes <- choose_gene_symbols(expr, rd)
  expr_gene <- collapse_by_gene(expr, genes)
  
  sample_ids <- colnames(expr_gene)
  groups <- standardize_group_from_locked_map(cohort, sample_ids, locked_map)
  
  expr_list[[cohort]] <- expr_gene
  
  sample_map_rows[[cohort]] <- data.frame(
    cohort = cohort,
    sample_id = sample_ids,
    locked_group = groups,
    assay_used = ex$assay_used,
    stringsAsFactors = FALSE
  )
  
  coverage_rows[[cohort]] <- data.frame(
    cohort = cohort,
    n_raw_rows = nrow(expr),
    n_collapsed_genes = nrow(expr_gene),
    n_samples = ncol(expr_gene),
    n_ferro_redox_genes_present = sum(ferro_genes %in% rownames(expr_gene)),
    pct_ferro_redox_genes_present = ifelse(length(ferro_genes) > 0, 100 * sum(ferro_genes %in% rownames(expr_gene)) / length(ferro_genes), NA_real_),
    stringsAsFactors = FALSE
  )
}

sample_map <- do.call(rbind, sample_map_rows)
coverage_df <- do.call(rbind, coverage_rows)

write_csv_safe(sample_map, "01_bulk_signature_input_sample_map.csv")
write_csv_safe(coverage_df, "02_bulk_signature_gene_coverage.csv")
write_csv_safe(sample_map, "bulk_signature_input_sample_map.csv", out_dir = TABLE_DIR)
write_csv_safe(coverage_df, "bulk_signature_gene_coverage.csv", out_dir = TABLE_DIR)

############################################################
# Step 3. Differential signatures
############################################################

log_msg("[STEP 3] Computing rank-based differential signatures...")

de_rows <- list()
k <- 1

for (i in seq_len(nrow(SIGNATURES))) {
  sig <- SIGNATURES[i, ]
  cohort <- sig$cohort
  
  expr_gene <- expr_list[[cohort]]
  
  sm <- sample_map[sample_map$cohort == cohort, , drop = FALSE]
  groups <- setNames(sm$locked_group, sm$sample_id)
  
  samples_use <- sm$sample_id[sm$locked_group %in% c(sig$group_a, sig$group_b)]
  
  if (length(samples_use) < 4) {
    stop_clear(paste0("Too few samples for signature ", sig$signature_id))
  }
  
  x <- expr_gene[, samples_use, drop = FALSE]
  g <- groups[samples_use]
  
  for (gene in rownames(x)) {
    vals <- as.numeric(x[gene, ])
    
    xa <- vals[g == sig$group_a]
    xb <- vals[g == sig$group_b]
    
    mean_a <- mean(xa, na.rm = TRUE)
    mean_b <- mean(xb, na.rm = TRUE)
    median_a <- median(xa, na.rm = TRUE)
    median_b <- median(xb, na.rm = TRUE)
    
    logfc_like <- mean_b - mean_a
    median_shift <- median_b - median_a
    
    p <- safe_wilcox_gene(vals, g, sig$group_a, sig$group_b)
    d <- cohens_d(vals, g, sig$group_a, sig$group_b)
    
    de_rows[[k]] <- data.frame(
      signature_id = sig$signature_id,
      cohort = cohort,
      contrast_label = sig$contrast_label,
      biological_question = sig$biological_question,
      group_a = sig$group_a,
      group_b = sig$group_b,
      gene = gene,
      n_group_a = sum(g == sig$group_a),
      n_group_b = sum(g == sig$group_b),
      mean_group_a = mean_a,
      mean_group_b = mean_b,
      median_group_a = median_a,
      median_group_b = median_b,
      logFC_like_groupB_minus_A = logfc_like,
      median_shift_groupB_minus_A = median_shift,
      cohens_d_groupB_minus_A = d,
      wilcoxon_p = p,
      is_ferroptosis_redox_gene = gene %in% ferro_genes,
      stringsAsFactors = FALSE
    )
    
    k <- k + 1
  }
}

de_all <- do.call(rbind, de_rows)

de_all$fdr_within_signature <- ave(
  de_all$wilcoxon_p,
  de_all$signature_id,
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

de_all$rank_score <- sign(de_all$logFC_like_groupB_minus_A) *
  (-log10(pmax(de_all$wilcoxon_p, .Machine$double.xmin)))

de_all$rank_score[is.na(de_all$rank_score)] <- 0

de_all$abs_rank_score <- abs(de_all$rank_score)
de_all$abs_logFC_like <- abs(de_all$logFC_like_groupB_minus_A)

write_csv_safe(de_all, "03_signature_differential_results_all.csv")
write_csv_safe(de_all, "signature_differential_results_all.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Differential result rows: ", nrow(de_all))

############################################################
# Step 4. Build CMap top/bottom signatures
############################################################

log_msg("[STEP 4] Building CMap/LINCS top/bottom query gene sets...")

query_rows <- list()
q <- 1

for (sig_id in unique(de_all$signature_id)) {
  d <- de_all[de_all$signature_id == sig_id, , drop = FALSE]
  
  d <- d[!is.na(d$gene) & d$gene != "" & is.finite(d$rank_score), , drop = FALSE]
  
  up <- d[d$logFC_like_groupB_minus_A > 0, , drop = FALSE]
  down <- d[d$logFC_like_groupB_minus_A < 0, , drop = FALSE]
  
  up <- up[order(-up$rank_score, -up$abs_logFC_like), , drop = FALSE]
  down <- down[order(up$rank_score[0]), , drop = FALSE] # placeholder overwritten below
  down <- d[d$logFC_like_groupB_minus_A < 0, , drop = FALSE]
  down <- down[order(down$rank_score, -down$abs_logFC_like), , drop = FALSE]
  
  up_top <- head(up, TOP_N_CMAP)
  down_top <- head(down, TOP_N_CMAP)
  
  if (nrow(up_top) > 0) {
    query_rows[[q]] <- data.frame(
      signature_id = sig_id,
      direction = "UP_in_group_B",
      rank = seq_len(nrow(up_top)),
      gene = up_top$gene,
      logFC_like_groupB_minus_A = up_top$logFC_like_groupB_minus_A,
      wilcoxon_p = up_top$wilcoxon_p,
      fdr_within_signature = up_top$fdr_within_signature,
      rank_score = up_top$rank_score,
      is_ferroptosis_redox_gene = up_top$is_ferroptosis_redox_gene,
      stringsAsFactors = FALSE
    )
    q <- q + 1
  }
  
  if (nrow(down_top) > 0) {
    query_rows[[q]] <- data.frame(
      signature_id = sig_id,
      direction = "DOWN_in_group_B",
      rank = seq_len(nrow(down_top)),
      gene = down_top$gene,
      logFC_like_groupB_minus_A = down_top$logFC_like_groupB_minus_A,
      wilcoxon_p = down_top$wilcoxon_p,
      fdr_within_signature = down_top$fdr_within_signature,
      rank_score = down_top$rank_score,
      is_ferroptosis_redox_gene = down_top$is_ferroptosis_redox_gene,
      stringsAsFactors = FALSE
    )
    q <- q + 1
  }
}

query_table <- do.call(rbind, query_rows)

write_csv_safe(query_table, "04_CMap_query_genesets_top_bottom.csv")
write_csv_safe(query_table, "CMap_query_genesets_top_bottom.csv", out_dir = TABLE_DIR)

############################################################
# Step 5. Overlap summary
############################################################

log_msg("[STEP 5] Computing signature overlap diagnostics...")

overlap_rows <- list()
o <- 1

sig_ids <- unique(query_table$signature_id)

for (i in seq_along(sig_ids)) {
  for (j in seq_along(sig_ids)) {
    if (j <= i) next
    
    s1 <- sig_ids[i]
    s2 <- sig_ids[j]
    
    for (dirn in c("UP_in_group_B", "DOWN_in_group_B")) {
      g1 <- query_table$gene[query_table$signature_id == s1 & query_table$direction == dirn]
      g2 <- query_table$gene[query_table$signature_id == s2 & query_table$direction == dirn]
      
      overlap_rows[[o]] <- data.frame(
        signature_1 = s1,
        signature_2 = s2,
        direction = dirn,
        n_signature_1 = length(unique(g1)),
        n_signature_2 = length(unique(g2)),
        n_overlap = length(intersect(unique(g1), unique(g2))),
        jaccard = length(intersect(unique(g1), unique(g2))) / length(union(unique(g1), unique(g2))),
        overlap_genes = paste(intersect(unique(g1), unique(g2)), collapse = ";"),
        stringsAsFactors = FALSE
      )
      o <- o + 1
    }
    
    # Cross-direction overlap: useful to see reversal between disease and treatment.
    g1_up <- query_table$gene[query_table$signature_id == s1 & query_table$direction == "UP_in_group_B"]
    g1_down <- query_table$gene[query_table$signature_id == s1 & query_table$direction == "DOWN_in_group_B"]
    g2_up <- query_table$gene[query_table$signature_id == s2 & query_table$direction == "UP_in_group_B"]
    g2_down <- query_table$gene[query_table$signature_id == s2 & query_table$direction == "DOWN_in_group_B"]
    
    overlap_rows[[o]] <- data.frame(
      signature_1 = s1,
      signature_2 = s2,
      direction = "UP_sig1_vs_DOWN_sig2",
      n_signature_1 = length(unique(g1_up)),
      n_signature_2 = length(unique(g2_down)),
      n_overlap = length(intersect(unique(g1_up), unique(g2_down))),
      jaccard = length(intersect(unique(g1_up), unique(g2_down))) / length(union(unique(g1_up), unique(g2_down))),
      overlap_genes = paste(intersect(unique(g1_up), unique(g2_down)), collapse = ";"),
      stringsAsFactors = FALSE
    )
    o <- o + 1
    
    overlap_rows[[o]] <- data.frame(
      signature_1 = s1,
      signature_2 = s2,
      direction = "DOWN_sig1_vs_UP_sig2",
      n_signature_1 = length(unique(g1_down)),
      n_signature_2 = length(unique(g2_up)),
      n_overlap = length(intersect(unique(g1_down), unique(g2_up))),
      jaccard = length(intersect(unique(g1_down), unique(g2_up))) / length(union(unique(g1_down), unique(g2_up))),
      overlap_genes = paste(intersect(unique(g1_down), unique(g2_up)), collapse = ";"),
      stringsAsFactors = FALSE
    )
    o <- o + 1
  }
}

overlap_summary <- do.call(rbind, overlap_rows)

write_csv_safe(overlap_summary, "05_signature_overlap_summary.csv")
write_csv_safe(overlap_summary, "signature_overlap_summary.csv", out_dir = TABLE_DIR)

############################################################
# Step 6. Write UP/DOWN text file for manual CMap/CLUE query
############################################################

log_msg("[STEP 6] Writing UP/DOWN gene-list text file...")

txt_path <- file.path(OUT_DIR, "06_CMap_query_UP_DOWN_gene_lists.txt")

con <- file(txt_path, open = "wt", encoding = "UTF-8")

writeLines("CMap/LINCS query gene lists", con)
writeLines(make_line("="), con)
writeLines(paste0("Generated: ", now_chr()), con)
writeLines(paste0("Top N per direction: ", TOP_N_CMAP), con)
writeLines("", con)

for (sig_id in unique(query_table$signature_id)) {
  writeLines(make_line("-"), con)
  writeLines(sig_id, con)
  writeLines(make_line("-"), con)
  
  d_up <- query_table[query_table$signature_id == sig_id & query_table$direction == "UP_in_group_B", , drop = FALSE]
  d_down <- query_table[query_table$signature_id == sig_id & query_table$direction == "DOWN_in_group_B", , drop = FALSE]
  
  writeLines("UP genes:", con)
  writeLines(paste(d_up$gene, collapse = "\t"), con)
  writeLines("", con)
  
  writeLines("DOWN genes:", con)
  writeLines(paste(d_down$gene, collapse = "\t"), con)
  writeLines("", con)
}

close(con)

log_msg("[WRITE] ", rel_path_safe(txt_path))

############################################################
# Step 7. Diagnostics plots
############################################################

log_msg("[STEP 7] Making signature diagnostic plots...")

diag_summary <- aggregate(
  gene ~ signature_id + direction,
  data = query_table,
  FUN = length
)
names(diag_summary)[names(diag_summary) == "gene"] <- "n_query_genes"

ferro_diag <- aggregate(
  is_ferroptosis_redox_gene ~ signature_id + direction,
  data = query_table,
  FUN = sum
)
names(ferro_diag)[names(ferro_diag) == "is_ferroptosis_redox_gene"] <- "n_ferro_redox_genes"

diag_summary <- merge(diag_summary, ferro_diag, by = c("signature_id", "direction"), all.x = TRUE)
diag_summary$pct_ferro_redox_genes <- round(100 * diag_summary$n_ferro_redox_genes / diag_summary$n_query_genes, 2)

write_csv_safe(diag_summary, "07_signature_diagnostic_plots_summary.csv")
write_csv_safe(diag_summary, "signature_diagnostic_plots_summary.csv", out_dir = TABLE_DIR)

p_volcano <- ggplot(
  de_all,
  aes(x = logFC_like_groupB_minus_A, y = -log10(pmax(wilcoxon_p, .Machine$double.xmin)))
) +
  geom_point(aes(alpha = is_ferroptosis_redox_gene), size = 0.6, color = "grey20") +
  facet_wrap(~ signature_id, scales = "free") +
  theme_bw(base_size = 10) +
  labs(
    title = "CMap input signature diagnostics",
    subtitle = "Rank-based bulk contrasts; ferroptosis/redox genes are highlighted by alpha",
    x = "Mean shift / logFC-like value (group B − group A)",
    y = "-log10(Wilcoxon P)"
  ) +
  scale_alpha_manual(values = c(`FALSE` = 0.25, `TRUE` = 0.95), name = "Ferroptosis/redox gene") +
  theme(
    plot.title = element_text(face = "bold"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_volcano, "CMap_signature_diagnostic_volcano", width = 11, height = 4.6)

p_query_count <- ggplot(
  diag_summary,
  aes(x = signature_id, y = n_query_genes, fill = direction)
) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65) +
  theme_bw(base_size = 10) +
  labs(
    title = "CMap query gene counts",
    subtitle = "Each query should have sufficient UP and DOWN genes",
    x = NULL,
    y = "Number of query genes"
  ) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid.minor = element_blank()
  )

save_dual_plot(p_query_count, "CMap_query_gene_count_diagnostic", width = 8.5, height = 4.8)

############################################################
# Step 8. Summary / Go-No-Go
############################################################

log_msg("[STEP 8] Writing CMap signature package summary...")

sig_summary_rows <- list()

for (sig_id in unique(de_all$signature_id)) {
  d <- de_all[de_all$signature_id == sig_id, , drop = FALSE]
  qd <- query_table[query_table$signature_id == sig_id, , drop = FALSE]
  
  up_n <- sum(qd$direction == "UP_in_group_B")
  down_n <- sum(qd$direction == "DOWN_in_group_B")
  
  up_nominal <- sum(d$logFC_like_groupB_minus_A > 0 & d$wilcoxon_p <= 0.05, na.rm = TRUE)
  down_nominal <- sum(d$logFC_like_groupB_minus_A < 0 & d$wilcoxon_p <= 0.05, na.rm = TRUE)
  
  ferro_in_top <- sum(qd$is_ferroptosis_redox_gene, na.rm = TRUE)
  
  sig_summary_rows[[sig_id]] <- data.frame(
    signature_id = sig_id,
    cohort = unique(d$cohort)[1],
    contrast_label = unique(d$contrast_label)[1],
    biological_question = unique(d$biological_question)[1],
    n_total_genes_tested = nrow(d),
    n_query_up = up_n,
    n_query_down = down_n,
    n_nominal_up_p005 = up_nominal,
    n_nominal_down_p005 = down_nominal,
    n_ferro_redox_genes_in_top_queries = ferro_in_top,
    query_ready = up_n >= MIN_SIGNATURE_GENES_PER_DIRECTION &&
      down_n >= MIN_SIGNATURE_GENES_PER_DIRECTION &&
      up_nominal >= MIN_NOMINAL_GENES_PER_DIRECTION &&
      down_nominal >= MIN_NOMINAL_GENES_PER_DIRECTION,
    stringsAsFactors = FALSE
  )
}

sig_summary <- do.call(rbind, sig_summary_rows)

n_query_ready <- sum(sig_summary$query_ready, na.rm = TRUE)

overall_recommendation <- ifelse(
  n_query_ready >= 2,
  "GO_CMAP_LINCS_PILOT_WITH_CLASS_LEVEL_GATE",
  ifelse(
    n_query_ready == 1,
    "CONDITIONAL_CMAP_PILOT_ONE_SIGNATURE_ONLY",
    "NO_GO_CMAP_SIGNATURES_TOO_WEAK"
  )
)

summary_df <- data.frame(
  item = c(
    "signatures_defined",
    "signatures_query_ready",
    "top_n_per_direction",
    "minimum_query_genes_per_direction",
    "minimum_nominal_genes_per_direction",
    "ferroptosis_redox_genes_available_for_annotation",
    "overall_recommendation",
    "next_step"
  ),
  value = c(
    nrow(SIGNATURES),
    n_query_ready,
    TOP_N_CMAP,
    MIN_SIGNATURE_GENES_PER_DIRECTION,
    MIN_NOMINAL_GENES_PER_DIRECTION,
    length(ferro_genes),
    overall_recommendation,
    ifelse(
      overall_recommendation == "NO_GO_CMAP_SIGNATURES_TOO_WEAK",
      "Do not run CMap/LINCS. Move to manuscript rewrite and reproducibility package.",
      "Use 06_CMap_query_UP_DOWN_gene_lists.txt or 04_CMap_query_genesets_top_bottom.csv for controlled CMap/CLUE pilot."
    )
  ),
  stringsAsFactors = FALSE
)

# Add per-signature summary underneath as wide enough CSV.
summary_out <- rbind(
  summary_df,
  data.frame(
    item = paste0("signature__", sig_summary$signature_id, "__query_ready"),
    value = as.character(sig_summary$query_ready),
    stringsAsFactors = FALSE
  ),
  data.frame(
    item = paste0("signature__", sig_summary$signature_id, "__n_query_up_down"),
    value = paste0(sig_summary$n_query_up, "/", sig_summary$n_query_down),
    stringsAsFactors = FALSE
  ),
  data.frame(
    item = paste0("signature__", sig_summary$signature_id, "__n_nominal_up_down"),
    value = paste0(sig_summary$n_nominal_up_p005, "/", sig_summary$n_nominal_down_p005),
    stringsAsFactors = FALSE
  )
)

write_csv_safe(sig_summary, "08a_CMap_signature_per_signature_summary.csv")
write_csv_safe(sig_summary, "CMap_signature_per_signature_summary.csv", out_dir = TABLE_DIR)

write_csv_safe(summary_out, "08_CMap_signature_package_summary.csv")
write_csv_safe(summary_out, "CMap_signature_package_summary.csv", out_dir = TABLE_DIR)

############################################################
# Step 9. Decision report
############################################################

log_msg("[STEP 9] Writing next-step decision report...")

decision_lines <- c(
  "CMap/LINCS SIGNATURE INPUT PACKAGE DECISION",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Signatures defined: ", nrow(SIGNATURES)),
  paste0("Signatures query-ready: ", n_query_ready),
  paste0("Recommendation: ", overall_recommendation),
  "",
  "Interpretation:",
  "This package only prepares CMap/LINCS input signatures.",
  "It does not prove perturbational connectivity.",
  "",
  "Proceed only if:",
  "- at least two signatures are query-ready, and",
  "- CMap output shows class-level coherence, not random drug lists.",
  "",
  "Desired class-level coherent hits:",
  "- BCR-ABL/TKI-related compounds",
  "- redox/ferroptosis modulators",
  "- mitochondrial/OXPHOS perturbagens",
  "- mTOR/MYC/cell-cycle perturbagens",
  "- proteostasis/UPR perturbagens",
  "",
  "If CMap output is random:",
  "Delete it from main manuscript. At most mention as not pursued; do not force a Figure 5.",
  "",
  "Files to send back now:",
  "1) console output",
  "2) 08_CMap_signature_package_summary.csv",
  "3) 09_next_step_CMap_signature_package_decision.txt",
  make_line("=")
)

writeLines(
  decision_lines,
  file.path(OUT_DIR, "09_next_step_CMap_signature_package_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "09_next_step_CMap_signature_package_decision.txt")))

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
log_msg("CMap/LINCS SIGNATURE INPUT PACKAGE COMPLETE")
log_msg("Signatures defined: ", nrow(SIGNATURES))
log_msg("Signatures query-ready: ", n_query_ready)
log_msg("Recommendation: ", overall_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) ", file.path(OUT_DIR, "08_CMap_signature_package_summary.csv"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "09_next_step_CMap_signature_package_decision.txt"), "\n", sep = "")
cat("\n")