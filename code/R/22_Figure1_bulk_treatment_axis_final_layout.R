############################################################
# 25_Figure1_bulk_treatment_axis_final_layout.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build final manuscript-oriented Figure 1:
#   bulk therapy-associated ferroptosis/redox remodeling.
#
# Main Figure 1:
#   A) GSE279135 CFVI/CFVI-like score across CTRL, Dx, 12M TKI
#   B) GSE33075 CFVI/CFVI-like score across CTRL, Dx, 1M imatinib
#   C) Ferroptosis/redox module remodeling across locked contrasts
#
# Guardrails:
#   - This is the main backbone figure.
#   - Do not overstate cross-cohort absolute comparability.
#   - GSE33075 supports treatment-shift direction, not identical scaling.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

SE_FILES <- c(
  GSE279135 = file.path(ROOT, "data_processed", "bulk", "GSE279135_SE.rds"),
  GSE33075  = file.path(ROOT, "data_processed", "bulk", "GSE33075_SE.rds")
)

CFVI_MODEL_FILE <- file.path(
  ROOT,
  "data_processed",
  "bulk",
  "CFVI_v1_model_GSE279135.rds"
)

GENESET_RDS <- file.path(
  ROOT,
  "data_raw",
  "gene_sets",
  "ferroptosis_redox_genesets_core.rds"
)

GENESET_GMT <- file.path(
  ROOT,
  "data_raw",
  "gene_sets",
  "ferroptosis_redox.gmt"
)

LOCKED_GROUP_MAP <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "bulk_regulatory_program_locked_reanalysis",
  "04_locked_bulk_sample_group_map.csv"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "Figure1_bulk_treatment_axis_final_layout"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "Figure1_bulk_treatment_axis_final"
)

FIG_DIR <- file.path(
  ROOT,
  "results",
  "manuscript_figures",
  "Figure1_bulk_treatment_axis_final"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

MODULES_CORE <- c(
  "FRG_Driver_core",
  "FRG_Suppressor_core",
  "Iron_Metabolism_core",
  "Antioxidant_GPX4_axis",
  "Lipid_Peroxidation_core",
  "GSH_NADPH_axis"
)

MODULE_LABELS <- c(
  FRG_Driver_core = "FRG driver",
  FRG_Suppressor_core = "FRG suppressor",
  Iron_Metabolism_core = "Iron metabolism",
  Antioxidant_GPX4_axis = "GPX4 antioxidant",
  Lipid_Peroxidation_core = "Lipid peroxidation",
  GSH_NADPH_axis = "GSH/NADPH"
)

GROUP_LEVELS <- list(
  GSE279135 = c("CTRL", "CML_Dx", "CML_12M_TKI"),
  GSE33075  = c("CTRL", "CML_Dx", "CML_1M_IM")
)

GROUP_LABELS <- c(
  CTRL = "CTRL",
  CML_Dx = "CML Dx",
  CML_12M_TKI = "12M TKI",
  CML_1M_IM = "1M imatinib"
)

GROUP_COLORS <- c(
  CTRL = "#4C78A8",
  CML_Dx = "#E76F51",
  CML_12M_TKI = "#2A9D8F",
  CML_1M_IM = "#2A9D8F"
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

row_z <- function(mat) {
  mat <- as.matrix(mat)
  rm <- rowMeans(mat, na.rm = TRUE)
  rs <- apply(mat, 1, stats::sd, na.rm = TRUE)
  rs[is.na(rs) | rs == 0] <- NA_real_
  
  out <- sweep(mat, 1, rm, "-")
  out <- sweep(out, 1, rs, "/")
  out[is.na(out)] <- 0
  
  out
}

z_vec <- function(x) {
  x <- as.numeric(x)
  s <- stats::sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  
  if (is.na(s) || s == 0) return(rep(0, length(x)))
  
  as.numeric((x - m) / s)
}

format_p <- function(p) {
  ifelse(
    is.na(p),
    "P = NA",
    ifelse(
      p < 0.001,
      "P < 0.001",
      paste0("P = ", formatC(p, format = "f", digits = 3))
    )
  )
}

format_p_short <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  formatC(p, format = "f", digits = 3)
}

sig_label <- function(fdr) {
  out <- rep("", length(fdr))
  out[!is.na(fdr) & fdr <= 0.10] <- "†"
  out[!is.na(fdr) & fdr <= 0.05] <- "*"
  out[!is.na(fdr) & fdr <= 0.01] <- "**"
  out[!is.na(fdr) & fdr <= 0.001] <- "***"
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

save_dual_plot <- function(plot_obj, stem, width = 9, height = 6) {
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = 360)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height, device = cairo_pdf)
  
  log_msg("[WRITE] plot: ", rel_path_safe(png_path))
  log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  
  invisible(TRUE)
}

standardize_group <- function(cohort, x) {
  y <- tolower(as.character(x))
  
  out <- rep(NA_character_, length(y))
  
  out[grepl("ctrl|control|healthy|normal", y)] <- "CTRL"
  
  out[
    is.na(out) &
      grepl("12|12m|month 12|12 month|nilotinib|tki", y)
  ] <- "CML_12M_TKI"
  
  out[
    is.na(out) &
      grepl("1m|1 m|1_month|1 month|month 1|imatinib|\\bim\\b", y)
  ] <- "CML_1M_IM"
  
  out[
    is.na(out) &
      grepl("dx|diagnosis|diagnosed|baseline|untreated|newly", y)
  ] <- "CML_Dx"
  
  out[is.na(out) & grepl("cml", y)] <- "CML_Dx"
  
  out
}

extract_expr_cd_rd <- function(obj, cohort) {
  expr <- NULL
  cd <- NULL
  rd <- NULL
  assay_used <- NA_character_
  
  if (inherits(obj, "SummarizedExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop_clear("SummarizedExperiment package is needed to read SE objects.")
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
      stop_clear("Biobase package is needed to read ExpressionSet objects.")
    }
    
    expr <- Biobase::exprs(obj)
    cd <- as.data.frame(Biobase::pData(obj))
    rd <- as.data.frame(Biobase::fData(obj))
    assay_used <- "exprs"
    
  } else if (is.matrix(obj) || is.data.frame(obj)) {
    expr <- as.matrix(obj)
    cd <- data.frame(row.names = colnames(expr))
    rd <- data.frame(row.names = rownames(expr))
    assay_used <- "matrix"
    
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
  
  list(
    expr = expr,
    coldata = cd,
    rowdata = rd,
    assay_used = assay_used
  )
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
        vals <- as.character(rd[[cc]])
        vals <- trimws(vals)
        
        if (sum(!is.na(vals) & vals != "") > 0.5 * length(vals)) {
          gene_symbols <- vals
          break
        }
      }
    }
  }
  
  gene_symbols <- toupper(trimws(as.character(gene_symbols)))
  gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <- toupper(rownames(expr))[is.na(gene_symbols) | gene_symbols == ""]
  
  gene_symbols
}

collapse_by_gene <- function(expr, genes) {
  expr <- as.matrix(expr)
  genes <- toupper(trimws(as.character(genes)))
  
  keep <- !is.na(genes) & genes != "" & !is.na(rownames(expr))
  expr <- expr[keep, , drop = FALSE]
  genes <- genes[keep]
  
  rs <- rowsum(expr, group = genes, reorder = FALSE)
  counts <- as.numeric(table(genes)[rownames(rs)])
  rs <- sweep(rs, 1, counts, "/")
  
  rs
}

read_gene_sets <- function() {
  if (file.exists(GENESET_RDS)) {
    gs <- readRDS(GENESET_RDS)
    
    if (is.list(gs) && !is.data.frame(gs)) {
      out <- lapply(gs, function(x) unique(toupper(trimws(as.character(unlist(x))))))
      out <- out[names(out) %in% MODULES_CORE]
      if (length(out) > 0) return(out)
    }
    
    if (is.data.frame(gs)) {
      module_col <- find_col(gs, c("module", "geneset", "gene_set", "set_name"), TRUE, "module column in gene set RDS")
      gene_col <- find_col(gs, c("^gene$", "symbol", "gene_symbol", "hgnc"), TRUE, "gene column in gene set RDS")
      
      split_genes <- split(toupper(trimws(as.character(gs[[gene_col]]))), gs[[module_col]])
      split_genes <- lapply(split_genes, unique)
      split_genes <- split_genes[names(split_genes) %in% MODULES_CORE]
      
      if (length(split_genes) > 0) return(split_genes)
    }
  }
  
  if (file.exists(GENESET_GMT)) {
    lines <- readLines(GENESET_GMT, warn = FALSE)
    parsed <- strsplit(lines, "\t")
    
    out <- list()
    for (x in parsed) {
      if (length(x) >= 3) {
        nm <- x[1]
        genes <- unique(toupper(trimws(x[-c(1, 2)])))
        out[[nm]] <- genes
      }
    }
    
    out <- out[names(out) %in% MODULES_CORE]
    if (length(out) > 0) return(out)
  }
  
  stop_clear("Could not load ferroptosis/redox gene sets from RDS or GMT.")
}

coerce_named_vector <- function(x, genes = NULL, value_patterns = c("loading", "value", "mean", "sd")) {
  if (is.null(x)) return(NULL)
  
  if (is.vector(x) && !is.list(x)) {
    v <- as.numeric(x)
    
    if (!is.null(names(x))) {
      names(v) <- toupper(names(x))
    } else if (!is.null(genes) && length(genes) == length(v)) {
      names(v) <- toupper(genes)
    }
    
    return(v)
  }
  
  if (is.matrix(x)) {
    if (ncol(x) == 1) {
      v <- as.numeric(x[, 1])
      names(v) <- toupper(rownames(x))
      return(v)
    }
  }
  
  if (is.data.frame(x)) {
    gene_col <- find_col(x, c("^gene$", "symbol", "gene_symbol", "hgnc"), FALSE, "gene column")
    val_col <- NA_character_
    
    for (pat in value_patterns) {
      hit <- colnames(x)[grepl(pat, colnames(x), ignore.case = TRUE)]
      hit <- hit[vapply(x[hit], is.numeric, logical(1))]
      if (length(hit) > 0) {
        val_col <- hit[1]
        break
      }
    }
    
    if (is.na(val_col)) {
      num_cols <- colnames(x)[vapply(x, is.numeric, logical(1))]
      if (length(num_cols) > 0) val_col <- num_cols[1]
    }
    
    if (!is.na(gene_col) && !is.na(val_col)) {
      v <- as.numeric(x[[val_col]])
      names(v) <- toupper(as.character(x[[gene_col]]))
      return(v)
    }
  }
  
  NULL
}

detect_cfvi_col <- function(cd) {
  numeric_cols <- colnames(cd)[vapply(cd, is.numeric, logical(1))]
  
  if (length(numeric_cols) == 0) return(NA_character_)
  
  preferred_patterns <- c(
    "CFVI.*v1.*z",
    "CFVI_v1_z",
    "CFVI.*v1",
    "^CFVI",
    "cfvi"
  )
  
  for (pat in preferred_patterns) {
    hit <- numeric_cols[grepl(pat, numeric_cols, ignore.case = TRUE)]
    if (length(hit) > 0) return(hit[1])
  }
  
  NA_character_
}

compute_cfvi_fallback <- function(expr_gene, cfvi_model) {
  genes <- toupper(trimws(as.character(unlist(cfvi_model$genes))))
  genes <- genes[!is.na(genes) & genes != ""]
  
  loadings <- coerce_named_vector(
    cfvi_model$loadings_pc1,
    genes = genes,
    value_patterns = c("loading", "PC1", "pc1", "value")
  )
  
  if (is.null(loadings)) {
    log_msg("[WARN] CFVI loadings unavailable; fallback uses unweighted mean z score.")
    loadings <- rep(1 / length(genes), length(genes))
    names(loadings) <- genes
  }
  
  names(loadings) <- toupper(names(loadings))
  
  present <- intersect(rownames(expr_gene), names(loadings))
  
  if (length(present) < 20) {
    stop_clear(paste0("Too few CFVI genes detected for fallback scoring: ", length(present)))
  }
  
  zmat <- row_z(expr_gene[present, , drop = FALSE])
  
  w <- loadings[present]
  w[is.na(w)] <- 0
  
  score_raw <- as.numeric(crossprod(w, zmat))
  names(score_raw) <- colnames(expr_gene)
  
  score_raw
}

assign_groups <- function(cohort, sample_ids, cd, locked_map) {
  group_raw <- rep(NA_character_, length(sample_ids))
  
  if (!is.null(locked_map)) {
    cohort_col <- find_col(locked_map, c("^cohort$", "dataset", "gse"), TRUE, "cohort column in locked map")
    sample_col <- find_col(locked_map, c("sample_id", "sample", "geo_accession", "gsm", "id"), TRUE, "sample column in locked map")
    group_col <- find_col(locked_map, c("locked_group", "^group$", "condition", "state"), TRUE, "group column in locked map")
    
    lm <- locked_map[as.character(locked_map[[cohort_col]]) == cohort, , drop = FALSE]
    
    if (nrow(lm) > 0) {
      map <- setNames(as.character(lm[[group_col]]), as.character(lm[[sample_col]]))
      group_raw <- unname(map[sample_ids])
    }
  }
  
  if (all(is.na(group_raw))) {
    log_msg("[WARN] Locked group map failed for ", cohort, "; trying metadata inference.")
    
    cd_char <- as.data.frame(lapply(cd, function(x) as.character(x)), stringsAsFactors = FALSE)
    text <- apply(cd_char, 1, paste, collapse = " | ")
    group_raw <- text
  }
  
  group_std <- standardize_group(cohort, group_raw)
  
  data.frame(
    sample_id = sample_ids,
    group_raw = group_raw,
    group_std = group_std,
    stringsAsFactors = FALSE
  )
}

############################################################
# Logging
############################################################

LOG_FILE <- file.path(OUT_DIR, "99_Figure1_bulk_treatment_axis_console_log.txt")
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
log_msg("FIGURE 1 FINAL LAYOUT: BULK TREATMENT-AXIS BACKBONE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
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

log_msg("[STEP 1] Loading CFVI model, gene sets, and locked group map...")

cfvi_model <- safe_read_rds(CFVI_MODEL_FILE)
gene_sets <- read_gene_sets()

locked_map <- safe_read_csv(LOCKED_GROUP_MAP, required = FALSE)

gene_set_summary <- data.frame(
  module = names(gene_sets),
  n_genes = vapply(gene_sets, length, integer(1)),
  stringsAsFactors = FALSE
)

write_csv_safe(gene_set_summary, "01_loaded_gene_set_summary.csv")
write_csv_safe(gene_set_summary, "Figure1_loaded_gene_set_summary.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Modules loaded: ", collapse_vec(names(gene_sets)))
log_msg("[INFO] Locked group map available: ", !is.null(locked_map))

############################################################
# Step 2. Process cohorts
############################################################

log_msg("[STEP 2] Processing bulk cohorts...")

cohort_summaries <- list()
cfvi_rows <- list()
module_rows <- list()

for (cohort in names(SE_FILES)) {
  log_msg("[COHORT] ", cohort)
  
  obj <- safe_read_rds(SE_FILES[[cohort]])
  
  extracted <- extract_expr_cd_rd(obj, cohort)
  expr <- extracted$expr
  cd <- extracted$coldata
  rd <- extracted$rowdata
  
  gene_symbols <- choose_gene_symbols(expr, rd)
  expr_gene <- collapse_by_gene(expr, gene_symbols)
  
  sample_ids <- colnames(expr_gene)
  
  group_df <- assign_groups(
    cohort = cohort,
    sample_ids = sample_ids,
    cd = cd,
    locked_map = locked_map
  )
  
  if (any(is.na(group_df$group_std))) {
    bad <- group_df$sample_id[is.na(group_df$group_std)]
    stop_clear(paste0(
      "Could not standardize group labels for ", cohort, " samples:\n",
      paste(bad, collapse = "; ")
    ))
  }
  
  expected <- GROUP_LEVELS[[cohort]]
  missing_expected <- setdiff(expected, unique(group_df$group_std))
  
  if (length(missing_expected) > 0) {
    log_msg("[WARN] Missing expected groups in ", cohort, ": ", collapse_vec(missing_expected))
  }
  
  cfvi_col <- detect_cfvi_col(cd)
  
  if (!is.na(cfvi_col)) {
    cfvi_raw <- as.numeric(cd[[cfvi_col]])
    names(cfvi_raw) <- rownames(cd)
    
    if (!all(sample_ids %in% names(cfvi_raw))) {
      cfvi_raw <- as.numeric(cd[[cfvi_col]])
      names(cfvi_raw) <- sample_ids
    }
    
    cfvi_source <- paste0("colData:", cfvi_col)
  } else {
    cfvi_raw <- compute_cfvi_fallback(expr_gene, cfvi_model)
    cfvi_source <- "computed_fallback_CFVI_v1_loading_weighted_rowZ"
  }
  
  cfvi_vec <- cfvi_raw[sample_ids]
  cfvi_z <- z_vec(cfvi_vec)
  
  cfvi_df <- data.frame(
    cohort = cohort,
    sample_id = sample_ids,
    group_raw = group_df$group_raw,
    group_std = group_df$group_std,
    cfvi_score_raw = as.numeric(cfvi_vec),
    cfvi_score_z = as.numeric(cfvi_z),
    cfvi_source = cfvi_source,
    stringsAsFactors = FALSE
  )
  
  cfvi_rows[[cohort]] <- cfvi_df
  
  zmat <- row_z(expr_gene)
  
  for (mod in MODULES_CORE) {
    genes <- gene_sets[[mod]]
    if (is.null(genes)) next
    
    genes <- toupper(trimws(as.character(genes)))
    present <- intersect(genes, rownames(zmat))
    
    if (length(present) == 0) {
      score <- rep(NA_real_, ncol(zmat))
    } else {
      score <- colMeans(zmat[present, , drop = FALSE], na.rm = TRUE)
    }
    
    module_rows[[paste(cohort, mod, sep = "__")]] <- data.frame(
      cohort = cohort,
      sample_id = sample_ids,
      group_std = group_df$group_std,
      module = mod,
      module_label = MODULE_LABELS[mod],
      n_genes_defined = length(unique(genes)),
      n_genes_detected = length(present),
      detected_pct = 100 * length(present) / length(unique(genes)),
      module_score = as.numeric(score),
      stringsAsFactors = FALSE
    )
  }
  
  cohort_summaries[[cohort]] <- data.frame(
    cohort = cohort,
    object_class = paste(class(obj), collapse = ";"),
    assay_used = extracted$assay_used,
    n_genes_raw = nrow(expr),
    n_genes_collapsed = nrow(expr_gene),
    n_samples = ncol(expr_gene),
    groups_detected = collapse_vec(unique(group_df$group_std)),
    cfvi_source = cfvi_source,
    stringsAsFactors = FALSE
  )
}

cohort_summary <- do.call(rbind, cohort_summaries)
cfvi_all <- do.call(rbind, cfvi_rows)
module_all <- do.call(rbind, module_rows)

# Align CFVI sign so that in GSE279135 CTRL is higher than CML_Dx if needed.
d279 <- cfvi_all[cfvi_all$cohort == "GSE279135", , drop = FALSE]

if (all(c("CTRL", "CML_Dx") %in% unique(d279$group_std))) {
  med_ctrl <- median(d279$cfvi_score_z[d279$group_std == "CTRL"], na.rm = TRUE)
  med_dx <- median(d279$cfvi_score_z[d279$group_std == "CML_Dx"], na.rm = TRUE)
  
  if (!is.na(med_ctrl) && !is.na(med_dx) && med_ctrl < med_dx) {
    log_msg("[INFO] Flipping CFVI sign to preserve CTRL > CML_Dx orientation in GSE279135.")
    cfvi_all$cfvi_score_raw <- -cfvi_all$cfvi_score_raw
    cfvi_all$cfvi_score_z <- ave(cfvi_all$cfvi_score_raw, cfvi_all$cohort, FUN = z_vec)
  }
}

write_csv_safe(cohort_summary, "02_bulk_cohort_processing_summary.csv")
write_csv_safe(cfvi_all, "03_Figure1_CFVI_scores_by_sample.csv")
write_csv_safe(module_all, "04_Figure1_module_scores_by_sample.csv")

write_csv_safe(cohort_summary, "Figure1_bulk_cohort_processing_summary.csv", out_dir = TABLE_DIR)
write_csv_safe(cfvi_all, "Figure1_CFVI_scores_by_sample.csv", out_dir = TABLE_DIR)
write_csv_safe(module_all, "Figure1_module_scores_by_sample.csv", out_dir = TABLE_DIR)

############################################################
# Step 3. CFVI contrasts
############################################################

log_msg("[STEP 3] Computing CFVI contrast statistics...")

contrast_def <- data.frame(
  cohort = c("GSE279135", "GSE279135", "GSE33075", "GSE33075"),
  contrast_id = c("Dx_vs_CTRL", "Treatment_vs_Dx", "Dx_vs_CTRL", "Treatment_vs_Dx"),
  contrast_label = c("Dx vs CTRL", "12M TKI vs Dx", "Dx vs CTRL", "1M imatinib vs Dx"),
  group_a = c("CTRL", "CML_Dx", "CTRL", "CML_Dx"),
  group_b = c("CML_Dx", "CML_12M_TKI", "CML_Dx", "CML_1M_IM"),
  stringsAsFactors = FALSE
)

cfvi_stats_rows <- list()

for (i in seq_len(nrow(contrast_def))) {
  cd <- contrast_def[i, ]
  d <- cfvi_all[cfvi_all$cohort == cd$cohort, , drop = FALSE]
  d <- d[d$group_std %in% c(cd$group_a, cd$group_b), , drop = FALSE]
  
  if (length(unique(d$group_std)) < 2) {
    p <- NA_real_
    med_a <- NA_real_
    med_b <- NA_real_
  } else {
    med_a <- median(d$cfvi_score_z[d$group_std == cd$group_a], na.rm = TRUE)
    med_b <- median(d$cfvi_score_z[d$group_std == cd$group_b], na.rm = TRUE)
    p <- safe_wilcox(d$cfvi_score_z, d$group_std)
  }
  
  cfvi_stats_rows[[i]] <- data.frame(
    cohort = cd$cohort,
    contrast_id = cd$contrast_id,
    contrast_label = cd$contrast_label,
    group_a = cd$group_a,
    group_b = cd$group_b,
    n_group_a = sum(d$group_std == cd$group_a, na.rm = TRUE),
    n_group_b = sum(d$group_std == cd$group_b, na.rm = TRUE),
    median_group_a = med_a,
    median_group_b = med_b,
    median_delta_b_minus_a = med_b - med_a,
    wilcoxon_p = p,
    stringsAsFactors = FALSE
  )
}

cfvi_stats <- do.call(rbind, cfvi_stats_rows)
cfvi_stats$fdr_within_CFVI_contrasts <- stats::p.adjust(cfvi_stats$wilcoxon_p, method = "BH")

write_csv_safe(cfvi_stats, "05_Figure1_CFVI_contrast_statistics.csv")
write_csv_safe(cfvi_stats, "Figure1_CFVI_contrast_statistics.csv", out_dir = TABLE_DIR)

############################################################
# Step 4. Module contrasts
############################################################

log_msg("[STEP 4] Computing module remodeling contrast statistics...")

module_stats_rows <- list()
k <- 1

for (i in seq_len(nrow(contrast_def))) {
  cd <- contrast_def[i, ]
  
  for (mod in MODULES_CORE) {
    d <- module_all[
      module_all$cohort == cd$cohort &
        module_all$module == mod &
        module_all$group_std %in% c(cd$group_a, cd$group_b),
      ,
      drop = FALSE
    ]
    
    if (length(unique(d$group_std)) < 2) {
      p <- NA_real_
      med_a <- NA_real_
      med_b <- NA_real_
    } else {
      med_a <- median(d$module_score[d$group_std == cd$group_a], na.rm = TRUE)
      med_b <- median(d$module_score[d$group_std == cd$group_b], na.rm = TRUE)
      p <- safe_wilcox(d$module_score, d$group_std)
    }
    
    module_stats_rows[[k]] <- data.frame(
      cohort = cd$cohort,
      contrast_id = cd$contrast_id,
      contrast_label = cd$contrast_label,
      group_a = cd$group_a,
      group_b = cd$group_b,
      module = mod,
      module_label = MODULE_LABELS[mod],
      n_group_a = sum(d$group_std == cd$group_a, na.rm = TRUE),
      n_group_b = sum(d$group_std == cd$group_b, na.rm = TRUE),
      median_group_a = med_a,
      median_group_b = med_b,
      median_delta_b_minus_a = med_b - med_a,
      wilcoxon_p = p,
      n_genes_defined = ifelse(nrow(d) > 0, d$n_genes_defined[1], NA_real_),
      n_genes_detected = ifelse(nrow(d) > 0, d$n_genes_detected[1], NA_real_),
      detected_pct = ifelse(nrow(d) > 0, d$detected_pct[1], NA_real_),
      stringsAsFactors = FALSE
    )
    
    k <- k + 1
  }
}

module_stats <- do.call(rbind, module_stats_rows)

module_stats$fdr_within_contrast <- ave(
  module_stats$wilcoxon_p,
  paste(module_stats$cohort, module_stats$contrast_id),
  FUN = function(x) stats::p.adjust(x, method = "BH")
)

module_stats$significance_label <- sig_label(module_stats$fdr_within_contrast)

module_stats$contrast_display <- paste0(
  module_stats$cohort,
  "\n",
  module_stats$contrast_label
)

module_stats$module_label <- factor(
  module_stats$module_label,
  levels = rev(MODULE_LABELS[MODULES_CORE])
)

contrast_order <- c(
  "GSE279135\nDx vs CTRL",
  "GSE279135\n12M TKI vs Dx",
  "GSE33075\nDx vs CTRL",
  "GSE33075\n1M imatinib vs Dx"
)

module_stats$contrast_display <- factor(
  module_stats$contrast_display,
  levels = contrast_order
)

write_csv_safe(module_stats, "06_Figure1_module_contrast_statistics.csv")
write_csv_safe(module_stats, "Figure1_module_contrast_statistics.csv", out_dir = TABLE_DIR)

############################################################
# Step 5. Plot CFVI panels
############################################################

log_msg("[STEP 5] Making CFVI treatment-axis panels...")

make_cfvi_plot <- function(cohort, panel_letter, panel_title) {
  d <- cfvi_all[cfvi_all$cohort == cohort, , drop = FALSE]
  
  expected <- GROUP_LEVELS[[cohort]]
  d <- d[d$group_std %in% expected, , drop = FALSE]
  
  d$group_std <- factor(d$group_std, levels = expected)
  
  n_by_group <- table(d$group_std)
  
  x_labs <- setNames(
    paste0(GROUP_LABELS[names(n_by_group)], "\n(n=", as.integer(n_by_group), ")"),
    names(n_by_group)
  )
  
  stats_d <- cfvi_stats[cfvi_stats$cohort == cohort, , drop = FALSE]
  label <- paste0(
    stats_d$contrast_label,
    ": ",
    vapply(stats_d$wilcoxon_p, format_p, character(1)),
    collapse = "\n"
  )
  
  ggplot(d, aes(x = group_std, y = cfvi_score_z, fill = group_std)) +
    geom_boxplot(outlier.shape = NA, linewidth = 0.35, alpha = 0.82) +
    geom_point(
      position = position_jitter(width = 0.13, height = 0),
      size = 1.65,
      alpha = 0.78,
      color = "grey18"
    ) +
    scale_fill_manual(values = GROUP_COLORS, drop = FALSE) +
    scale_x_discrete(labels = x_labs) +
    theme_bw(base_size = 10) +
    labs(
      title = paste0(panel_letter, "  ", panel_title),
      subtitle = "Within-cohort standardized CFVI/CFVI-like score",
      x = NULL,
      y = "CFVI score (z)"
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = label,
      hjust = 1.05,
      vjust = 1.20,
      size = 3.0,
      color = "grey20"
    ) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9),
      axis.text.x = element_text(angle = 20, hjust = 1, size = 8.8),
      axis.text.y = element_text(size = 8.8),
      legend.position = "none",
      panel.grid.minor = element_blank()
    )
}

p_a <- make_cfvi_plot(
  cohort = "GSE279135",
  panel_letter = "a",
  panel_title = "Discovery treatment axis: diagnosis, 12-month TKI, and controls"
)

p_b <- make_cfvi_plot(
  cohort = "GSE33075",
  panel_letter = "b",
  panel_title = "Short-term validation axis: diagnosis, 1-month imatinib, and controls"
)

save_dual_plot(p_a, "Figure1A_CFVI_GSE279135_treatment_axis", width = 6.4, height = 4.8)
save_dual_plot(p_b, "Figure1B_CFVI_GSE33075_treatment_axis", width = 6.4, height = 4.8)

############################################################
# Step 6. Plot module heatmap
############################################################

log_msg("[STEP 6] Making module remodeling heatmap...")

p_c <- ggplot(
  module_stats,
  aes(x = contrast_display, y = module_label, fill = median_delta_b_minus_a)
) +
  geom_tile(color = "white", linewidth = 0.55) +
  geom_text(aes(label = significance_label), size = 4.2, color = "grey15", fontface = "bold") +
  scale_fill_gradient2(
    low = "#3B6FB6",
    mid = "white",
    high = "#D6604D",
    midpoint = 0,
    name = "Median shift\n(group B − A)"
  ) +
  theme_bw(base_size = 10) +
  labs(
    title = "c  Module-level ferroptosis/redox remodeling across treatment-axis contrasts",
    subtitle = "Tiles show median module-score shift; symbols denote FDR within each contrast: †≤0.10, *≤0.05, **≤0.01, ***≤0.001",
    x = NULL,
    y = NULL
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 8.7),
    axis.text.x = element_text(angle = 25, hjust = 1, size = 8.5),
    axis.text.y = element_text(size = 9),
    legend.position = "right",
    legend.title = element_text(size = 8.5),
    legend.text = element_text(size = 8),
    panel.grid = element_blank()
  )

save_dual_plot(p_c, "Figure1C_module_level_remodeling_heatmap", width = 9.5, height = 4.8)

############################################################
# Step 7. Combined Figure 1
############################################################

log_msg("[STEP 7] Building combined Figure 1 layout...")

combined_status <- "not_combined_package_missing"

if (has_patchwork) {
  library(patchwork)
  
  top <- p_a + p_b + plot_layout(widths = c(1, 1))
  
  p_combined <- top / p_c +
    plot_layout(heights = c(1.05, 1.0)) +
    plot_annotation(
      title = "Figure 1. Therapy-associated ferroptosis/redox remodeling in CML",
      subtitle = "Bulk multi-cohort treatment-axis backbone for CFVI and curated ferroptosis/redox modules",
      theme = theme(
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10)
      )
    )
  
  save_dual_plot(p_combined, "Figure1_final_main", width = 13.0, height = 10.0)
  combined_status <- "combined_with_patchwork"
  
} else if (has_cowplot) {
  library(cowplot)
  
  top <- cowplot::plot_grid(p_a, p_b, ncol = 2, align = "h")
  p_combined <- cowplot::plot_grid(top, p_c, ncol = 1, rel_heights = c(1.05, 1.0), align = "v")
  
  save_dual_plot(p_combined, "Figure1_final_main", width = 13.0, height = 10.0)
  combined_status <- "combined_with_cowplot"
  
} else {
  log_msg("[WARN] Neither patchwork nor cowplot available. Individual panels only.")
}

############################################################
# Step 8. Caption and decision
############################################################

log_msg("[STEP 8] Writing Figure 1 caption and decision report...")

caption <- c(
  "Figure 1. Therapy-associated ferroptosis/redox remodeling in chronic myeloid leukemia.",
  "",
  "(a) CFVI/CFVI-like scores in GSE279135 across controls, CML at diagnosis, and CML after 12 months of TKI treatment. Scores are standardized within cohort; pairwise Wilcoxon P values are shown for the main disease and treatment contrasts.",
  "",
  "(b) CFVI/CFVI-like scores in the independent short-term treatment-axis cohort GSE33075 across controls, CML at diagnosis, and CML after 1 month of imatinib. This cohort is used to assess the direction of treatment-associated remodeling rather than absolute cross-cohort score comparability.",
  "",
  "(c) Module-level ferroptosis/redox remodeling across locked treatment-axis contrasts. Tiles show the median shift in module score between the indicated groups, and symbols denote Benjamini-Hochberg FDR within each contrast.",
  "",
  "Together, these analyses define the bulk therapy-associated ferroptosis/redox remodeling backbone of the study."
)

writeLines(
  caption,
  file.path(OUT_DIR, "07_Figure1_caption_draft.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "07_Figure1_caption_draft.txt")))

n_cfvi_fdr_005 <- sum(cfvi_stats$fdr_within_CFVI_contrasts <= 0.05, na.rm = TRUE)
n_module_fdr_005 <- sum(module_stats$fdr_within_contrast <= 0.05, na.rm = TRUE)
n_module_fdr_010 <- sum(module_stats$fdr_within_contrast <= 0.10, na.rm = TRUE)

decision <- data.frame(
  item = c(
    "cohorts_used",
    "combined_figure_status",
    "CFVI_score_sources",
    "CFVI_contrasts_FDR_0.05",
    "module_contrasts_FDR_0.05",
    "module_contrasts_FDR_0.10",
    "main_figure_panels",
    "claim_boundary",
    "next_step"
  ),
  value = c(
    paste(names(SE_FILES), collapse = "; "),
    combined_status,
    collapse_vec(unique(cfvi_all$cfvi_source)),
    n_cfvi_fdr_005,
    n_module_fdr_005,
    n_module_fdr_010,
    "A GSE279135 CFVI axis; B GSE33075 CFVI axis; C module remodeling heatmap",
    "Therapy-associated bulk remodeling; no absolute cross-cohort score equivalence claim.",
    "Inspect Figure1_final_main.png. If acceptable, lock Figure 1 and proceed to supplementary figure/table consolidation."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(decision, "08_Figure1_final_layout_decision.csv")
write_csv_safe(decision, "Figure1_final_layout_decision.csv", out_dir = TABLE_DIR)

report_lines <- c(
  "FIGURE 1 FINAL LAYOUT REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Final Figure 1 decision",
  "   - Main Figure 1 is the bulk treatment-axis backbone.",
  "   - It uses GSE279135 for discovery and GSE33075 for short-term treatment-direction validation.",
  "   - It does not claim absolute cross-cohort score equivalence.",
  "",
  "2) Main panels",
  "   - A: GSE279135 CFVI/CFVI-like treatment axis.",
  "   - B: GSE33075 CFVI/CFVI-like treatment axis.",
  "   - C: module-level ferroptosis/redox remodeling heatmap.",
  "",
  "3) Claim boundary",
  "   - Allowed: therapy-associated ferroptosis/redox remodeling.",
  "   - Allowed: treatment-shift direction across cohorts.",
  "   - Forbidden: causal mechanism.",
  "   - Forbidden: absolute cross-cohort score equivalence.",
  "",
  "4) Send back only",
  "   - Console output",
  "   - Figure1_final_main.png preview",
  "   - 08_Figure1_final_layout_decision.csv only if something looks wrong",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "09_next_step_Figure1_final_layout_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "09_next_step_Figure1_final_layout_decision.txt")))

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
log_msg("FIGURE 1 FINAL LAYOUT COMPLETE")
log_msg("Combined status: ", combined_status)
log_msg("CFVI FDR<=0.05 contrasts: ", n_cfvi_fdr_005)
log_msg("Module FDR<=0.05 contrasts: ", n_module_fdr_005)
log_msg("Module FDR<=0.10 contrasts: ", n_module_fdr_010)
log_msg("Outputs written to: ", OUT_DIR)
log_msg("Figures written to: ", FIG_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) PNG preview: ", file.path(FIG_DIR, "Figure1_final_main.png"), "\n", sep = "")
cat("3) If something looks wrong, also send: ", file.path(OUT_DIR, "08_Figure1_final_layout_decision.csv"), "\n\n", sep = "")