############################################################
# 27_gene_module_provenance_upgrade_audit.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Build/audit upgraded gene-module provenance table for the
#   curated ferroptosis/redox modules and CFVI_v1 model.
#
# Why this matters:
#   A computational-only ferroptosis/redox manuscript is vulnerable
#   if curated gene modules lack transparent source/provenance.
#
# Outputs:
#   manuscript_review/upgrade_audit/gene_module_provenance_upgrade/
#     01_current_gene_module_table.csv
#     02_candidate_provenance_source_files.csv
#     03_recovered_provenance_rows.csv
#     04_TableS3_gene_module_provenance_DRAFT.csv
#     05_missing_provenance_rows.csv
#     06_gene_module_provenance_audit_summary.csv
#     07_next_step_gene_module_provenance_decision.txt
#
# Guardrails:
#   - Do NOT invent provenance.
#   - If source/database/literature evidence is absent, flag it.
#   - This script prepares the table and tells us what is missing.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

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

CFVI_MODEL_FILE <- file.path(
  ROOT,
  "data_processed",
  "bulk",
  "CFVI_v1_model_GSE279135.rds"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "gene_module_provenance_upgrade"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "gene_module_provenance_upgrade"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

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

MODULE_ROLE_HINT <- c(
  FRG_Driver_core = "Ferroptosis driver-associated genes",
  FRG_Suppressor_core = "Ferroptosis suppressor-associated genes",
  Iron_Metabolism_core = "Iron handling/import/export/storage genes",
  Antioxidant_GPX4_axis = "Antioxidant and lipid-peroxide detoxification machinery",
  Lipid_Peroxidation_core = "Lipid peroxidation and PUFA/peroxide biology",
  GSH_NADPH_axis = "GSH/NADPH redox-buffering supply axis"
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

safe_read_rds <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop_clear(paste0("Missing input:\n", path))
    return(NULL)
  }
  
  readRDS(path)
}

safe_read_csv <- function(path, required = FALSE, nrows = -1) {
  if (!file.exists(path)) {
    if (required) stop_clear(paste0("Missing input:\n", path))
    return(NULL)
  }
  
  tryCatch(
    utils::read.csv(
      path,
      stringsAsFactors = FALSE,
      check.names = FALSE,
      nrows = nrows
    ),
    error = function(e) NULL
  )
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

find_col <- function(df, patterns, required = FALSE, label = "column") {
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

clean_gene <- function(x) {
  toupper(trimws(as.character(x)))
}

clean_module_key <- function(x) {
  y <- as.character(x)
  y <- trimws(y)
  
  y2 <- tolower(y)
  y2 <- gsub("[^a-z0-9]+", "_", y2)
  y2 <- gsub("^_|_$", "", y2)
  
  out <- rep(NA_character_, length(y2))
  
  out[y2 %in% c("frg_driver", "frg_driver_core", "driver", "ferroptosis_driver")] <- "FRG_Driver_core"
  out[y2 %in% c("frg_suppressor", "frg_suppressor_core", "suppressor", "ferroptosis_suppressor")] <- "FRG_Suppressor_core"
  out[y2 %in% c("iron_metabolism", "iron_metabolism_core", "iron")] <- "Iron_Metabolism_core"
  out[y2 %in% c("antioxidant_gpx4", "antioxidant_gpx4_axis", "gpx4", "gpx4_axis", "antioxidant")] <- "Antioxidant_GPX4_axis"
  out[y2 %in% c("lipid_peroxidation", "lipid_peroxidation_core", "lipid_peroxide")] <- "Lipid_Peroxidation_core"
  out[y2 %in% c("gsh_nadph", "gsh_nadph_axis", "glutathione_nadph")] <- "GSH_NADPH_axis"
  
  # Fallback regex.
  out[is.na(out) & grepl("driver", y2)] <- "FRG_Driver_core"
  out[is.na(out) & grepl("suppress", y2)] <- "FRG_Suppressor_core"
  out[is.na(out) & grepl("iron", y2)] <- "Iron_Metabolism_core"
  out[is.na(out) & grepl("gpx4|antioxid", y2)] <- "Antioxidant_GPX4_axis"
  out[is.na(out) & grepl("lipid.*peroxid|peroxid.*lipid", y2)] <- "Lipid_Peroxidation_core"
  out[is.na(out) & grepl("gsh|nadph|glutathione", y2)] <- "GSH_NADPH_axis"
  
  out
}

coerce_named_vector <- function(x, genes = NULL, value_patterns = c("loading", "value", "mean", "sd")) {
  if (is.null(x)) return(NULL)
  
  if (is.vector(x) && !is.list(x)) {
    v <- as.numeric(x)
    
    if (!is.null(names(x))) {
      names(v) <- clean_gene(names(x))
    } else if (!is.null(genes) && length(genes) == length(v)) {
      names(v) <- clean_gene(genes)
    }
    
    return(v)
  }
  
  if (is.matrix(x)) {
    if (ncol(x) == 1) {
      v <- as.numeric(x[, 1])
      names(v) <- clean_gene(rownames(x))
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
      names(v) <- clean_gene(x[[gene_col]])
      return(v)
    }
  }
  
  NULL
}

aggregate_text <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- x[!is.na(x) & x != ""]
  x <- unique(x)
  
  if (length(x) == 0) return("")
  paste(x, collapse = "; ")
}

read_gene_sets <- function() {
  if (file.exists(GENESET_RDS)) {
    gs <- readRDS(GENESET_RDS)
    
    if (is.list(gs) && !is.data.frame(gs)) {
      out <- lapply(gs, function(x) unique(clean_gene(unlist(x))))
      out <- out[names(out) %in% MODULES_CORE]
      
      if (length(out) > 0) {
        return(list(
          gene_sets = out,
          input_source = GENESET_RDS,
          input_format = "RDS_list"
        ))
      }
    }
    
    if (is.data.frame(gs)) {
      module_col <- find_col(gs, c("module", "geneset", "gene_set", "set_name"), TRUE, "module column in gene set RDS")
      gene_col <- find_col(gs, c("^gene$", "symbol", "gene_symbol", "hgnc"), TRUE, "gene column in gene set RDS")
      
      mod_key <- clean_module_key(gs[[module_col]])
      tmp <- data.frame(
        module_id = mod_key,
        gene = clean_gene(gs[[gene_col]]),
        stringsAsFactors = FALSE
      )
      tmp <- tmp[!is.na(tmp$module_id) & tmp$gene != "", , drop = FALSE]
      
      split_genes <- split(tmp$gene, tmp$module_id)
      split_genes <- lapply(split_genes, unique)
      split_genes <- split_genes[names(split_genes) %in% MODULES_CORE]
      
      if (length(split_genes) > 0) {
        return(list(
          gene_sets = split_genes,
          input_source = GENESET_RDS,
          input_format = "RDS_data.frame"
        ))
      }
    }
  }
  
  if (file.exists(GENESET_GMT)) {
    lines <- readLines(GENESET_GMT, warn = FALSE)
    parsed <- strsplit(lines, "\t")
    
    out <- list()
    
    for (x in parsed) {
      if (length(x) >= 3) {
        nm <- x[1]
        mod <- clean_module_key(nm)
        
        if (!is.na(mod) && mod %in% MODULES_CORE) {
          out[[mod]] <- unique(clean_gene(x[-c(1, 2)]))
        }
      }
    }
    
    out <- out[names(out) %in% MODULES_CORE]
    
    if (length(out) > 0) {
      return(list(
        gene_sets = out,
        input_source = GENESET_GMT,
        input_format = "GMT"
      ))
    }
  }
  
  stop_clear("Could not load ferroptosis/redox gene sets from RDS or GMT.")
}

read_candidate_file_preview <- function(path, nrows = 5000) {
  ext <- tolower(tools::file_ext(path))
  
  if (ext == "csv") {
    return(safe_read_csv(path, required = FALSE, nrows = nrows))
  }
  
  if (ext %in% c("tsv", "txt")) {
    return(
      tryCatch(
        utils::read.delim(
          path,
          stringsAsFactors = FALSE,
          check.names = FALSE,
          nrows = nrows
        ),
        error = function(e) NULL
      )
    )
  }
  
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) return(NULL)
    
    return(
      tryCatch(
        as.data.frame(readxl::read_excel(path, sheet = 1, n_max = nrows)),
        error = function(e) NULL
      )
    )
  }
  
  NULL
}

############################################################
# Logging
############################################################

LOG_FILE <- file.path(OUT_DIR, "99_gene_module_provenance_console_log.txt")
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
log_msg("GENE-MODULE PROVENANCE UPGRADE AUDIT")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg(make_line("-"))

############################################################
# Step 1. Load gene sets and CFVI model
############################################################

log_msg("[STEP 1] Loading current gene modules and CFVI model...")

gs_loaded <- read_gene_sets()
gene_sets <- gs_loaded$gene_sets

cfvi_model <- safe_read_rds(CFVI_MODEL_FILE)

cfvi_genes <- clean_gene(unlist(cfvi_model$genes))
cfvi_genes <- cfvi_genes[!is.na(cfvi_genes) & cfvi_genes != ""]

cfvi_loadings <- coerce_named_vector(
  cfvi_model$loadings_pc1,
  genes = cfvi_genes,
  value_patterns = c("loading", "pc1", "PC1", "value")
)

cfvi_means <- coerce_named_vector(
  cfvi_model$gene_means,
  genes = cfvi_genes,
  value_patterns = c("mean")
)

cfvi_sds <- coerce_named_vector(
  cfvi_model$gene_sds,
  genes = cfvi_genes,
  value_patterns = c("sd", "sds")
)

if (is.null(cfvi_loadings)) {
  cfvi_loadings <- rep(NA_real_, length(cfvi_genes))
  names(cfvi_loadings) <- cfvi_genes
}

current_rows <- list()
k <- 1

for (mod in MODULES_CORE) {
  genes <- gene_sets[[mod]]
  
  if (is.null(genes)) next
  
  genes <- unique(clean_gene(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  
  for (g in genes) {
    current_rows[[k]] <- data.frame(
      gene = g,
      module_id = mod,
      module_label = unname(MODULE_LABELS[mod]),
      module_role_hint = unname(MODULE_ROLE_HINT[mod]),
      gene_set_input_source = rel_path_safe(gs_loaded$input_source),
      gene_set_input_format = gs_loaded$input_format,
      kept_in_CFVI_75 = g %in% cfvi_genes,
      cfvi_pc1_loading = ifelse(g %in% names(cfvi_loadings), cfvi_loadings[g], NA_real_),
      cfvi_gene_mean_training = if (!is.null(cfvi_means) && g %in% names(cfvi_means)) cfvi_means[g] else NA_real_,
      cfvi_gene_sd_training = if (!is.null(cfvi_sds) && g %in% names(cfvi_sds)) cfvi_sds[g] else NA_real_,
      stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}

current_table <- do.call(rbind, current_rows)

current_table$cfvi_abs_loading <- abs(current_table$cfvi_pc1_loading)
current_table$cfvi_abs_loading_rank <- NA_integer_

cfvi_present <- current_table$kept_in_CFVI_75 & !is.na(current_table$cfvi_abs_loading)
if (any(cfvi_present)) {
  current_table$cfvi_abs_loading_rank[cfvi_present] <- rank(
    -current_table$cfvi_abs_loading[cfvi_present],
    ties.method = "min"
  )
}

write_csv_safe(current_table, "01_current_gene_module_table.csv")
write_csv_safe(current_table, "current_gene_module_table.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Current gene-module rows: ", nrow(current_table))
log_msg("[INFO] Unique genes across modules: ", length(unique(current_table$gene)))
log_msg("[INFO] CFVI genes represented in modules: ", sum(unique(current_table$gene) %in% cfvi_genes))

############################################################
# Step 2. Search for candidate provenance source files
############################################################

log_msg("[STEP 2] Searching existing project files for provenance-like tables...")

all_files <- list.files(
  ROOT,
  recursive = TRUE,
  full.names = TRUE,
  pattern = "\\.(csv|tsv|txt|xlsx|xls)$",
  ignore.case = TRUE
)

file_base <- basename(all_files)
rel_files <- vapply(all_files, rel_path_safe, character(1))

candidate_flag <- grepl(
  paste(
    c(
      "TableS7", "Table_S7", "S7", "gene.*composition",
      "composition.*gene", "gene.*module", "module.*gene",
      "ferroptosis.*gene", "redox.*gene", "CFVI.*loading",
      "loading.*matrix", "gene.*set", "geneset",
      "provenance", "source", "curated"
    ),
    collapse = "|"
  ),
  rel_files,
  ignore.case = TRUE
)

candidate_files <- all_files[candidate_flag]

# Avoid this script's own output loop.
candidate_files <- candidate_files[
  !grepl("gene_module_provenance_upgrade", candidate_files, ignore.case = TRUE)
]

candidate_inventory <- data.frame(
  path = candidate_files,
  relative_path = vapply(candidate_files, rel_path_safe, character(1)),
  file_name = basename(candidate_files),
  extension = tools::file_ext(candidate_files),
  size_mb = round(file.info(candidate_files)$size / 1024^2, 3),
  readable_preview = FALSE,
  n_preview_rows = NA_integer_,
  n_preview_cols = NA_integer_,
  has_gene_col = FALSE,
  has_module_col = FALSE,
  has_source_like_col = FALSE,
  has_role_like_col = FALSE,
  detected_gene_col = NA_character_,
  detected_module_col = NA_character_,
  detected_source_col = NA_character_,
  detected_role_col = NA_character_,
  detected_notes_col = NA_character_,
  stringsAsFactors = FALSE
)

recovered_rows <- list()
r <- 1

for (i in seq_len(nrow(candidate_inventory))) {
  path <- candidate_inventory$path[i]
  
  # Skip huge spreadsheets/tables from accidental broad matches.
  if (!is.na(candidate_inventory$size_mb[i]) && candidate_inventory$size_mb[i] > 100) {
    next
  }
  
  df <- read_candidate_file_preview(path, nrows = 5000)
  
  if (is.null(df) || nrow(df) == 0 || ncol(df) == 0) next
  
  candidate_inventory$readable_preview[i] <- TRUE
  candidate_inventory$n_preview_rows[i] <- nrow(df)
  candidate_inventory$n_preview_cols[i] <- ncol(df)
  
  gene_col <- find_col(
    df,
    c("^gene$", "gene_symbol", "symbol", "hgnc", "genes"),
    FALSE,
    "gene column"
  )
  
  module_col <- find_col(
    df,
    c("module", "gene_set", "geneset", "set_name", "axis", "category"),
    FALSE,
    "module column"
  )
  
  source_col <- find_col(
    df,
    c("source", "database", "reference", "pmid", "citation", "literature", "origin", "evidence"),
    FALSE,
    "source/provenance column"
  )
  
  role_col <- find_col(
    df,
    c("role", "function", "classification", "class", "category", "ferroptosis_role", "redox_role"),
    FALSE,
    "role column"
  )
  
  notes_col <- find_col(
    df,
    c("note", "notes", "rationale", "comment", "comments", "description"),
    FALSE,
    "notes column"
  )
  
  candidate_inventory$has_gene_col[i] <- !is.na(gene_col)
  candidate_inventory$has_module_col[i] <- !is.na(module_col)
  candidate_inventory$has_source_like_col[i] <- !is.na(source_col)
  candidate_inventory$has_role_like_col[i] <- !is.na(role_col)
  
  candidate_inventory$detected_gene_col[i] <- gene_col
  candidate_inventory$detected_module_col[i] <- module_col
  candidate_inventory$detected_source_col[i] <- source_col
  candidate_inventory$detected_role_col[i] <- role_col
  candidate_inventory$detected_notes_col[i] <- notes_col
  
  if (!is.na(gene_col)) {
    tmp <- data.frame(
      gene = clean_gene(df[[gene_col]]),
      source_database_or_literature = if (!is.na(source_col)) as.character(df[[source_col]]) else "",
      ferroptosis_redox_role = if (!is.na(role_col)) as.character(df[[role_col]]) else "",
      provenance_notes = if (!is.na(notes_col)) as.character(df[[notes_col]]) else "",
      recovered_from_file = rel_path_safe(path),
      recovered_gene_col = gene_col,
      recovered_module_col = ifelse(is.na(module_col), "", module_col),
      recovered_source_col = ifelse(is.na(source_col), "", source_col),
      stringsAsFactors = FALSE
    )
    
    if (!is.na(module_col)) {
      tmp$module_id <- clean_module_key(df[[module_col]])
    } else {
      tmp$module_id <- NA_character_
    }
    
    tmp <- tmp[!is.na(tmp$gene) & tmp$gene != "", , drop = FALSE]
    
    # Only keep rows relevant to our current genes.
    tmp <- tmp[tmp$gene %in% current_table$gene, , drop = FALSE]
    
    if (nrow(tmp) > 0) {
      recovered_rows[[r]] <- tmp
      r <- r + 1
    }
  }
}

write_csv_safe(candidate_inventory, "02_candidate_provenance_source_files.csv")
write_csv_safe(candidate_inventory, "candidate_provenance_source_files.csv", out_dir = TABLE_DIR)

if (length(recovered_rows) > 0) {
  recovered <- do.call(rbind, recovered_rows)
} else {
  recovered <- data.frame(
    gene = character(0),
    source_database_or_literature = character(0),
    ferroptosis_redox_role = character(0),
    provenance_notes = character(0),
    recovered_from_file = character(0),
    recovered_gene_col = character(0),
    recovered_module_col = character(0),
    recovered_source_col = character(0),
    module_id = character(0),
    stringsAsFactors = FALSE
  )
}

# Keep only rows that have actual provenance-like content.
recovered$source_database_or_literature <- trimws(as.character(recovered$source_database_or_literature))
recovered$ferroptosis_redox_role <- trimws(as.character(recovered$ferroptosis_redox_role))
recovered$provenance_notes <- trimws(as.character(recovered$provenance_notes))

write_csv_safe(recovered, "03_recovered_provenance_rows.csv")
write_csv_safe(recovered, "recovered_provenance_rows.csv", out_dir = TABLE_DIR)

log_msg("[INFO] Candidate provenance files: ", nrow(candidate_inventory))
log_msg("[INFO] Readable candidate previews: ", sum(candidate_inventory$readable_preview, na.rm = TRUE))
log_msg("[INFO] Recovered provenance-like rows: ", nrow(recovered))

############################################################
# Step 3. Collapse recovered provenance and merge
############################################################

log_msg("[STEP 3] Building upgraded provenance draft table...")

# Prefer exact gene + module recovery when module exists.
rec_exact <- recovered[
  !is.na(recovered$module_id) &
    recovered$module_id %in% MODULES_CORE &
    recovered$source_database_or_literature != "",
  ,
  drop = FALSE
]

rec_gene_only <- recovered[
  recovered$source_database_or_literature != "",
  ,
  drop = FALSE
]

collapse_recovered <- function(df, exact_module = TRUE) {
  if (nrow(df) == 0) {
    if (exact_module) {
      return(data.frame(
        gene = character(0),
        module_id = character(0),
        recovered_source_database_or_literature = character(0),
        recovered_ferroptosis_redox_role = character(0),
        recovered_notes = character(0),
        recovered_from_files = character(0),
        stringsAsFactors = FALSE
      ))
    }
    
    return(data.frame(
      gene = character(0),
      recovered_source_database_or_literature = character(0),
      recovered_ferroptosis_redox_role = character(0),
      recovered_notes = character(0),
      recovered_from_files = character(0),
      stringsAsFactors = FALSE
    ))
  }
  
  if (exact_module) {
    split_key <- paste(df$gene, df$module_id, sep = "___")
  } else {
    split_key <- df$gene
  }
  
  parts <- split(df, split_key)
  
  out <- lapply(parts, function(d) {
    base <- data.frame(
      gene = d$gene[1],
      recovered_source_database_or_literature = aggregate_text(d$source_database_or_literature),
      recovered_ferroptosis_redox_role = aggregate_text(d$ferroptosis_redox_role),
      recovered_notes = aggregate_text(d$provenance_notes),
      recovered_from_files = aggregate_text(d$recovered_from_file),
      stringsAsFactors = FALSE
    )
    
    if (exact_module) {
      base$module_id <- d$module_id[1]
      base <- base[, c(
        "gene", "module_id",
        "recovered_source_database_or_literature",
        "recovered_ferroptosis_redox_role",
        "recovered_notes",
        "recovered_from_files"
      )]
    }
    
    base
  })
  
  do.call(rbind, out)
}

rec_exact_collapsed <- collapse_recovered(rec_exact, exact_module = TRUE)
rec_gene_collapsed <- collapse_recovered(rec_gene_only, exact_module = FALSE)

draft <- current_table

draft <- merge(
  draft,
  rec_exact_collapsed,
  by = c("gene", "module_id"),
  all.x = TRUE,
  sort = FALSE
)

draft <- merge(
  draft,
  rec_gene_collapsed,
  by = "gene",
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("_exact", "_gene")
)

draft$source_database_or_literature <- draft$recovered_source_database_or_literature_exact
fallback <- is.na(draft$source_database_or_literature) | draft$source_database_or_literature == ""
draft$source_database_or_literature[fallback] <- draft$recovered_source_database_or_literature_gene[fallback]

draft$ferroptosis_redox_role <- draft$recovered_ferroptosis_redox_role_exact
fallback <- is.na(draft$ferroptosis_redox_role) | draft$ferroptosis_redox_role == ""
draft$ferroptosis_redox_role[fallback] <- draft$recovered_ferroptosis_redox_role_gene[fallback]

fallback <- is.na(draft$ferroptosis_redox_role) | draft$ferroptosis_redox_role == ""
draft$ferroptosis_redox_role[fallback] <- draft$module_role_hint[fallback]

draft$notes <- draft$recovered_notes_exact
fallback <- is.na(draft$notes) | draft$notes == ""
draft$notes[fallback] <- draft$recovered_notes_gene[fallback]

draft$recovered_from_files <- draft$recovered_from_files_exact
fallback <- is.na(draft$recovered_from_files) | draft$recovered_from_files == ""
draft$recovered_from_files[fallback] <- draft$recovered_from_files_gene[fallback]

draft$source_database_or_literature <- trimws(as.character(draft$source_database_or_literature))
draft$source_database_or_literature[is.na(draft$source_database_or_literature)] <- ""

draft$provenance_status <- ifelse(
  draft$source_database_or_literature != "",
  "SOURCE_PROVENANCE_PRESENT",
  "MISSING_SOURCE_PROVENANCE"
)

draft$source_database_or_literature[draft$source_database_or_literature == ""] <- "NEEDS_SOURCE_PROVENANCE_LOCK"

draft$submission_blocker <- draft$provenance_status == "MISSING_SOURCE_PROVENANCE"

# Clean final columns.
draft_final <- draft[, c(
  "gene",
  "module_id",
  "module_label",
  "source_database_or_literature",
  "ferroptosis_redox_role",
  "kept_in_CFVI_75",
  "cfvi_pc1_loading",
  "cfvi_abs_loading_rank",
  "cfvi_gene_mean_training",
  "cfvi_gene_sd_training",
  "gene_set_input_source",
  "gene_set_input_format",
  "provenance_status",
  "submission_blocker",
  "recovered_from_files",
  "notes"
)]

draft_final <- draft_final[order(draft_final$module_id, draft_final$gene), , drop = FALSE]

write_csv_safe(draft_final, "04_TableS3_gene_module_provenance_DRAFT.csv")
write_csv_safe(draft_final, "TableS3_gene_module_provenance_DRAFT.csv", out_dir = TABLE_DIR)

missing <- draft_final[draft_final$submission_blocker, , drop = FALSE]

write_csv_safe(missing, "05_missing_provenance_rows.csv")
write_csv_safe(missing, "missing_gene_module_provenance_rows.csv", out_dir = TABLE_DIR)

############################################################
# Step 4. Summary
############################################################

log_msg("[STEP 4] Writing audit summary...")

n_rows <- nrow(draft_final)
n_unique_genes <- length(unique(draft_final$gene))
n_missing <- sum(draft_final$submission_blocker, na.rm = TRUE)
n_present <- sum(!draft_final$submission_blocker, na.rm = TRUE)
pct_present <- ifelse(n_rows > 0, round(100 * n_present / n_rows, 2), NA_real_)

module_summary <- aggregate(
  submission_blocker ~ module_id + module_label,
  data = draft_final,
  FUN = function(x) sum(x, na.rm = TRUE)
)

names(module_summary)[names(module_summary) == "submission_blocker"] <- "n_missing_source_provenance"
module_summary$n_rows <- as.integer(table(draft_final$module_id)[module_summary$module_id])
module_summary$n_present_source_provenance <- module_summary$n_rows - module_summary$n_missing_source_provenance
module_summary$pct_present_source_provenance <- round(
  100 * module_summary$n_present_source_provenance / module_summary$n_rows,
  2
)

write_csv_safe(module_summary, "06a_module_level_provenance_summary.csv")
write_csv_safe(module_summary, "module_level_provenance_summary.csv", out_dir = TABLE_DIR)

overall_recommendation <- ifelse(
  n_missing == 0,
  "PROVENANCE_TABLE_READY_FOR_MANUSCRIPT",
  "NO_GO_SUBMISSION_UNTIL_SOURCE_PROVENANCE_FILLED"
)

summary_df <- data.frame(
  item = c(
    "gene_set_input_source",
    "gene_set_input_format",
    "current_gene_module_rows",
    "unique_genes",
    "CFVI_genes_in_model",
    "CFVI_genes_represented_in_modules",
    "candidate_provenance_files_detected",
    "candidate_provenance_files_readable",
    "recovered_provenance_like_rows",
    "rows_with_source_provenance",
    "rows_missing_source_provenance",
    "pct_rows_with_source_provenance",
    "submission_blocker",
    "recommendation",
    "next_step"
  ),
  value = c(
    rel_path_safe(gs_loaded$input_source),
    gs_loaded$input_format,
    n_rows,
    n_unique_genes,
    length(unique(cfvi_genes)),
    sum(unique(draft_final$gene) %in% cfvi_genes),
    nrow(candidate_inventory),
    sum(candidate_inventory$readable_preview, na.rm = TRUE),
    nrow(recovered),
    n_present,
    n_missing,
    pct_present,
    n_missing > 0,
    overall_recommendation,
    ifelse(
      n_missing > 0,
      "Fill source_database_or_literature for missing rows using curated databases/literature, then rerun/lock the table.",
      "Use 04_TableS3_gene_module_provenance_DRAFT.csv as manuscript Supplementary Table S3 after final naming."
    )
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "06_gene_module_provenance_audit_summary.csv")
write_csv_safe(summary_df, "gene_module_provenance_audit_summary.csv", out_dir = TABLE_DIR)

############################################################
# Step 5. Decision report
############################################################

log_msg("[STEP 5] Writing next-step decision report...")

decision_lines <- c(
  "GENE-MODULE PROVENANCE UPGRADE DECISION",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Current gene-module rows: ", n_rows),
  paste0("Unique genes: ", n_unique_genes),
  paste0("Rows with source provenance: ", n_present),
  paste0("Rows missing source provenance: ", n_missing),
  paste0("Recommendation: ", overall_recommendation),
  "",
  "Interpretation:",
  "This table is not cosmetic. It is a reviewer-risk control point.",
  "The manuscript cannot honestly claim curated ferroptosis/redox modules unless each gene-module entry has traceable source support.",
  "",
  "Allowed automatic fields:",
  "- gene",
  "- module_id",
  "- module_label",
  "- module role hint",
  "- kept_in_CFVI_75",
  "- CFVI loading/rank/training mean/sd",
  "",
  "Fields that must not be invented:",
  "- source_database_or_literature",
  "- exact literature/database provenance",
  "- gene-specific ferroptosis role if not already available",
  "",
  "Next step:",
  ifelse(
    n_missing > 0,
    paste0(
      "Open 05_missing_provenance_rows.csv and fill source_database_or_literature. ",
      "A reasonable source format is: FerrDb; GeneCards; MSigDB; PMID:xxxx; PMID:yyyy. ",
      "But only use sources that are actually checked."
    ),
    "Provenance is complete. Proceed to CMap/LINCS pilot or manuscript rewrite planning."
  ),
  "",
  "Files to send back now:",
  "1) console output",
  "2) 06_gene_module_provenance_audit_summary.csv",
  "3) 07_next_step_gene_module_provenance_decision.txt",
  make_line("=")
)

writeLines(
  decision_lines,
  file.path(OUT_DIR, "07_next_step_gene_module_provenance_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "07_next_step_gene_module_provenance_decision.txt")))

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
log_msg("GENE-MODULE PROVENANCE UPGRADE AUDIT COMPLETE")
log_msg("Current gene-module rows: ", n_rows)
log_msg("Unique genes: ", n_unique_genes)
log_msg("Rows with source provenance: ", n_present)
log_msg("Rows missing source provenance: ", n_missing)
log_msg("Recommendation: ", overall_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) ", file.path(OUT_DIR, "06_gene_module_provenance_audit_summary.csv"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "07_next_step_gene_module_provenance_decision.txt"), "\n", sep = "")
cat("\n")