############################################################
# 29_CMap_CLUE_query_upload_package.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Create clean CLUE/CMap upload files from the CMap/LINCS
#   signature input package.
#
# Creates:
#   data_raw/CMap_LINCS/CLUE_query_upload_files/
#     CML_CMap_batch_uptag_top150_HUGO.gmt
#     CML_CMap_batch_dntag_top150_HUGO.gmt
#     CML_CMap_batch_uptag_top100_HUGO.gmt
#     CML_CMap_batch_dntag_top100_HUGO.gmt
#     CML_CMap_batch_uptag_top50_HUGO.gmt
#     CML_CMap_batch_dntag_top50_HUGO.gmt
#     individual_query_lists/*.txt
#
# Also creates:
#   data_raw/CMap_LINCS/CLUE_results_manual/
#     Place downloaded CLUE result files here after manual query.
#
# Guardrails:
#   - Use top150 first.
#   - top100/top50 are fallbacks if CLUE reports many invalid or unused genes.
#   - This script does not infer perturbational support.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

INPUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_LINCS_signature_input_package"
)

QUERY_TABLE_FILE <- file.path(
  INPUT_DIR,
  "04_CMap_query_genesets_top_bottom.csv"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "CMap_CLUE_query_upload_package"
)

UPLOAD_DIR <- file.path(
  ROOT,
  "data_raw",
  "CMap_LINCS",
  "CLUE_query_upload_files"
)

INDIVIDUAL_DIR <- file.path(
  UPLOAD_DIR,
  "individual_query_lists"
)

RESULTS_DIR <- file.path(
  ROOT,
  "data_raw",
  "CMap_LINCS",
  "CLUE_results_manual"
)

TABLE_DIR <- file.path(
  ROOT,
  "tables",
  "CMap_CLUE_query_upload_package"
)

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(UPLOAD_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(INDIVIDUAL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_DIR, recursive = TRUE, showWarnings = FALSE)

TOP_N_SET <- c(150, 100, 50)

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

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- gsub("[[:space:]]+", "", x)
  x <- x[!is.na(x) & x != ""]
  unique(x)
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

gmt_safe_id <- function(x) {
  y <- as.character(x)
  y <- gsub("[^A-Za-z0-9_\\-\\.]+", "_", y)
  y <- gsub("_+", "_", y)
  y <- gsub("^_|_$", "", y)
  y
}

write_gmt <- function(rows, path) {
  con <- file(path, open = "wt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  
  for (i in seq_len(nrow(rows))) {
    genes <- strsplit(rows$genes[i], ";", fixed = TRUE)[[1]]
    genes <- clean_gene(genes)
    
    line <- paste(
      c(rows$query_id[i], rows$description[i], genes),
      collapse = "\t"
    )
    
    writeLines(line, con, useBytes = TRUE)
  }
  
  invisible(path)
}

write_gene_txt <- function(genes, path) {
  genes <- clean_gene(genes)
  writeLines(genes, path, useBytes = TRUE)
  invisible(path)
}

############################################################
# Logging
############################################################

LOG_FILE <- file.path(OUT_DIR, "99_CMap_CLUE_upload_package_console_log.txt")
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
log_msg("CMap/CLUE QUERY UPLOAD PACKAGE")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("INPUT_DIR: ", INPUT_DIR)
log_msg("UPLOAD_DIR: ", UPLOAD_DIR)
log_msg("RESULTS_DIR: ", RESULTS_DIR)
log_msg(make_line("-"))

############################################################
# Step 1. Read query table
############################################################

log_msg("[STEP 1] Reading CMap query table...")

query_table <- safe_read_csv(QUERY_TABLE_FILE, required = TRUE)

required_cols <- c("signature_id", "direction", "rank", "gene")

missing_cols <- setdiff(required_cols, colnames(query_table))
if (length(missing_cols) > 0) {
  stop_clear(paste0(
    "Query table is missing required columns: ",
    paste(missing_cols, collapse = ", ")
  ))
}

query_table$signature_id <- as.character(query_table$signature_id)
query_table$direction <- as.character(query_table$direction)
query_table$gene <- clean_gene(query_table$gene)[match(
  toupper(trimws(as.character(query_table$gene))),
  clean_gene(query_table$gene)
)]

# Safer reclean without match issues.
query_table$gene <- toupper(trimws(as.character(query_table$gene)))
query_table$gene <- gsub("[[:space:]]+", "", query_table$gene)

query_table <- query_table[
  !is.na(query_table$signature_id) &
    query_table$signature_id != "" &
    !is.na(query_table$direction) &
    query_table$direction != "" &
    !is.na(query_table$gene) &
    query_table$gene != "",
  ,
  drop = FALSE
]

query_table$rank <- as.numeric(query_table$rank)

query_table <- query_table[order(
  query_table$signature_id,
  query_table$direction,
  query_table$rank
), , drop = FALSE]

log_msg("[INFO] Query table rows: ", nrow(query_table))
log_msg("[INFO] Signatures detected: ", collapse_vec(unique(query_table$signature_id)))

############################################################
# Step 2. Build upload manifests
############################################################

log_msg("[STEP 2] Building GMT upload files...")

manifest_rows <- list()
m <- 1

for (top_n in TOP_N_SET) {
  gmt_rows_up <- list()
  gmt_rows_down <- list()
  
  r_up <- 1
  r_down <- 1
  
  for (sig in unique(query_table$signature_id)) {
    d_sig <- query_table[query_table$signature_id == sig, , drop = FALSE]
    
    d_up <- d_sig[d_sig$direction == "UP_in_group_B", , drop = FALSE]
    d_down <- d_sig[d_sig$direction == "DOWN_in_group_B", , drop = FALSE]
    
    d_up <- d_up[order(d_up$rank), , drop = FALSE]
    d_down <- d_down[order(d_down$rank), , drop = FALSE]
    
    genes_up <- head(clean_gene(d_up$gene), top_n)
    genes_down <- head(clean_gene(d_down$gene), top_n)
    
    query_id <- gmt_safe_id(sig)
    desc_up <- paste0(sig, "_UP_top", top_n, "_groupB_minus_groupA")
    desc_down <- paste0(sig, "_DOWN_top", top_n, "_groupB_minus_groupA")
    
    if (length(genes_up) > 0) {
      gmt_rows_up[[r_up]] <- data.frame(
        query_id = query_id,
        description = desc_up,
        genes = paste(genes_up, collapse = ";"),
        stringsAsFactors = FALSE
      )
      r_up <- r_up + 1
    }
    
    if (length(genes_down) > 0) {
      gmt_rows_down[[r_down]] <- data.frame(
        query_id = query_id,
        description = desc_down,
        genes = paste(genes_down, collapse = ";"),
        stringsAsFactors = FALSE
      )
      r_down <- r_down + 1
    }
    
    # Individual txt files for manual single-query fallback.
    up_txt <- file.path(
      INDIVIDUAL_DIR,
      paste0(query_id, "_UP_top", top_n, "_HUGO.txt")
    )
    
    down_txt <- file.path(
      INDIVIDUAL_DIR,
      paste0(query_id, "_DOWN_top", top_n, "_HUGO.txt")
    )
    
    write_gene_txt(genes_up, up_txt)
    write_gene_txt(genes_down, down_txt)
    
    manifest_rows[[m]] <- data.frame(
      signature_id = sig,
      query_id = query_id,
      top_n = top_n,
      n_up_genes = length(genes_up),
      n_down_genes = length(genes_down),
      up_txt = rel_path_safe(up_txt),
      down_txt = rel_path_safe(down_txt),
      first_10_up = paste(head(genes_up, 10), collapse = ";"),
      first_10_down = paste(head(genes_down, 10), collapse = ";"),
      stringsAsFactors = FALSE
    )
    
    m <- m + 1
  }
  
  gmt_up <- do.call(rbind, gmt_rows_up)
  gmt_down <- do.call(rbind, gmt_rows_down)
  
  up_path <- file.path(
    UPLOAD_DIR,
    paste0("CML_CMap_batch_uptag_top", top_n, "_HUGO.gmt")
  )
  
  down_path <- file.path(
    UPLOAD_DIR,
    paste0("CML_CMap_batch_dntag_top", top_n, "_HUGO.gmt")
  )
  
  write_gmt(gmt_up, up_path)
  write_gmt(gmt_down, down_path)
  
  log_msg("[WRITE] GMT: ", rel_path_safe(up_path), " | rows: ", nrow(gmt_up))
  log_msg("[WRITE] GMT: ", rel_path_safe(down_path), " | rows: ", nrow(gmt_down))
}

manifest <- do.call(rbind, manifest_rows)

write_csv_safe(manifest, "01_CLUE_query_upload_manifest.csv")
write_csv_safe(manifest, "CLUE_query_upload_manifest.csv", out_dir = TABLE_DIR)

############################################################
# Step 3. Write manual CLUE instructions
############################################################

log_msg("[STEP 3] Writing manual CLUE query instructions...")

instruction_lines <- c(
  "CMap/CLUE MANUAL QUERY INSTRUCTIONS",
  make_line("="),
  paste0("Generated: ", now_chr()),
  "",
  "Use top150 first:",
  paste0("UP GMT:   ", file.path(UPLOAD_DIR, "CML_CMap_batch_uptag_top150_HUGO.gmt")),
  paste0("DOWN GMT: ", file.path(UPLOAD_DIR, "CML_CMap_batch_dntag_top150_HUGO.gmt")),
  "",
  "Manual query plan:",
  "1) Open CLUE/CMap Query app.",
  "2) Use Batch Query mode.",
  "3) Upload the uptag GMT file as the UP-regulated gene-set collection.",
  "4) Upload the dntag GMT file as the DOWN-regulated gene-set collection.",
  "5) Run the query.",
  "6) Download/export all available result tables/files.",
  "7) Put every downloaded file into:",
  paste0("   ", RESULTS_DIR),
  "",
  "Fallbacks:",
  "- If CLUE reports many invalid genes or many valid-but-not-used genes, rerun with top100 GMT files.",
  "- If top100 is still poor, rerun with top50 GMT files.",
  "- Do not mix top150/top100/top50 outputs in the same final interpretation unless clearly labeled.",
  "",
  "Biological interpretation gate:",
  "- GSE279135_Dx_vs_CTRL is a disease signature. Prioritize negative/reversing perturbagens.",
  "- GSE279135_12M_TKI_vs_Dx is a long-term treatment-remodeling signature. Prioritize positive/mimicking perturbagens.",
  "- GSE33075_1M_IM_vs_Dx is a short-term imatinib-remodeling signature. Prioritize positive/mimicking perturbagens.",
  "",
  "Coherence gate:",
  "Proceed to manuscript use only if outputs show class-level coherence, such as:",
  "- BCR-ABL/TKI-related compounds",
  "- redox/ferroptosis modulators",
  "- mitochondrial/OXPHOS perturbagens",
  "- mTOR/MYC/cell-cycle perturbagens",
  "- proteostasis/UPR perturbagens",
  "",
  "If the output is random:",
  "- Do not force Figure 5.",
  "- Do not claim perturbational validation.",
  "- Move CMap to 'not pursued after pilot' or omit entirely.",
  make_line("=")
)

instruction_path <- file.path(
  OUT_DIR,
  "02_CLUE_manual_query_instructions.txt"
)

writeLines(instruction_lines, instruction_path, useBytes = TRUE)

log_msg("[WRITE] ", rel_path_safe(instruction_path))

# Also copy to upload dir for convenience.
instruction_copy <- file.path(
  UPLOAD_DIR,
  "README_CLUE_manual_query_instructions.txt"
)

writeLines(instruction_lines, instruction_copy, useBytes = TRUE)

log_msg("[WRITE] ", rel_path_safe(instruction_copy))

############################################################
# Step 4. Results folder placeholder
############################################################

log_msg("[STEP 4] Writing results-folder placeholder...")

placeholder <- c(
  "PLACE CLUE/CMap DOWNLOADED RESULTS HERE",
  make_line("="),
  "After running the manual CLUE query, put all downloaded files in this folder.",
  "",
  "Do not rename files unless necessary.",
  "Keep top150/top100/top50 outputs separate if multiple query sizes were used.",
  "",
  "Expected broad file types:",
  "- csv",
  "- tsv",
  "- txt",
  "- xlsx",
  "- zip",
  "- gct",
  "",
  "Next parser script will inspect this folder and classify result tables.",
  make_line("=")
)

placeholder_path <- file.path(
  RESULTS_DIR,
  "README_place_CLUE_downloaded_results_here.txt"
)

writeLines(placeholder, placeholder_path, useBytes = TRUE)

log_msg("[WRITE] ", rel_path_safe(placeholder_path))

############################################################
# Step 5. Summary
############################################################

log_msg("[STEP 5] Writing package summary...")

gmt_files <- list.files(
  UPLOAD_DIR,
  pattern = "\\.gmt$",
  full.names = TRUE,
  recursive = FALSE
)

txt_files <- list.files(
  INDIVIDUAL_DIR,
  pattern = "\\.txt$",
  full.names = TRUE,
  recursive = FALSE
)

summary_df <- data.frame(
  item = c(
    "signatures",
    "top_n_sets_created",
    "gmt_files_created",
    "individual_txt_files_created",
    "primary_upload_up_gmt",
    "primary_upload_down_gmt",
    "fallback_uploads",
    "manual_results_folder",
    "next_step"
  ),
  value = c(
    length(unique(query_table$signature_id)),
    paste(TOP_N_SET, collapse = ";"),
    length(gmt_files),
    length(txt_files),
    rel_path_safe(file.path(UPLOAD_DIR, "CML_CMap_batch_uptag_top150_HUGO.gmt")),
    rel_path_safe(file.path(UPLOAD_DIR, "CML_CMap_batch_dntag_top150_HUGO.gmt")),
    "top100 and top50 GMTs available if CLUE gene usage is poor",
    rel_path_safe(RESULTS_DIR),
    "Run manual CLUE batch query using top150 UP/DOWN GMTs, then place downloaded results in manual results folder."
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "03_CMap_CLUE_upload_package_summary.csv")
write_csv_safe(summary_df, "CMap_CLUE_upload_package_summary.csv", out_dir = TABLE_DIR)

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
log_msg("CMap/CLUE QUERY UPLOAD PACKAGE COMPLETE")
log_msg("GMT files created: ", length(gmt_files))
log_msg("Individual txt files created: ", length(txt_files))
log_msg("Primary UP GMT: ", file.path(UPLOAD_DIR, "CML_CMap_batch_uptag_top150_HUGO.gmt"))
log_msg("Primary DOWN GMT: ", file.path(UPLOAD_DIR, "CML_CMap_batch_dntag_top150_HUGO.gmt"))
log_msg("Manual results folder: ", RESULTS_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back ONLY:\n")
cat("1) Console output\n")
cat("2) If anything looks wrong, send: ", file.path(OUT_DIR, "03_CMap_CLUE_upload_package_summary.csv"), "\n", sep = "")
cat("\nNEXT MANUAL STEP:\n")
cat("Upload these two files in CLUE Batch Query:\n")
cat("UP:   ", file.path(UPLOAD_DIR, "CML_CMap_batch_uptag_top150_HUGO.gmt"), "\n", sep = "")
cat("DOWN: ", file.path(UPLOAD_DIR, "CML_CMap_batch_dntag_top150_HUGO.gmt"), "\n", sep = "")
cat("Then put downloaded CLUE results in:\n")
cat(RESULTS_DIR, "\n\n", sep = "")