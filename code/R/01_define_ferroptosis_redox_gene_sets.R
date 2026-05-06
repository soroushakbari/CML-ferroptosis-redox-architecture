# 06_define_ferroptosis_redox_gene_sets.R
# ---------------------------------------
# تعریف gene setهای core برای ferroptosis / iron / antioxidant
# + بررسی پوشش این gene setها در دیتاست‌های bulk
#
# خروجی:
#   data_raw/gene_sets/ferroptosis_redox_genesets_core.rds
#   tables/ferroptosis_geneset_coverage_bulk.csv
#   results/qc/bulk/ferroptosis_geneset_coverage_bulk.png + .pdf

library(tidyverse)
library(here)
library(SummarizedExperiment)
library(ggplot2)

root <- here::here()

## 1) تعریف gene setها ----

# توجه: این لیست بر اساس FerrDb و ادبیات ferroptosis curated شده،
# ولی به صورت "core" و قابل مدیریت برای GSVA در CML.
# بعداً اگر خواستی، می‌تونیم با CSV کامل FerrDb جایگزین/گسترش بدیم.

# 1.1. Core ferroptosis drivers (sensitizers)
frg_driver_core <- c(
  "ACSL4", "LPCAT3",
  "ALOX15", "ALOX12", "ALOX5",
  "TFRC", "TFR2", "TF",
  "NCOA4", "STEAP3",
  "DPP4", "CARS1", "SAT1",
  "BACH1", "TP53", "HMOX1",
  "HIF1A", "HMGB1",
  "NOX1", "NOX4",
  "BECN1", "ATG5", "ATG7", "MAP1LC3A",
  "GPX2", "PTGS2"
)

# 1.2. Core ferroptosis suppressors (defense)
frg_suppressor_core <- c(
  "GPX4", "SLC7A11", "SLC3A2",
  "FTH1", "FTL", "SLC40A1",
  "HSPB1", "NFE2L2", "KEAP1",
  "CISD1", "CISD2",
  "AIFM2",   # FSP1
  "GCH1",
  "HSPA5",
  "AKR1C1", "AKR1C2", "AKR1C3",
  "FADS2", "SCD",
  "LAMP2", "SESN2", "ATF4",
  "MTOR", "MUC1", "BRD4",
  "NQO1", "ISCU", "SQSTM1",
  "LONP1"
)

# 1.3. Iron metabolism (import/storage/export & heme/Fe recycling)
iron_metabolism_core <- c(
  "TFRC", "TFR2", "TF",
  "FTH1", "FTL", "FTMT",
  "SLC40A1",       # ferroportin
  "HMOX1", "HAMP",
  "SLC11A2",       # DMT1
  "SLC39A14",
  "STEAP3",
  "NCOA4",         # ferritinophagy
  "IREB2",
  "FPN1"           # alias; ممکن است روی بعضی پلتفرم‌ها باشد
)

# 1.4. Antioxidant / GPX4–GSH axis
antioxidant_gpx4_axis <- c(
  "GPX4", "GPX1", "GPX2",
  "GSR", "GCLC", "GCLM", "GSS",
  "SLC7A11", "SLC3A2",
  "PRDX1", "PRDX6",
  "TXNRD1", "TXN",
  "SRXN1",
  "NFE2L2", "KEAP1",
  "HMOX1",
  "AIFM2",  # FSP1
  "GCH1"
)

# 1.5. Lipid peroxidation / PUFA remodeling
lipid_peroxidation_core <- c(
  "ACSL4", "ACSL3",
  "LPCAT3",
  "ALOX15", "ALOX12", "ALOX5",
  "ALOX5AP",
  "PTGS2",
  "FADS2",
  "SCD",
  "PLIN2", "PLIN4"
)

# 1.6. GSH / NADPH / metabolic redox support
gsh_nadph_axis <- c(
  "GCLC", "GCLM", "GSS", "GSR",
  "SLC7A11", "SLC3A2",
  "G6PD", "PGD", "ME1", "IDH1",
  "NQO1", "TXNRD1"
)

genesets <- list(
  FRG_Driver_core          = unique(frg_driver_core),
  FRG_Suppressor_core      = unique(frg_suppressor_core),
  Iron_Metabolism_core     = unique(iron_metabolism_core),
  Antioxidant_GPX4_axis    = unique(antioxidant_gpx4_axis),
  Lipid_Peroxidation_core  = unique(lipid_peroxidation_core),
  GSH_NADPH_axis           = unique(gsh_nadph_axis)
)

# ذخیره‌ی gene sets
gs_dir <- file.path(root, "data_raw", "gene_sets")
dir.create(gs_dir, recursive = TRUE, showWarnings = FALSE)

gs_rds_file <- file.path(gs_dir, "ferroptosis_redox_genesets_core.rds")
saveRDS(genesets, gs_rds_file)
message("Saved gene sets RDS: ", gs_rds_file)

## 2) coverage در bulk ----

metadata_dir <- file.path(root, "metadata")
bulk_registry_file <- file.path(metadata_dir, "bulk_datasets_registry.csv")
if (!file.exists(bulk_registry_file)) {
  stop("bulk_datasets_registry.csv پیدا نشد. اول 01_data_registry.R را اجرا کن.")
}
bulk_registry <- readr::read_csv(bulk_registry_file, show_col_types = FALSE)

proc_dir <- file.path(root, "data_processed", "bulk")
tables_dir <- file.path(root, "tables")
qc_dir <- file.path(root, "results", "qc", "bulk")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

coverage_list <- list()

for (ds in bulk_registry$dataset_id) {
  se_file <- file.path(proc_dir, paste0(ds, "_SE.rds"))
  if (!file.exists(se_file)) {
    warning("SE file not found for ", ds, ": ", se_file)
    next
  }
  
  se <- readRDS(se_file)
  genes_ds <- rownames(SummarizedExperiment::assay(se))
  
  df <- purrr::map_dfr(
    names(genesets),
    function(gs_name) {
      gs_genes <- genesets[[gs_name]]
      overlap <- intersect(genes_ds, gs_genes)
      tibble(
        dataset_id = ds,
        gene_set   = gs_name,
        n_genes_in_set = length(gs_genes),
        n_genes_present = length(overlap)
      )
    }
  )
  
  coverage_list[[ds]] <- df
}

coverage_df <- dplyr::bind_rows(coverage_list)

cov_file <- file.path(tables_dir, "ferroptosis_geneset_coverage_bulk.csv")
readr::write_csv(coverage_df, cov_file)
message("Saved coverage table: ", cov_file)

# heatmap ساده coverage
p_cov <- ggplot(coverage_df, aes(x = dataset_id, y = gene_set, fill = n_genes_present)) +
  geom_tile(color = "white") +
  geom_text(aes(label = n_genes_present), size = 3) +
  scale_fill_gradient(low = "grey90", high = "black") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  xlab("Dataset") + ylab("Gene set") +
  ggtitle("Coverage of core ferroptosis/redox gene sets in bulk datasets")

png_file <- file.path(qc_dir, "ferroptosis_geneset_coverage_bulk.png")
pdf_file <- file.path(qc_dir, "ferroptosis_geneset_coverage_bulk.pdf")

ggsave(png_file, p_cov, width = 6, height = 4, dpi = 300)
ggsave(pdf_file, p_cov, width = 6, height = 4)

message("Saved coverage plots: ",
        "\n  - ", png_file,
        "\n  - ", pdf_file)
