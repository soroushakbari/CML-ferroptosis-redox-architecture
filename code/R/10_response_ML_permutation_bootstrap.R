############################################################
# 15_response_ML_permutation_bootstrap.R
# Project: Ferroptosis-redox architecture in CML
#
# Purpose:
#   Robustness analysis for exploratory response ML:
#   - GSE14671
#   - GSE2535
#
# Analyses:
#   1) Lock response labels from metadata text.
#   2) Build computed CFVI/module feature matrix.
#   3) Within-cohort repeated stratified CV.
#   4) Cross-cohort transfer.
#   5) Bootstrap confidence intervals for metrics.
#   6) Label-permutation null testing.
#   7) Prevalence-aware PR-AUC interpretation.
#
# Guardrails:
#   - Non-response is the positive class.
#   - No clinical prediction claim.
#   - No validated biomarker language.
#   - ML is exploratory robustness / feature-prioritization only.
############################################################

options(stringsAsFactors = FALSE, scipen = 999)
options(timeout = 7200)

############################################################
# 0. User-tunable constants
############################################################

ROOT <- "D:/Research/My Articles/Ferroptosis and CML"

SEED <- 20260505
N_CV_REPEATS <- 5
N_FOLDS <- 5
N_PERMUTATIONS <- 100
N_BOOTSTRAPS <- 500

POSITIVE_CLASS <- "Non_response"

USE_MODELS <- c("logit", "elastic_net", "xgboost")

############################################################
# 1. Paths
############################################################

IN_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_input_audit"
)

OUT_DIR <- file.path(
  ROOT,
  "manuscript_review",
  "upgrade_audit",
  "response_ML_robustness"
)

DATA_OUT_DIR <- file.path(
  ROOT,
  "data_processed",
  "ML_robustness"
)

TABLE_OUT_DIR <- file.path(
  ROOT,
  "tables",
  "ML_robustness"
)

FIG_OUT_DIR <- file.path(
  ROOT,
  "results",
  "ML_robustness"
)

FEATURE_PREVIEW_CSV <- file.path(
  IN_DIR,
  "07_response_cohort_computed_feature_matrix_preview.csv"
)

############################################################
# 2. Helpers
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

collapse_vec <- function(x, n = 40) {
  if (is.null(x)) return("")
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

write_csv_safe <- function(df, filename, out_dir = OUT_DIR) {
  out <- file.path(out_dir, filename)
  utils::write.csv(df, out, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  log_msg("[WRITE] ", rel_path_safe(out), " | rows: ", nrow(df))
  invisible(out)
}

safe_read_csv <- function(path) {
  if (!file.exists(path)) {
    stop_clear(paste0("Missing required input:\n", path))
  }
  
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

safe_numeric_matrix <- function(df, cols) {
  x <- as.data.frame(df[, cols, drop = FALSE])
  
  for (cc in colnames(x)) {
    x[[cc]] <- suppressWarnings(as.numeric(x[[cc]]))
  }
  
  as.matrix(x)
}

derive_response_label <- function(df) {
  text_cols <- intersect(
    c(
      "metadata_title",
      "metadata_source_name_ch1",
      "metadata_description",
      "metadata_description.2",
      "sample_rowname",
      "sample_id"
    ),
    colnames(df)
  )
  
  if (length(text_cols) == 0) {
    stop_clear("No metadata text columns available for response label derivation.")
  }
  
  txt <- apply(df[, text_cols, drop = FALSE], 1, function(x) {
    paste(as.character(x), collapse = " | ")
  })
  
  txt_low <- tolower(txt)
  
  nonresponse_hit <- grepl(
    "non[-_ ]?responder|nonresponder|non response|non-response|>65% ph-positive|failure|no cytogenetic response",
    txt_low,
    perl = TRUE
  )
  
  response_hit <- grepl(
    "responder|complete cytogenetic response|ccyr|major cytogenetic response|mcy",
    txt_low,
    perl = TRUE
  )
  
  label <- rep(NA_character_, length(txt_low))
  label[nonresponse_hit] <- "Non_response"
  label[!nonresponse_hit & response_hit] <- "Response"
  
  data.frame(
    response_label = label,
    label_source_columns = paste(text_cols, collapse = ";"),
    label_text_preview = substr(txt, 1, 240),
    stringsAsFactors = FALSE
  )
}

auc_roc <- function(y, p) {
  y <- as.integer(y)
  p <- as.numeric(p)
  
  keep <- !is.na(y) & !is.na(p)
  y <- y[keep]
  p <- p[keep]
  
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  
  r <- rank(p, ties.method = "average")
  auc <- (sum(r[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
  
  as.numeric(auc)
}

average_precision <- function(y, p) {
  y <- as.integer(y)
  p <- as.numeric(p)
  
  keep <- !is.na(y) & !is.na(p)
  y <- y[keep]
  p <- p[keep]
  
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  
  ord <- order(p, decreasing = TRUE)
  y_ord <- y[ord]
  
  tp <- cumsum(y_ord == 1)
  fp <- cumsum(y_ord == 0)
  
  precision <- tp / (tp + fp)
  
  ap <- sum(precision[y_ord == 1]) / n_pos
  
  as.numeric(ap)
}

classification_metrics <- function(y, p, threshold = 0.5) {
  y <- as.integer(y)
  p <- as.numeric(p)
  
  keep <- !is.na(y) & !is.na(p)
  y <- y[keep]
  p <- p[keep]
  
  if (length(y) == 0 || length(unique(y)) < 2) {
    return(data.frame(
      threshold = threshold,
      sensitivity = NA_real_,
      specificity = NA_real_,
      balanced_accuracy = NA_real_,
      accuracy = NA_real_,
      brier = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  
  pred <- ifelse(p >= threshold, 1L, 0L)
  
  tp <- sum(pred == 1 & y == 1)
  tn <- sum(pred == 0 & y == 0)
  fp <- sum(pred == 1 & y == 0)
  fn <- sum(pred == 0 & y == 1)
  
  sens <- ifelse((tp + fn) > 0, tp / (tp + fn), NA_real_)
  spec <- ifelse((tn + fp) > 0, tn / (tn + fp), NA_real_)
  bal <- mean(c(sens, spec), na.rm = TRUE)
  acc <- mean(pred == y)
  brier <- mean((p - y)^2)
  
  data.frame(
    threshold = threshold,
    sensitivity = sens,
    specificity = spec,
    balanced_accuracy = bal,
    accuracy = acc,
    brier = brier,
    stringsAsFactors = FALSE
  )
}

all_metrics <- function(y, p, threshold = 0.5) {
  cm <- classification_metrics(y, p, threshold = threshold)
  
  prevalence <- mean(as.integer(y) == 1, na.rm = TRUE)
  
  data.frame(
    prevalence_nonresponse = prevalence,
    auroc = auc_roc(y, p),
    auprc_average_precision = average_precision(y, p),
    auprc_lift_over_prevalence = ifelse(
      !is.na(prevalence) && prevalence > 0,
      average_precision(y, p) / prevalence,
      NA_real_
    ),
    cm,
    stringsAsFactors = FALSE
  )
}

bootstrap_ci_metrics <- function(y, p, B = 500, seed = 1, threshold = 0.5) {
  set.seed(seed)
  
  y <- as.integer(y)
  p <- as.numeric(p)
  
  keep <- !is.na(y) & !is.na(p)
  y <- y[keep]
  p <- p[keep]
  
  rows <- vector("list", B)
  
  for (b in seq_len(B)) {
    idx <- sample(seq_along(y), size = length(y), replace = TRUE)
    
    if (length(unique(y[idx])) < 2) {
      rows[[b]] <- NULL
      next
    }
    
    met <- all_metrics(y[idx], p[idx], threshold = threshold)
    met$bootstrap_iter <- b
    rows[[b]] <- met
  }
  
  boot <- rbind_fill(rows)
  
  metric_cols <- setdiff(colnames(boot), "bootstrap_iter")
  
  summary_rows <- lapply(metric_cols, function(m) {
    x <- as.numeric(boot[[m]])
    
    data.frame(
      metric = m,
      n_boot_valid = sum(!is.na(x)),
      mean = mean(x, na.rm = TRUE),
      median = stats::median(x, na.rm = TRUE),
      ci_low_2.5 = suppressWarnings(stats::quantile(x, 0.025, na.rm = TRUE, names = FALSE)),
      ci_high_97.5 = suppressWarnings(stats::quantile(x, 0.975, na.rm = TRUE, names = FALSE)),
      stringsAsFactors = FALSE
    )
  })
  
  list(
    bootstrap_raw = boot,
    bootstrap_summary = rbind_fill(summary_rows)
  )
}

make_stratified_folds <- function(y, k = 5, seed = 1) {
  set.seed(seed)
  
  y <- as.integer(y)
  folds <- rep(NA_integer_, length(y))
  
  for (cls in sort(unique(y))) {
    idx <- which(y == cls)
    idx <- sample(idx)
    
    k_eff <- min(k, length(idx))
    
    fold_assign <- rep(seq_len(k_eff), length.out = length(idx))
    folds[idx] <- fold_assign
  }
  
  folds
}

prepare_train_test <- function(x_train, x_test) {
  x_train <- as.matrix(x_train)
  x_test <- as.matrix(x_test)
  
  med <- apply(x_train, 2, stats::median, na.rm = TRUE)
  med[is.na(med)] <- 0
  
  for (j in seq_len(ncol(x_train))) {
    x_train[is.na(x_train[, j]), j] <- med[j]
    x_test[is.na(x_test[, j]), j] <- med[j]
  }
  
  mu <- colMeans(x_train, na.rm = TRUE)
  sdv <- apply(x_train, 2, stats::sd, na.rm = TRUE)
  sdv[is.na(sdv) | sdv == 0] <- 1
  
  x_train_scaled <- sweep(x_train, 2, mu, "-")
  x_train_scaled <- sweep(x_train_scaled, 2, sdv, "/")
  
  x_test_scaled <- sweep(x_test, 2, mu, "-")
  x_test_scaled <- sweep(x_test_scaled, 2, sdv, "/")
  
  list(
    x_train = x_train_scaled,
    x_test = x_test_scaled
  )
}

fit_predict_logit <- function(x_train, y_train, x_test) {
  train_df <- as.data.frame(x_train)
  train_df$y <- as.integer(y_train)
  
  if (length(unique(train_df$y)) < 2) {
    return(rep(mean(train_df$y), nrow(x_test)))
  }
  
  fit <- tryCatch(
    suppressWarnings(stats::glm(y ~ ., data = train_df, family = stats::binomial())),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(rep(mean(train_df$y), nrow(x_test)))
  }
  
  test_df <- as.data.frame(x_test)
  
  p <- tryCatch(
    suppressWarnings(stats::predict(fit, newdata = test_df, type = "response")),
    error = function(e) rep(mean(train_df$y), nrow(x_test))
  )
  
  p <- as.numeric(p)
  p[is.na(p)] <- mean(train_df$y)
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  
  p
}

fit_predict_elastic_net <- function(x_train, y_train, x_test) {
  if (!requireNamespace("glmnet", quietly = TRUE)) {
    return(rep(NA_real_, nrow(x_test)))
  }
  
  y_train <- as.integer(y_train)
  
  if (length(unique(y_train)) < 2) {
    return(rep(mean(y_train), nrow(x_test)))
  }
  
  nfolds <- min(5, table(y_train))
  nfolds <- max(3, min(nfolds))
  
  fit <- tryCatch(
    suppressWarnings(
      glmnet::cv.glmnet(
        x = x_train,
        y = y_train,
        family = "binomial",
        alpha = 0.5,
        nfolds = nfolds,
        type.measure = "deviance"
      )
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(rep(mean(y_train), nrow(x_test)))
  }
  
  p <- tryCatch(
    as.numeric(stats::predict(fit, newx = x_test, s = "lambda.1se", type = "response")),
    error = function(e) rep(mean(y_train), nrow(x_test))
  )
  
  p[is.na(p)] <- mean(y_train)
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  
  p
}

fit_predict_xgboost <- function(x_train, y_train, x_test) {
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    return(rep(NA_real_, nrow(x_test)))
  }
  
  y_train <- as.integer(y_train)
  
  if (length(unique(y_train)) < 2) {
    return(rep(mean(y_train), nrow(x_test)))
  }
  
  n_pos <- sum(y_train == 1)
  n_neg <- sum(y_train == 0)
  spw <- ifelse(n_pos > 0, n_neg / n_pos, 1)
  
  dtrain <- xgboost::xgb.DMatrix(data = x_train, label = y_train)
  dtest <- xgboost::xgb.DMatrix(data = x_test)
  
  fit <- tryCatch(
    suppressWarnings(
      xgboost::xgb.train(
        data = dtrain,
        nrounds = 40,
        verbose = 0,
        objective = "binary:logistic",
        eval_metric = "logloss",
        max_depth = 2,
        eta = 0.05,
        subsample = 0.8,
        colsample_bytree = 0.8,
        min_child_weight = 1,
        scale_pos_weight = spw
      )
    ),
    error = function(e) NULL
  )
  
  if (is.null(fit)) {
    return(rep(mean(y_train), nrow(x_test)))
  }
  
  p <- tryCatch(
    as.numeric(stats::predict(fit, dtest)),
    error = function(e) rep(mean(y_train), nrow(x_test))
  )
  
  p[is.na(p)] <- mean(y_train)
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  
  p
}

fit_predict_model <- function(model_name, x_train, y_train, x_test) {
  pp <- prepare_train_test(x_train, x_test)
  
  if (model_name == "logit") {
    return(fit_predict_logit(pp$x_train, y_train, pp$x_test))
  }
  
  if (model_name == "elastic_net") {
    return(fit_predict_elastic_net(pp$x_train, y_train, pp$x_test))
  }
  
  if (model_name == "xgboost") {
    return(fit_predict_xgboost(pp$x_train, y_train, pp$x_test))
  }
  
  rep(NA_real_, nrow(x_test))
}

within_cv_predictions <- function(df, feature_cols, model_name, repeats = 5, k = 5, seed = 1) {
  y <- as.integer(df$y)
  x <- safe_numeric_matrix(df, feature_cols)
  
  pred_mat <- matrix(
    NA_real_,
    nrow = nrow(df),
    ncol = repeats,
    dimnames = list(df$sample_id, paste0("repeat_", seq_len(repeats)))
  )
  
  for (r in seq_len(repeats)) {
    folds <- make_stratified_folds(y, k = k, seed = seed + r)
    
    for (fold in sort(unique(folds))) {
      test_idx <- which(folds == fold)
      train_idx <- setdiff(seq_len(nrow(df)), test_idx)
      
      pred_mat[test_idx, r] <- fit_predict_model(
        model_name = model_name,
        x_train = x[train_idx, , drop = FALSE],
        y_train = y[train_idx],
        x_test = x[test_idx, , drop = FALSE]
      )
    }
  }
  
  pred <- rowMeans(pred_mat, na.rm = TRUE)
  pred[is.nan(pred)] <- NA_real_
  
  pred
}

cross_cohort_prediction <- function(train_df, test_df, feature_cols, model_name) {
  fit_predict_model(
    model_name = model_name,
    x_train = safe_numeric_matrix(train_df, feature_cols),
    y_train = as.integer(train_df$y),
    x_test = safe_numeric_matrix(test_df, feature_cols)
  )
}

permutation_summary <- function(null_df, observed_df, metric_cols, context_cols) {
  rows <- list()
  
  for (i in seq_len(nrow(observed_df))) {
    obs_row <- observed_df[i, , drop = FALSE]
    
    sub <- null_df
    
    for (cc in context_cols) {
      sub <- sub[sub[[cc]] == obs_row[[cc]][1], , drop = FALSE]
    }
    
    for (metric in metric_cols) {
      obs <- as.numeric(obs_row[[metric]][1])
      null_vals <- as.numeric(sub[[metric]])
      
      null_vals <- null_vals[!is.na(null_vals)]
      
      if (length(null_vals) == 0 || is.na(obs)) {
        emp_p <- NA_real_
        null_mean <- NA_real_
        null_sd <- NA_real_
        null_q95 <- NA_real_
      } else {
        if (metric == "brier") {
          emp_p <- (1 + sum(null_vals <= obs)) / (length(null_vals) + 1)
        } else {
          emp_p <- (1 + sum(null_vals >= obs)) / (length(null_vals) + 1)
        }
        
        null_mean <- mean(null_vals, na.rm = TRUE)
        null_sd <- stats::sd(null_vals, na.rm = TRUE)
        null_q95 <- stats::quantile(null_vals, 0.95, na.rm = TRUE, names = FALSE)
      }
      
      rows[[length(rows) + 1]] <- data.frame(
        obs_row[, context_cols, drop = FALSE],
        metric = metric,
        observed = obs,
        null_mean = null_mean,
        null_sd = null_sd,
        null_95th_percentile = null_q95,
        empirical_p = emp_p,
        n_permutations = length(null_vals),
        stringsAsFactors = FALSE
      )
    }
  }
  
  rbind_fill(rows)
}

save_dual_plot <- function(plot_obj, stem, width = 9, height = 6) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) return(invisible(FALSE))
  
  png_path <- file.path(FIG_OUT_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_OUT_DIR, paste0(stem, ".pdf"))
  
  ggplot2::ggsave(png_path, plot_obj, width = width, height = height, dpi = 320)
  ggplot2::ggsave(pdf_path, plot_obj, width = width, height = height)
  
  log_msg("[WRITE] plot: ", rel_path_safe(png_path))
  log_msg("[WRITE] plot: ", rel_path_safe(pdf_path))
  
  invisible(TRUE)
}

############################################################
# 3. Preconditions
############################################################

if (!dir.exists(ROOT)) stop_clear("Project root does not exist.")
if (!file.exists(FEATURE_PREVIEW_CSV)) stop_clear(paste0("Missing feature preview:\n", FEATURE_PREVIEW_CSV))

dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(DATA_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TABLE_OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_OUT_DIR, recursive = TRUE, showWarnings = FALSE)

LOG_FILE <- file.path(OUT_DIR, "99_response_ML_robustness_console_log.txt")
cat("", file = LOG_FILE)

log_msg <- function(...) {
  txt <- paste0(...)
  message(txt)
  cat(now_chr(), " | ", txt, "\n", file = LOG_FILE, append = TRUE)
}

############################################################
# 4. Start
############################################################

set.seed(SEED)

log_msg(make_line("="))
log_msg("RESPONSE ML PERMUTATION + BOOTSTRAP ROBUSTNESS")
log_msg(make_line("="))
log_msg("Started: ", now_chr())
log_msg("ROOT: ", ROOT)
log_msg("OUT_DIR: ", OUT_DIR)
log_msg("N_CV_REPEATS: ", N_CV_REPEATS)
log_msg("N_PERMUTATIONS: ", N_PERMUTATIONS)
log_msg("N_BOOTSTRAPS: ", N_BOOTSTRAPS)
log_msg(make_line("-"))

############################################################
# 5. Load and lock labels
############################################################

log_msg("[STEP 1] Loading feature matrix and locking response labels...")

raw <- safe_read_csv(FEATURE_PREVIEW_CSV)

label_info <- derive_response_label(raw)

ml_df <- cbind(raw, label_info)

ml_df$response_label <- factor(
  ml_df$response_label,
  levels = c("Response", "Non_response")
)

ml_df$y <- ifelse(ml_df$response_label == POSITIVE_CLASS, 1L, 0L)

feature_cols <- grep("^computed_", colnames(ml_df), value = TRUE)
feature_cols <- setdiff(feature_cols, character(0))

bad_features <- feature_cols[
  vapply(feature_cols, function(cc) all(is.na(suppressWarnings(as.numeric(ml_df[[cc]])))), logical(1))
]

feature_cols <- setdiff(feature_cols, bad_features)

if (length(feature_cols) < 3) {
  stop_clear("Fewer than 3 computed ML features are available.")
}

label_lock <- rbind_fill(lapply(split(ml_df, ml_df$cohort), function(d) {
  data.frame(
    cohort = unique(d$cohort),
    n = nrow(d),
    n_response = sum(d$response_label == "Response", na.rm = TRUE),
    n_nonresponse = sum(d$response_label == "Non_response", na.rm = TRUE),
    positive_class = POSITIVE_CLASS,
    label_source_columns = unique(d$label_source_columns)[1],
    response_label_preview = collapse_vec(d$label_text_preview, n = 8),
    stringsAsFactors = FALSE
  )
}))

write_csv_safe(label_lock, "01_locked_response_label_summary.csv")
write_csv_safe(ml_df, "02_locked_ML_feature_matrix.csv")

write_csv_safe(label_lock, "response_ML_locked_response_label_summary.csv", out_dir = TABLE_OUT_DIR)
write_csv_safe(ml_df, "response_ML_locked_feature_matrix.csv", out_dir = TABLE_OUT_DIR)

saveRDS(ml_df, file.path(DATA_OUT_DIR, "response_ML_locked_feature_matrix.rds"))
log_msg("[WRITE] ", rel_path_safe(file.path(DATA_OUT_DIR, "response_ML_locked_feature_matrix.rds")))

if (any(is.na(ml_df$response_label))) {
  bad <- ml_df[is.na(ml_df$response_label), c("cohort", "sample_id", "label_text_preview"), drop = FALSE]
  write_csv_safe(bad, "00_unresolved_response_labels_FATAL.csv")
  stop_clear("Some response labels could not be resolved. Inspect 00_unresolved_response_labels_FATAL.csv.")
}

for (co in unique(ml_df$cohort)) {
  d <- ml_df[ml_df$cohort == co, , drop = FALSE]
  if (length(unique(d$y)) < 2) {
    stop_clear(paste0("Cohort ", co, " does not contain both response classes."))
  }
}

############################################################
# 6. Model availability
############################################################

log_msg("[STEP 2] Checking model availability...")

model_availability <- data.frame(
  model = USE_MODELS,
  available = c(
    TRUE,
    requireNamespace("glmnet", quietly = TRUE),
    requireNamespace("xgboost", quietly = TRUE)
  ),
  package_required = c("base stats", "glmnet", "xgboost"),
  stringsAsFactors = FALSE
)

models_to_run <- model_availability$model[model_availability$available]

write_csv_safe(model_availability, "03_model_availability.csv")

log_msg("[INFO] Models to run: ", collapse_vec(models_to_run))

if (length(models_to_run) == 0) {
  stop_clear("No ML models available.")
}

############################################################
# 7. Within-cohort observed CV
############################################################

log_msg("[STEP 3] Running observed within-cohort repeated CV...")

within_pred_rows <- list()
within_metric_rows <- list()

for (co in unique(ml_df$cohort)) {
  d <- ml_df[ml_df$cohort == co, , drop = FALSE]
  
  for (model in models_to_run) {
    log_msg("[WITHIN OBS] ", co, " | ", model)
    
    pred <- within_cv_predictions(
      df = d,
      feature_cols = feature_cols,
      model_name = model,
      repeats = N_CV_REPEATS,
      k = N_FOLDS,
      seed = SEED
    )
    
    pred_df <- data.frame(
      cohort = co,
      model = model,
      sample_id = d$sample_id,
      response_label = as.character(d$response_label),
      y = d$y,
      predicted_nonresponse_probability = pred,
      stringsAsFactors = FALSE
    )
    
    within_pred_rows[[length(within_pred_rows) + 1]] <- pred_df
    
    met <- all_metrics(d$y, pred, threshold = 0.5)
    met$cohort <- co
    met$model <- model
    met$n_samples <- nrow(d)
    met$n_nonresponse <- sum(d$y == 1)
    met$n_response <- sum(d$y == 0)
    
    within_metric_rows[[length(within_metric_rows) + 1]] <- met
  }
}

within_predictions <- rbind_fill(within_pred_rows)
within_observed <- rbind_fill(within_metric_rows)

within_observed <- within_observed[, c(
  "cohort", "model", "n_samples", "n_response", "n_nonresponse",
  "prevalence_nonresponse", "auroc", "auprc_average_precision",
  "auprc_lift_over_prevalence", "threshold", "sensitivity", "specificity",
  "balanced_accuracy", "accuracy", "brier"
)]

write_csv_safe(within_predictions, "04_within_cohort_observed_predictions.csv")
write_csv_safe(within_observed, "05_within_cohort_observed_metrics.csv")

############################################################
# 8. Within-cohort bootstrap
############################################################

log_msg("[STEP 4] Bootstrapping within-cohort observed predictions...")

within_boot_rows <- list()

for (i in seq_len(nrow(within_observed))) {
  co <- within_observed$cohort[i]
  model <- within_observed$model[i]
  
  pdat <- within_predictions[
    within_predictions$cohort == co &
      within_predictions$model == model,
    ,
    drop = FALSE
  ]
  
  boot <- bootstrap_ci_metrics(
    y = pdat$y,
    p = pdat$predicted_nonresponse_probability,
    B = N_BOOTSTRAPS,
    seed = SEED + i,
    threshold = 0.5
  )
  
  bs <- boot$bootstrap_summary
  bs$cohort <- co
  bs$model <- model
  
  within_boot_rows[[length(within_boot_rows) + 1]] <- bs
}

within_bootstrap_ci <- rbind_fill(within_boot_rows)
within_bootstrap_ci <- within_bootstrap_ci[, c(
  "cohort", "model", "metric", "n_boot_valid", "mean", "median",
  "ci_low_2.5", "ci_high_97.5"
)]

write_csv_safe(within_bootstrap_ci, "06_within_cohort_bootstrap_CI.csv")

############################################################
# 9. Within-cohort permutation nulls
############################################################

log_msg("[STEP 5] Running within-cohort label permutation nulls...")

within_perm_rows <- list()

for (co in unique(ml_df$cohort)) {
  d0 <- ml_df[ml_df$cohort == co, , drop = FALSE]
  
  for (model in models_to_run) {
    for (perm in seq_len(N_PERMUTATIONS)) {
      if (perm %% 20 == 0) {
        log_msg("[WITHIN PERM] ", co, " | ", model, " | perm ", perm, "/", N_PERMUTATIONS)
      }
      
      d <- d0
      d$y <- sample(d$y)
      
      pred <- within_cv_predictions(
        df = d,
        feature_cols = feature_cols,
        model_name = model,
        repeats = N_CV_REPEATS,
        k = N_FOLDS,
        seed = SEED + 10000 + perm
      )
      
      met <- all_metrics(d$y, pred, threshold = 0.5)
      met$cohort <- co
      met$model <- model
      met$permutation_iter <- perm
      
      within_perm_rows[[length(within_perm_rows) + 1]] <- met
    }
  }
}

within_perm <- rbind_fill(within_perm_rows)

within_perm <- within_perm[, c(
  "cohort", "model", "permutation_iter", "prevalence_nonresponse",
  "auroc", "auprc_average_precision", "auprc_lift_over_prevalence",
  "threshold", "sensitivity", "specificity", "balanced_accuracy",
  "accuracy", "brier"
)]

write_csv_safe(within_perm, "07_within_cohort_permutation_null_metrics.csv")

metric_cols_for_perm <- c(
  "auroc",
  "auprc_average_precision",
  "auprc_lift_over_prevalence",
  "balanced_accuracy",
  "brier"
)

within_perm_summary <- permutation_summary(
  null_df = within_perm,
  observed_df = within_observed,
  metric_cols = metric_cols_for_perm,
  context_cols = c("cohort", "model")
)

write_csv_safe(within_perm_summary, "08_within_cohort_permutation_summary.csv")

############################################################
# 10. Cross-cohort observed transfer
############################################################

log_msg("[STEP 6] Running observed cross-cohort transfer...")

cohorts <- unique(ml_df$cohort)

cross_pred_rows <- list()
cross_metric_rows <- list()

directions <- list(
  c("GSE14671", "GSE2535"),
  c("GSE2535", "GSE14671")
)

for (dir in directions) {
  train_co <- dir[1]
  test_co <- dir[2]
  
  train_df <- ml_df[ml_df$cohort == train_co, , drop = FALSE]
  test_df <- ml_df[ml_df$cohort == test_co, , drop = FALSE]
  
  for (model in models_to_run) {
    log_msg("[CROSS OBS] ", train_co, " -> ", test_co, " | ", model)
    
    pred <- cross_cohort_prediction(
      train_df = train_df,
      test_df = test_df,
      feature_cols = feature_cols,
      model_name = model
    )
    
    pred_df <- data.frame(
      train_cohort = train_co,
      test_cohort = test_co,
      model = model,
      sample_id = test_df$sample_id,
      response_label = as.character(test_df$response_label),
      y = test_df$y,
      predicted_nonresponse_probability = pred,
      stringsAsFactors = FALSE
    )
    
    cross_pred_rows[[length(cross_pred_rows) + 1]] <- pred_df
    
    met <- all_metrics(test_df$y, pred, threshold = 0.5)
    met$train_cohort <- train_co
    met$test_cohort <- test_co
    met$model <- model
    met$n_test_samples <- nrow(test_df)
    met$n_test_nonresponse <- sum(test_df$y == 1)
    met$n_test_response <- sum(test_df$y == 0)
    
    cross_metric_rows[[length(cross_metric_rows) + 1]] <- met
  }
}

cross_predictions <- rbind_fill(cross_pred_rows)
cross_observed <- rbind_fill(cross_metric_rows)

cross_observed <- cross_observed[, c(
  "train_cohort", "test_cohort", "model",
  "n_test_samples", "n_test_response", "n_test_nonresponse",
  "prevalence_nonresponse", "auroc", "auprc_average_precision",
  "auprc_lift_over_prevalence", "threshold", "sensitivity", "specificity",
  "balanced_accuracy", "accuracy", "brier"
)]

write_csv_safe(cross_predictions, "09_cross_cohort_observed_predictions.csv")
write_csv_safe(cross_observed, "10_cross_cohort_observed_metrics.csv")

############################################################
# 11. Cross-cohort bootstrap
############################################################

log_msg("[STEP 7] Bootstrapping cross-cohort test predictions...")

cross_boot_rows <- list()

for (i in seq_len(nrow(cross_observed))) {
  train_co <- cross_observed$train_cohort[i]
  test_co <- cross_observed$test_cohort[i]
  model <- cross_observed$model[i]
  
  pdat <- cross_predictions[
    cross_predictions$train_cohort == train_co &
      cross_predictions$test_cohort == test_co &
      cross_predictions$model == model,
    ,
    drop = FALSE
  ]
  
  boot <- bootstrap_ci_metrics(
    y = pdat$y,
    p = pdat$predicted_nonresponse_probability,
    B = N_BOOTSTRAPS,
    seed = SEED + 500 + i,
    threshold = 0.5
  )
  
  bs <- boot$bootstrap_summary
  bs$train_cohort <- train_co
  bs$test_cohort <- test_co
  bs$model <- model
  
  cross_boot_rows[[length(cross_boot_rows) + 1]] <- bs
}

cross_bootstrap_ci <- rbind_fill(cross_boot_rows)

cross_bootstrap_ci <- cross_bootstrap_ci[, c(
  "train_cohort", "test_cohort", "model", "metric",
  "n_boot_valid", "mean", "median", "ci_low_2.5", "ci_high_97.5"
)]

write_csv_safe(cross_bootstrap_ci, "11_cross_cohort_bootstrap_CI.csv")

############################################################
# 12. Cross-cohort permutation nulls
############################################################

log_msg("[STEP 8] Running cross-cohort training-label permutation nulls...")

cross_perm_rows <- list()

for (dir in directions) {
  train_co <- dir[1]
  test_co <- dir[2]
  
  train0 <- ml_df[ml_df$cohort == train_co, , drop = FALSE]
  test_df <- ml_df[ml_df$cohort == test_co, , drop = FALSE]
  
  for (model in models_to_run) {
    for (perm in seq_len(N_PERMUTATIONS)) {
      if (perm %% 20 == 0) {
        log_msg("[CROSS PERM] ", train_co, " -> ", test_co, " | ", model, " | perm ", perm, "/", N_PERMUTATIONS)
      }
      
      train_df <- train0
      train_df$y <- sample(train_df$y)
      
      pred <- cross_cohort_prediction(
        train_df = train_df,
        test_df = test_df,
        feature_cols = feature_cols,
        model_name = model
      )
      
      met <- all_metrics(test_df$y, pred, threshold = 0.5)
      met$train_cohort <- train_co
      met$test_cohort <- test_co
      met$model <- model
      met$permutation_iter <- perm
      
      cross_perm_rows[[length(cross_perm_rows) + 1]] <- met
    }
  }
}

cross_perm <- rbind_fill(cross_perm_rows)

cross_perm <- cross_perm[, c(
  "train_cohort", "test_cohort", "model", "permutation_iter",
  "prevalence_nonresponse", "auroc", "auprc_average_precision",
  "auprc_lift_over_prevalence", "threshold", "sensitivity",
  "specificity", "balanced_accuracy", "accuracy", "brier"
)]

write_csv_safe(cross_perm, "12_cross_cohort_permutation_null_metrics.csv")

cross_perm_summary <- permutation_summary(
  null_df = cross_perm,
  observed_df = cross_observed,
  metric_cols = metric_cols_for_perm,
  context_cols = c("train_cohort", "test_cohort", "model")
)

write_csv_safe(cross_perm_summary, "13_cross_cohort_permutation_summary.csv")

############################################################
# 13. Model decision table
############################################################

log_msg("[STEP 9] Building ML robustness decision table...")

within_key <- within_perm_summary[
  within_perm_summary$metric %in% c("auroc", "auprc_average_precision", "balanced_accuracy"),
  ,
  drop = FALSE
]

cross_key <- cross_perm_summary[
  cross_perm_summary$metric %in% c("auroc", "auprc_average_precision", "balanced_accuracy"),
  ,
  drop = FALSE
]

within_key$analysis <- "within_cohort_repeated_CV"
cross_key$analysis <- "cross_cohort_transfer"

colnames(within_key)[colnames(within_key) == "cohort"] <- "test_context"
within_key$train_context <- within_key$test_context

colnames(cross_key)[colnames(cross_key) == "train_cohort"] <- "train_context"
colnames(cross_key)[colnames(cross_key) == "test_cohort"] <- "test_context"

decision_key <- rbind_fill(list(
  within_key[, c("analysis", "train_context", "test_context", "model", "metric", "observed", "null_mean", "empirical_p", "n_permutations")],
  cross_key[, c("analysis", "train_context", "test_context", "model", "metric", "observed", "null_mean", "empirical_p", "n_permutations")]
))

decision_key$passes_relaxed_null <- with(
  decision_key,
  !is.na(empirical_p) &
    empirical_p <= 0.10 &
    metric %in% c("auroc", "auprc_average_precision", "balanced_accuracy")
)

decision_key$passes_strict_null <- with(
  decision_key,
  !is.na(empirical_p) &
    empirical_p <= 0.05 &
    metric %in% c("auroc", "auprc_average_precision", "balanced_accuracy")
)

write_csv_safe(decision_key, "14_ML_robustness_metric_decision_table.csv")
write_csv_safe(decision_key, "ML_robustness_metric_decision_table.csv", out_dir = TABLE_OUT_DIR)

n_strict <- sum(decision_key$passes_strict_null, na.rm = TRUE)
n_relaxed <- sum(decision_key$passes_relaxed_null, na.rm = TRUE)

if (n_strict >= 2) {
  ml_recommendation <- "KEEP_ML_AS_EXPLORATORY_MAIN_OR_SMALL_PANEL_WITH_NULL_TESTING"
  ml_reason <- paste(
    "At least two metric/model/context combinations exceeded permutation null at empirical p <= 0.05.",
    "Keep ML cautiously as exploratory robustness evidence; do not call it validated prediction."
  )
} else if (n_relaxed >= 2) {
  ml_recommendation <- "KEEP_ML_AS_EXPLORATORY_SUPPLEMENT_OR_MINOR_PANEL"
  ml_reason <- paste(
    "Some signals exceed relaxed permutation null, but strict support is limited.",
    "Use ML as exploratory feature-separability evidence, preferably supplement/minor panel."
  )
} else {
  ml_recommendation <- "DOWNGRADE_ML_TO_SUPPLEMENT_OR_TEXT_ONLY"
  ml_reason <- paste(
    "Observed ML performance did not clearly separate from permutation null.",
    "Do not use ML as a central manuscript claim."
  )
}

summary_df <- data.frame(
  item = c(
    "n_samples_total",
    "n_GSE14671",
    "n_GSE2535",
    "positive_class",
    "features_used",
    "models_available",
    "within_cohort_metric_rows",
    "cross_cohort_metric_rows",
    "permutations_per_context",
    "bootstraps_per_context",
    "strict_null_passes_p_le_0.05",
    "relaxed_null_passes_p_le_0.10",
    "ML_recommendation"
  ),
  value = c(
    nrow(ml_df),
    sum(ml_df$cohort == "GSE14671"),
    sum(ml_df$cohort == "GSE2535"),
    POSITIVE_CLASS,
    paste(feature_cols, collapse = ";"),
    paste(models_to_run, collapse = ";"),
    nrow(within_observed),
    nrow(cross_observed),
    N_PERMUTATIONS,
    N_BOOTSTRAPS,
    n_strict,
    n_relaxed,
    ml_recommendation
  ),
  stringsAsFactors = FALSE
)

write_csv_safe(summary_df, "15_response_ML_robustness_summary.csv")
write_csv_safe(summary_df, "response_ML_robustness_summary.csv", out_dir = TABLE_OUT_DIR)

############################################################
# 14. Plots
############################################################

log_msg("[STEP 10] Making robustness plots...")

if (requireNamespace("ggplot2", quietly = TRUE)) {
  # Observed vs null for AUROC/AUPRC within.
  within_plot_null <- within_perm[
    within_perm$model %in% models_to_run,
    ,
    drop = FALSE
  ]
  
  within_plot_obs <- within_observed
  
  plot_metric_long_null <- rbind(
    data.frame(
      analysis = "Within-cohort CV",
      context = paste(within_plot_null$cohort, within_plot_null$model, sep = " | "),
      model = within_plot_null$model,
      metric = "AUROC",
      value = within_plot_null$auroc,
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis = "Within-cohort CV",
      context = paste(within_plot_null$cohort, within_plot_null$model, sep = " | "),
      model = within_plot_null$model,
      metric = "AUPRC",
      value = within_plot_null$auprc_average_precision,
      stringsAsFactors = FALSE
    )
  )
  
  plot_metric_long_obs <- rbind(
    data.frame(
      analysis = "Within-cohort CV",
      context = paste(within_plot_obs$cohort, within_plot_obs$model, sep = " | "),
      model = within_plot_obs$model,
      metric = "AUROC",
      value = within_plot_obs$auroc,
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis = "Within-cohort CV",
      context = paste(within_plot_obs$cohort, within_plot_obs$model, sep = " | "),
      model = within_plot_obs$model,
      metric = "AUPRC",
      value = within_plot_obs$auprc_average_precision,
      stringsAsFactors = FALSE
    )
  )
  
  p1 <- ggplot2::ggplot(plot_metric_long_null, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 30) +
    ggplot2::geom_vline(
      data = plot_metric_long_obs,
      ggplot2::aes(xintercept = value),
      linewidth = 0.8
    ) +
    ggplot2::facet_wrap(~ metric + context, scales = "free_y") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::labs(
      title = "Within-cohort ML robustness: observed performance versus label-permutation null",
      subtitle = "Vertical line = observed repeated-CV metric; histograms = permuted-label null",
      x = "Metric value",
      y = "Permutation count"
    )
  
  save_dual_plot(p1, "within_cohort_observed_vs_permutation_null", width = 13, height = 8)
  
  cross_plot_null <- cross_perm
  cross_plot_obs <- cross_observed
  
  cross_context_null <- paste(cross_plot_null$train_cohort, "→", cross_plot_null$test_cohort, "|", cross_plot_null$model)
  cross_context_obs <- paste(cross_plot_obs$train_cohort, "→", cross_plot_obs$test_cohort, "|", cross_plot_obs$model)
  
  cross_metric_long_null <- rbind(
    data.frame(
      analysis = "Cross-cohort transfer",
      context = cross_context_null,
      model = cross_plot_null$model,
      metric = "AUROC",
      value = cross_plot_null$auroc,
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis = "Cross-cohort transfer",
      context = cross_context_null,
      model = cross_plot_null$model,
      metric = "AUPRC",
      value = cross_plot_null$auprc_average_precision,
      stringsAsFactors = FALSE
    )
  )
  
  cross_metric_long_obs <- rbind(
    data.frame(
      analysis = "Cross-cohort transfer",
      context = cross_context_obs,
      model = cross_plot_obs$model,
      metric = "AUROC",
      value = cross_plot_obs$auroc,
      stringsAsFactors = FALSE
    ),
    data.frame(
      analysis = "Cross-cohort transfer",
      context = cross_context_obs,
      model = cross_plot_obs$model,
      metric = "AUPRC",
      value = cross_plot_obs$auprc_average_precision,
      stringsAsFactors = FALSE
    )
  )
  
  p2 <- ggplot2::ggplot(cross_metric_long_null, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 30) +
    ggplot2::geom_vline(
      data = cross_metric_long_obs,
      ggplot2::aes(xintercept = value),
      linewidth = 0.8
    ) +
    ggplot2::facet_wrap(~ metric + context, scales = "free_y") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::labs(
      title = "Cross-cohort ML robustness: observed transfer versus training-label permutation null",
      subtitle = "Vertical line = observed transfer metric; histograms = permuted-training-label null",
      x = "Metric value",
      y = "Permutation count"
    )
  
  save_dual_plot(p2, "cross_cohort_observed_vs_permutation_null", width = 13, height = 8)
}

############################################################
# 15. Final report
############################################################

log_msg("[STEP 11] Writing final decision report...")

report_lines <- c(
  "RESPONSE ML PERMUTATION + BOOTSTRAP ROBUSTNESS REPORT",
  make_line("="),
  paste0("Timestamp: ", now_chr()),
  paste0("Project root: ", ROOT),
  "",
  "1) Label lock",
  paste0("   - positive class: ", POSITIVE_CLASS),
  paste0("   - total samples: ", nrow(ml_df)),
  paste0("   - GSE14671 samples: ", sum(ml_df$cohort == "GSE14671")),
  paste0("   - GSE2535 samples: ", sum(ml_df$cohort == "GSE2535")),
  "",
  "2) Models and features",
  paste0("   - models run: ", paste(models_to_run, collapse = ", ")),
  paste0("   - features used: ", paste(feature_cols, collapse = ", ")),
  "",
  "3) Robustness settings",
  paste0("   - repeated CV repeats: ", N_CV_REPEATS),
  paste0("   - folds: ", N_FOLDS),
  paste0("   - permutations per context: ", N_PERMUTATIONS),
  paste0("   - bootstraps per context: ", N_BOOTSTRAPS),
  "",
  "4) Decision",
  paste0("   - ", ml_recommendation),
  paste0("   - ", ml_reason),
  "",
  "5) Allowed manuscript language",
  "   - Allowed: exploratory multivariable separability / feature-prioritization.",
  "   - Allowed: performance relative to label-permutation null.",
  "   - Allowed: bootstrap uncertainty intervals.",
  "   - Forbidden: validated response predictor.",
  "   - Forbidden: clinical deployment.",
  "   - Forbidden: claiming response prediction if permutation null is not exceeded.",
  "",
  "6) Files to send back",
  "   - Full console output",
  "   - 15_response_ML_robustness_summary.csv",
  "   - 16_next_step_response_ML_robustness_decision.txt",
  "   - 01_locked_response_label_summary.csv",
  "   - 05_within_cohort_observed_metrics.csv",
  "   - 06_within_cohort_bootstrap_CI.csv",
  "   - 08_within_cohort_permutation_summary.csv",
  "   - 10_cross_cohort_observed_metrics.csv",
  "   - 11_cross_cohort_bootstrap_CI.csv",
  "   - 13_cross_cohort_permutation_summary.csv",
  "   - 14_ML_robustness_metric_decision_table.csv",
  "   - PNG previews from results/ML_robustness/",
  make_line("=")
)

writeLines(
  report_lines,
  file.path(OUT_DIR, "16_next_step_response_ML_robustness_decision.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "16_next_step_response_ML_robustness_decision.txt")))

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_DIR, "98_session_info.txt"),
  useBytes = TRUE
)

log_msg("[WRITE] ", rel_path_safe(file.path(OUT_DIR, "98_session_info.txt")))

############################################################
# 16. Final console
############################################################

log_msg(make_line("-"))
log_msg("RESPONSE ML ROBUSTNESS COMPLETE")
log_msg("Samples: ", nrow(ml_df))
log_msg("Features used: ", length(feature_cols))
log_msg("Models run: ", collapse_vec(models_to_run))
log_msg("Strict null passes p<=0.05: ", n_strict)
log_msg("Relaxed null passes p<=0.10: ", n_relaxed)
log_msg("Recommendation: ", ml_recommendation)
log_msg("Outputs written to: ", OUT_DIR)
log_msg(make_line("="))

cat("\n\nDONE. Send back the console output and these files/previews:\n")
cat("1) ", file.path(OUT_DIR, "15_response_ML_robustness_summary.csv"), "\n", sep = "")
cat("2) ", file.path(OUT_DIR, "16_next_step_response_ML_robustness_decision.txt"), "\n", sep = "")
cat("3) ", file.path(OUT_DIR, "01_locked_response_label_summary.csv"), "\n", sep = "")
cat("4) ", file.path(OUT_DIR, "05_within_cohort_observed_metrics.csv"), "\n", sep = "")
cat("5) ", file.path(OUT_DIR, "06_within_cohort_bootstrap_CI.csv"), "\n", sep = "")
cat("6) ", file.path(OUT_DIR, "08_within_cohort_permutation_summary.csv"), "\n", sep = "")
cat("7) ", file.path(OUT_DIR, "10_cross_cohort_observed_metrics.csv"), "\n", sep = "")
cat("8) ", file.path(OUT_DIR, "11_cross_cohort_bootstrap_CI.csv"), "\n", sep = "")
cat("9) ", file.path(OUT_DIR, "13_cross_cohort_permutation_summary.csv"), "\n", sep = "")
cat("10) ", file.path(OUT_DIR, "14_ML_robustness_metric_decision_table.csv"), "\n", sep = "")
cat("11) PNG previews from: ", FIG_OUT_DIR, "\n\n", sep = "")