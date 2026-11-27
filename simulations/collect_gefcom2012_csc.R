library(data.table)

results_dir <- "gefcom2012_res_contextual"
if (!dir.exists(results_dir)) {
  stop("Results directory does not exist: ", results_dir)
}

result_files <- list.files(
  results_dir,
  pattern = "^sim_gefcom2012_csc_.*[.]RData$",
  full.names = TRUE
)
if (!length(result_files)) {
  stop("No GEFCOM CSC result files found in ", results_dir)
}

read_result <- function(path) {
  result_env <- new.env(parent = emptyenv())
  loaded_objects <- load(path, envir = result_env)
  if (!"res" %in% loaded_objects) {
    stop("No object named 'res' in ", path)
  }

  result <- data.table::as.data.table(result_env$res)
  required <- c("rate", "test_offset", "series", "origin")
  missing <- setdiff(required, names(result))
  if (length(missing)) {
    stop("Missing required columns in ", path, ": ",
         paste(missing, collapse = ", "))
  }
  if (nrow(result) != 1L) {
    stop("Expected one zone result row in ", path, "; found ", nrow(result))
  }

  result[, source_file := basename(path)]
  result
}

results <- data.table::rbindlist(lapply(result_files, read_result), use.names = TRUE, fill = TRUE)
key_cols <- c("rate", "test_offset", "series")
if (anyDuplicated(results, by = key_cols)) {
  stop("Duplicate result rows found for rate, test_offset, and series.")
}

id_cols <- c(key_cols, "origin", "source_file")
metric_cols <- grep("^(se|ae)_.+_h[0-9]{2}$", names(results), value = TRUE)
se_cols <- grep("^se_", metric_cols, value = TRUE)
ae_cols <- grep("^ae_", metric_cols, value = TRUE)
if (!length(se_cols) || !setequal(sub("^se_", "", se_cols), sub("^ae_", "", ae_cols))) {
  stop("Squared-error and absolute-error columns must have matching methods and horizons.")
}

# Column names such as se_LSTM_huber_h01 encode error type, method, and horizon.
long <- melt(
  results,
  id.vars = id_cols,
  measure.vars = metric_cols,
  variable.name = "metric",
  value.name = "value",
  variable.factor = FALSE
)
long[, `:=`(
  error_type = sub("_.*$", "", metric),
  method = sub("_h[0-9]{2}$", "", sub("^(se|ae)_", "", metric)),
  horizon = as.integer(sub("^.*_h([0-9]{2})$", "\\1", metric))
)]
long[, metric := NULL]
long <- dcast(
  long,
  rate + test_offset + series + origin + source_file + method + horizon ~ error_type,
  value.var = "value"
)
setnames(long, c("se", "ae"), c("mse", "mae"))

mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) mean(x) else NA_real_
}
sd_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) > 1L) stats::sd(x) else NA_real_
}
median_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) median(x) else NA_real_
}
mad_finite <- function(x) {
  x <- x[is.finite(x)]
  if (length(x)) stats::mad(x) else NA_real_
}

# Average complete ten-step forecasts within each run before summarizing or pairing runs.
run_metrics <- long[, .(
  mse1 = if (sum(horizon == 1L) == 1L) mse[horizon == 1L] else NA_real_,
  mae1 = if (sum(horizon == 1L) == 1L) mae[horizon == 1L] else NA_real_,
  mseH = if (.N == 10L && setequal(horizon, 1:10) && all(is.finite(mse))) mean(mse) else NA_real_,
  maeH = if (.N == 10L && setequal(horizon, 1:10) && all(is.finite(mae))) mean(mae) else NA_real_
), by = .(rate, test_offset, series, method)]

metric_names <- c("mse1", "mae1", "mseH", "maeH")
if (any(!is.finite(as.matrix(run_metrics[, ..metric_names])))) {
  warning("Some method runs have missing or non-finite errors; ",
          "they are excluded from the affected statistics.")
}
run_long <- melt(run_metrics, id.vars = c(key_cols, "method"),
                 measure.vars = metric_names, variable.name = "metric")
statistics <- run_long[, .(
  n = sum(is.finite(value)),
  mean = mean_finite(value), sd = sd_finite(value),
  median = median_finite(value), mad = mad_finite(value)
), by = .(rate, method, metric)]

expected <- data.table::CJ(
  rate = c(0, 0.05),
  test_offset = seq(0L, 990L, by = 10L),
  series = seq_len(20L)
)
observed <- unique(results[, ..key_cols])
missing_runs <- expected[!observed, on = key_cols]
if (nrow(missing_runs)) {
  warning(nrow(missing_runs), " of ", nrow(expected),
          " expected rate/offset/zone runs are missing.")
}

format_pair <- function(location, spread) {
  ifelse(is.finite(location),
         sprintf("%.4f (%s)", location,
                 ifelse(is.finite(spread), sprintf("%.4f", spread), "NA")),
         "NA")
}
statistics[, `:=`(mean_sd = format_pair(mean, sd),
                  median_mad = format_pair(median, mad))]
table_mean_sd <- dcast(statistics, rate + method ~ metric, value.var = "mean_sd")
table_median_mad <- dcast(statistics, rate + method ~ metric, value.var = "median_mad")
table_counts <- dcast(statistics, rate + method ~ metric, value.var = "n")

# A strict improvement excludes ties; each metric uses its own finite paired runs.
comparisons <- data.table(
  baseline = c("LSTM", "LSTM", "GRU", "TCN"),
  robust = c("robLSTM", "robLSTM_k3", "robGRU", "robTCN")
)
pair_results <- lapply(seq_len(nrow(comparisons)), function(i) {
  baseline_method <- comparisons$baseline[i]
  robust_method <- comparisons$robust[i]
  baseline_runs <- run_metrics[method == baseline_method, c(key_cols, metric_names), with = FALSE]
  robust_runs <- run_metrics[method == robust_method, c(key_cols, metric_names), with = FALSE]
  if (!nrow(baseline_runs) || !nrow(robust_runs)) {
    warning("Cannot compare ", robust_method, " with ", baseline_method, ": method not present")
    return(NULL)
  }
  paired <- merge(baseline_runs, robust_runs, by = key_cols, suffixes = c("_baseline", "_robust"))
  rbindlist(lapply(metric_names, function(metric_name) {
    paired[, .(rate, series, method = robust_method, metric = metric_name,
               baseline_value = get(paste0(metric_name, "_baseline")),
               robust_value = get(paste0(metric_name, "_robust")))]
  }))
})
paired_metrics <- rbindlist(pair_results)
if (!nrow(paired_metrics)) stop("No matching baseline and robust method runs to compare")
pair_statistics <- paired_metrics[, {
  valid <- is.finite(baseline_value) & is.finite(robust_value)
  .(n = sum(valid), proportion = if (any(valid))
    mean(robust_value[valid] < baseline_value[valid]) else NA_real_)
}, by = .(rate, method, metric)]

# Enumerate the sign-flip distribution of zone-level win-minus-loss counts.
cluster_signflip_p <- function(scores) {
  distribution <- 1
  for (score in abs(scores)) {
    next_distribution <- numeric(length(distribution) + 2L * score)
    indices <- seq_along(distribution)
    next_distribution[indices] <- next_distribution[indices] + distribution
    indices <- indices + 2L * score
    next_distribution[indices] <- next_distribution[indices] + distribution
    distribution <- next_distribution
  }
  max_score <- sum(abs(scores))
  possible <- seq.int(-max_score, max_score)
  sum(distribution[abs(possible) >= abs(sum(scores))]) / sum(distribution)
}

zone_scores <- paired_metrics[is.finite(baseline_value) & is.finite(robust_value), .(
  score = sum((robust_value < baseline_value) - (robust_value > baseline_value)),
  unequal = sum(robust_value != baseline_value)
), by = .(rate, method, metric, series)]
cluster_tests <- zone_scores[, .(
  n_zones = .N,
  p_value = if (sum(unequal) > 0) cluster_signflip_p(score) else NA_real_
), by = .(rate, method, metric)]
pair_statistics <- merge(pair_statistics, cluster_tests, by = c("rate", "method", "metric"),
                         all.x = TRUE, sort = FALSE)
pair_statistics[, proportion_text := ifelse(
  is.finite(proportion),
  paste0(sprintf("%.4f", proportion), " (",
         ifelse(!is.finite(p_value), "p=NA",
                ifelse(p_value < 0.0001, "$p<0.0001$", sprintf("$p=%.4f$", p_value))),
         ")"),
  "NA"
)]
table_proportions <- dcast(pair_statistics, rate + method ~ metric, value.var = "proportion_text")
table_pair_counts <- dcast(pair_statistics, rate + method ~ metric, value.var = "n")

method_labels <- c(
  ARIMA_S = "ARIMA (seasonal)", robARIMA_S = "robARIMA (seasonal)",
  ARIMA = "ARIMA", robARIMA = "robARIMA", LSTM = "LSTM",
  LSTM_huber = "LSTM (Huber loss)", LSTM_clean = "LSTM (tsclean)",
  robLSTM = "robLSTM", robLSTM_k3 = "robLSTM (k1 = 3)",
  GRU = "GRU", robGRU = "robGRU", TCN = "TCN", robTCN = "robTCN"
)
method_order <- names(method_labels)

print_latex_table <- function(x, title, paired = FALSE) {
  cat("\n", title, "\n", sep = "")
  cat("\\begin{tabular}{lllll}\n  \\hline\n",
      " & \\multicolumn{2}{c}{$h = 1$} & \\multicolumn{2}{c}{$h = 1{:}10$} \\\\\n",
      "Method & MSE & MAE & MSE & MAE \\\\\n  \\hline\n", sep = "")
  for (rt in sort(unique(x$rate))) {
    group <- if (rt == 0) "Original (clean) data" else
      paste0("Contaminated data (", format(100 * rt, trim = TRUE), "\\%)")
    cat("  \\multicolumn{5}{l}{\\textit{", group, "}} \\\\\n", sep = "")
    rows <- copy(x[rate == rt])
    rows[, order_key := match(method, method_order)]
    setorder(rows, order_key, method, na.last = TRUE)
    for (i in seq_len(nrow(rows))) {
      method <- rows$method[i]
      label <- if (method %in% names(method_labels)) method_labels[[method]] else
        gsub("_", "\\\\_", method, fixed = TRUE)
      if (paired) {
        baseline <- comparisons$baseline[match(method, comparisons$robust)]
        label <- paste(label, "vs", baseline)
      }
      values <- unlist(rows[i, ..metric_names], use.names = FALSE)
      values[is.na(values)] <- "NA"
      cat("  ", label, " & ", paste(values, collapse = " & "), " \\\\\n", sep = "")
    }
    cat("  \\hline\n")
  }
  cat("\\end{tabular}\n")
}

cat("Collected", nrow(results), "zone-offset result files from", results_dir, "\n")
cat("Missing expected zone-offset runs:", nrow(missing_runs), "of", nrow(expected), "\n")
print_latex_table(table_mean_sd, "Mean (SD)")
print_latex_table(table_median_mad, "Median (MAD)")
print_latex_table(table_proportions,
                  "Proportion of paired runs where robust is better (unadjusted two-sided clustered p-value)",
                  paired = TRUE)
print_latex_table(table_pair_counts, "Number of finite paired runs", paired = TRUE)
print_latex_table(table_counts, "Number of finite method runs")
