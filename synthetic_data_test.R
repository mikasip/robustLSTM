library(ggplot2)
library(patchwork)
library(forecast)
library(robustarima)
library(robDeepTS)
library(xtable)
source("utils.R")

# Run from the repository root.
data_dir <- "data"
outlier_types <- c(
  "Global outliers" = "point_global",
  "Contextual outliers" = "point_contextual",
  "Shapelet outliers" = "collective_global",
  "Seasonal outliers" = "collective_seasonal",
  "Trend outliers" = "collective_trend"
)
rates <- c("0.05", "0.1", "0.15", "0.2")
seeds <- 1:10
thresholds <- c(3, 2)
plot_seed <- 1
plot_rate <- "0.1"

read_series <- function(data_name, rate) {
  path <- file.path(data_dir, paste0(data_name, "_", rate, ".csv"))
  data <- read.csv(path)
  if (ncol(data) < 2 || !is.numeric(data[[1]]) ||
      any(!is.finite(data[[1]])) || anyNA(data[[2]]) ||
      !all(data[[2]] %in% c(0, 1))) {
    stop("Invalid series or outlier labels in ", path)
  }
  data
}

fit_backcasted_lstm <- function(data_orig, ...) {
  fit <- robDeepTS::LSTM(data = data_orig, backcast = TRUE, ...)
  scores <- robDeepTS::detect_outliers(fit, threshold = 3)
  scores$standardized_residual
}

detection_metrics <- function(truth, predicted) {
  tp <- sum(truth & predicted)
  fp <- sum(!truth & predicted)
  fn <- sum(truth & !predicted)
  c(precision = if (tp + fp == 0) NA_real_ else tp / (tp + fp),
    recall = if (tp + fn == 0) NA_real_ else tp / (tp + fn),
    f1 = if (2 * tp + fp + fn == 0) NA_real_ else 2 * tp / (2 * tp + fp + fn))
}

series_plot <- function(data, flagged, title) {
  series <- data.frame(time = seq_len(nrow(data)), value = data[[1]])
  true_positions <- which(data[[2]] == 1)
  shaded <- data.frame(xmin = true_positions - 0.5, xmax = true_positions + 0.5)
  ggplot(series, aes(x = time, y = value)) +
    geom_rect(data = shaded, aes(xmin = xmin, xmax = xmax, ymin = -Inf,
                                ymax = Inf, fill = "True outlier"),
              inherit.aes = FALSE, alpha = 0.5) +
    geom_line() +
    geom_point(data = series[flagged, , drop = FALSE],
               aes(color = "Flagged by robLSTM"), size = 1.8) +
    scale_fill_manual(values = c("True outlier" = "grey70"),
                      limits = "True outlier", name = NULL) +
    scale_color_manual(values = c("Flagged by robLSTM" = "red"),
                       limits = "Flagged by robLSTM", name = NULL) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal()
}

# The two configurations are run separately with the same ten seeds.
lstm_params <- list(
  lag = 25, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
  verbose = 0, n_epochs = 320, n_cleaning_steps = 0, loss = "mse",
  redecreasing_hampel_function = TRUE, cleaning_sliding_window = FALSE,
  stand_method = "norm"
)
roblstm_params <- list(
  lag = 25, hidden_units = c(64, 64), dropouts = c(0.5, 0.5),
  verbose = 0, n_epochs = 40, n_cleaning_steps = 7, loss = "huber",
  redecreasing_hampel_function = TRUE, cleaning_sliding_window = FALSE,
  stand_method = "robust"
)

run_neural_detection <- function(method, params) {
  results <- list()
  plot_flags <- list()
  for (rate in rates) {
    for (label in names(outlier_types)) {
      data_name <- outlier_types[[label]]
      data <- read_series(data_name, rate)
      for (seed in seeds) {
        message(method, ": ", data_name, ", rate ", rate, ", seed ", seed)
        scores <- do.call(train_model_in_new_session,
                          c(list(model_training_function = fit_backcasted_lstm,
                                 data_orig = data[[1]], seed = seed), params))
        if (length(scores) != nrow(data) || any(!is.finite(scores)))
          stop("Invalid residual scores for ", method, ", ", data_name,
               ", rate ", rate, ", seed ", seed)
        for (threshold in thresholds) {
          metrics <- detection_metrics(data[[2]] == 1, abs(scores) > threshold)
          results[[length(results) + 1L]] <- data.frame(
            method = method, data_name = data_name, rate = as.numeric(rate),
            seed = seed, threshold = threshold, as.list(metrics)
          )
        }
        if (rate == plot_rate && seed == plot_seed)
          plot_flags[[data_name]] <- which(abs(scores) > 3)
      }
    }
  }
  list(results = do.call(rbind, results), plot_flags = plot_flags)
}

lstm_run <- run_neural_detection("LSTM", lstm_params)
saveRDS(lstm_run, "lstm_run.rds")
roblstm_run <- run_neural_detection("robLSTM", roblstm_params)
saveRDS(roblstm_run, "roblstm_run.rds")
neural_results <- rbind(lstm_run$results, roblstm_run$results)
neural_results

# ARIMA and robARIMA are deterministic and are fitted once per dataset.
arima_results <- list()
for (rate in rates) {
  for (label in names(outlier_types)) {
    data_name <- outlier_types[[label]]
    data <- read_series(data_name, rate)
    x <- data[[1]]
    truth <- data[[2]] == 1
    message("ARIMA: ", data_name, ", rate ", rate)
    fit <- forecast::auto.arima(x, max.p = 25, max.q = 5)
    residual_scale <- mad(fit$residuals, center = 0)
    if (!is.finite(residual_scale) || residual_scale <= 0)
      stop("Invalid ARIMA residual scale for ", data_name, ", rate ", rate)
    arima_flags <- abs(fit$residuals / residual_scale) > 3
    robust_fit <- robustarima::arima.rob(
      x ~ 1, p = fit$arma[1], q = fit$arma[2], max.fcal = 20000
    )
    robust_flags <- seq_along(x) %in% robust_fit$outliers$outlier.index
    for (method in c("ARIMA", "robARIMA")) {
      flags <- if (method == "ARIMA") arima_flags else robust_flags
      metrics <- detection_metrics(truth, flags)
      arima_results[[length(arima_results) + 1L]] <- data.frame(
        method = method, data_name = data_name, rate = as.numeric(rate),
        as.list(metrics)
      )
    }
  }
}
arima_results <- do.call(rbind, arima_results)
arima_results

# Mean and SD across seeds; undefined precision or recall is omitted and counted.
summarize_neural <- function(results) {
  groups <- split(results, interaction(results$method, results$data_name,
                                        results$rate, results$threshold, drop = TRUE))
  do.call(rbind, lapply(groups, function(group) {
    summary <- group[1, c("method", "data_name", "rate", "threshold")]
    for (metric in c("precision", "recall", "f1")) {
      values <- group[[metric]][!is.na(group[[metric]])]
      summary[[paste0(metric, "_n")]] <- length(values)
      summary[[paste0(metric, "_mean")]] <- if (length(values)) mean(values) else NA_real_
      summary[[paste0(metric, "_sd")]] <- if (length(values) > 1) sd(values) else NA_real_
    }
    summary
  }))
}
neural_summary <- summarize_neural(neural_results)
print(neural_summary, row.names = FALSE)

# LaTeX tables retain precision, recall and F1 for each rate.
# Neural entries are mean (SD) over available seeds; ARIMA entries are single fits.
for (label in names(outlier_types)) {
  data_name <- outlier_types[[label]]
  table <- matrix("", nrow = 6, ncol = length(rates) * 3,
                  dimnames = list(c("LSTM (3)", "LSTM (2)",
                                    "robLSTM (3)", "robLSTM (2)",
                                    "ARIMA", "robARIMA"),
                                  rep(c("Precision", "Recall", "F1"), length(rates))))
  for (i in seq_along(rates)) {
    rate <- as.numeric(rates[i])
    for (j in seq_len(4)) {
      method <- if (j <= 2) "LSTM" else "robLSTM"
      threshold <- if (j %% 2 == 1) 3 else 2
      row <- neural_summary[neural_summary$method == method &
                            neural_summary$data_name == data_name &
                            neural_summary$rate == rate &
                            neural_summary$threshold == threshold, ]
      for (k in seq_along(c("precision", "recall", "f1"))) {
        metric <- c("precision", "recall", "f1")[k]
        table[j, 3 * (i - 1) + k] <- sprintf("%.2f (%.2f)",
          row[[paste0(metric, "_mean")]], row[[paste0(metric, "_sd")]])
      }
    }
    for (j in 5:6) {
      method <- if (j == 5) "ARIMA" else "robARIMA"
      row <- arima_results[arima_results$method == method &
                           arima_results$data_name == data_name &
                           arima_results$rate == rate, ]
      table[j, (3 * i - 2):(3 * i)] <- sprintf("%.2f",
        unlist(row[c("precision", "recall", "f1")]))
    }
  }
  cat("\n", label, ": columns are rates ", paste(rates, collapse = ", "),
      "; neural thresholds in parentheses\n", sep = "")
  print(xtable::xtable(table), include.rownames = TRUE)
}

# True outliers and robLSTM flags at |standardized residual| > 3, for plot_seed.
flagged_plots <- lapply(names(outlier_types), function(label) {
  data_name <- outlier_types[[label]]
  if (!data_name %in% names(roblstm_run$plot_flags))
    stop("Missing plot flags for ", data_name, " at rate ", plot_rate,
         " and seed ", plot_seed, "; rerun robLSTM.")
  data <- read_series(data_name, plot_rate)
  series_plot(data, roblstm_run$plot_flags[[data_name]], label)
})
wrap_plots(flagged_plots, ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")
